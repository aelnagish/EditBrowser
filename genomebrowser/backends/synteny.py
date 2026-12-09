"""Synteny between two genomes from a PAF (minimap2 / wfmash / AnchorWave …).

A whole-genome alignment of genome B against genome A, as PAF, links the two sides of
a split window: ribbons join the aligned blocks, the sides follow each other through
the alignment, and a gene model can be carried over to the other genome.

Which genome is the PAF's query and which its target is found from the sequence names
(and lengths) of the two genomes, so a PAF of A on B and one of B on A both work.
Sides are called ``0`` and ``1`` here (the genome on top and the one below in the
window); nothing here uses Qt. Coordinates are 0-based, end exclusive.

Only primary alignments are kept (``tp:A:P`` or no ``tp`` tag); alignments shorter
than ``min_len`` are left out. Neighbouring alignments in the same order and
orientation are joined into chains (gaps up to ``CHAIN_GAP``), which are drawn when
the view is wide. With a ``cg:Z`` CIGAR on the line, positions map base by base;
without one they are interpolated along the alignment."""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

CHAIN_GAP = 100_000          # alignments this close (both genomes) join one chain
MIN_LEN = 1_000              # shorter alignments are left out (noise at genome scale)
_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


class SyntenyError(ValueError):
    pass


def read_fai(fasta: Path) -> dict[str, int]:
    """Sequence names and lengths of a FASTA, from its .fai ({} when there is none)."""
    if str(fasta).lower().endswith(".2bit"):         # a .2bit holds its own index
        from genomebrowser.backends.genome_tracks import TrackError, fasta_index

        try:
            return {n: e.length for n, e in fasta_index(Path(fasta)).items()}
        except (TrackError, OSError):
            return {}
    fai = Path(str(fasta) + ".fai")
    out: dict[str, int] = {}
    try:
        with fai.open(encoding="utf-8", errors="replace") as fh:
            for line in fh:
                cols = line.split("\t")
                if len(cols) >= 2:
                    try:
                        out[cols[0]] = int(cols[1])
                    except ValueError:
                        continue
    except OSError:
        return {}
    return out


@dataclass
class Blocks:
    """Aligned blocks between one sequence of a side and one of the other side,
    as numpy arrays (one entry per block)."""
    start: np.ndarray        # on this side
    end: np.ndarray
    ostart: np.ndarray       # on the other side
    oend: np.ndarray
    strand: np.ndarray       # +1 same orientation, -1 inverted
    ident: np.ndarray        # matches / aligned length (0..1)
    index: np.ndarray        # row in the raw table (-1 for a chain)

    def __len__(self) -> int:
        return len(self.start)


@dataclass
class SyntenyMap:
    path: Path
    names: tuple[list[str], list[str]]           # sequence names of side 0, side 1
    lengths: tuple[dict[str, int], dict[str, int]]
    # one row per alignment; column 0/1 = side 0/1
    chrom: np.ndarray        # (n, 2) int: name index on each side
    start: np.ndarray        # (n, 2)
    end: np.ndarray          # (n, 2)
    strand: np.ndarray       # (n,) +1 / -1
    ident: np.ndarray        # (n,)
    offset: np.ndarray       # (n,) byte offset of the line (-1: not seekable)
    query_side: int          # which side is the PAF's query (its target is the other)
    cigars: dict[int, str] = field(default_factory=dict)   # gz files: the cg tags kept
    _by: dict = field(default_factory=dict, repr=False)    # (side, name) → sorted rows
    _chains: dict = field(default_factory=dict, repr=False)

    # ------------------------------------------------------------- reading

    @classmethod
    def read(cls, path: Path, side0: dict[str, int], side1: dict[str, int], *,
             min_len: int = MIN_LEN, cancel=None) -> "SyntenyMap":
        """Read ``path`` for the genomes on side 0 and side 1 (name → length; a length
        of 0 matches any). Raises SyntenyError when the PAF fits neither genome."""
        path = Path(path)
        gz = path.name.lower().endswith(".gz")
        qn: list[str] = []
        tn: list[str] = []
        qid: dict[str, int] = {}
        tid: dict[str, int] = {}
        qlen: dict[str, int] = {}
        tlen: dict[str, int] = {}
        rows: list[tuple] = []
        cigars: dict[int, str] = {}
        opener = (lambda: gzip.open(path, "rb")) if gz else (lambda: path.open("rb"))
        with opener() as fh:
            pos = 0
            for k, raw in enumerate(fh):
                here = pos
                pos += len(raw)
                if cancel is not None and k % 20000 == 0 and cancel():
                    raise SyntenyError("Cancelled.")
                cols = raw.rstrip(b"\r\n").split(b"\t")
                if len(cols) < 12:
                    continue
                try:
                    qs, qe = int(cols[2]), int(cols[3])
                    ts, te = int(cols[7]), int(cols[8])
                    nmatch, alen = int(cols[9]), int(cols[10])
                    ql, tl = int(cols[1]), int(cols[6])
                except ValueError:
                    continue
                tp = b"P"
                cg = None
                for tag in cols[12:]:
                    if tag.startswith(b"tp:A:"):
                        tp = tag[5:6]
                    elif tag.startswith(b"cg:Z:") and gz:
                        cg = tag[5:].decode("ascii", "replace")
                if tp not in (b"P", b"I"):
                    continue
                if max(qe - qs, te - ts) < min_len:
                    continue
                q = cols[0].decode("utf-8", "replace")
                t = cols[5].decode("utf-8", "replace")
                if q not in qid:
                    qid[q] = len(qn)
                    qn.append(q)
                    qlen[q] = ql
                if t not in tid:
                    tid[t] = len(tn)
                    tn.append(t)
                    tlen[t] = tl
                if cg is not None:
                    cigars[len(rows)] = cg
                rows.append((qid[q], qs, qe, tid[t], ts, te,
                             -1 if cols[4] == b"-" else 1,
                             nmatch / alen if alen else 0.0, -1 if gz else here))
        if not rows:
            raise SyntenyError(f"No alignments found in {path.name} (not a PAF file, or "
                               f"all shorter than {min_len:,} bp).")
        # which side is the query: the one whose names (and lengths) fit best
        def fit(names: dict[str, int], seqs: dict[str, int]) -> int:
            n = 0
            for s, ln in names.items():
                have = seqs.get(s)
                if have is not None and (have == 0 or have == ln):
                    n += 1
            return n

        q_on_1 = fit(qlen, side1) + fit(tlen, side0)
        q_on_0 = fit(qlen, side0) + fit(tlen, side1)
        if max(q_on_0, q_on_1) == 0:
            raise SyntenyError(
                f"The sequence names in {path.name} match neither genome "
                f"(for example {qn[0]} and {tn[0]}).")
        query_side = 1 if q_on_1 >= q_on_0 else 0
        a = np.array(rows, dtype=object)
        qc = a[:, 0].astype(np.int64)
        tc = a[:, 3].astype(np.int64)
        qs = a[:, 1].astype(np.int64)
        qe = a[:, 2].astype(np.int64)
        ts = a[:, 4].astype(np.int64)
        te = a[:, 5].astype(np.int64)
        if query_side == 1:
            chrom = np.stack([tc, qc], axis=1)
            start = np.stack([ts, qs], axis=1)
            end = np.stack([te, qe], axis=1)
            names = (tn, qn)
            lens = (tlen, qlen)
        else:
            chrom = np.stack([qc, tc], axis=1)
            start = np.stack([qs, ts], axis=1)
            end = np.stack([qe, te], axis=1)
            names = (qn, tn)
            lens = (qlen, tlen)
        return cls(path, names, lens, chrom, start, end,
                   a[:, 6].astype(np.int8), a[:, 7].astype(np.float32),
                   a[:, 8].astype(np.int64), query_side, cigars)

    def __len__(self) -> int:
        return len(self.strand)

    # ------------------------------------------------------------- lookups

    def _rows(self, side: int, name: str) -> tuple[np.ndarray, np.ndarray] | None:
        """Rows on ``name`` of ``side``, sorted by start, and the running maximum of
        their ends (for overlap search)."""
        key = (side, name)
        got = self._by.get(key)
        if got is None:
            try:
                k = self.names[side].index(name)
            except ValueError:
                self._by[key] = got = (np.zeros(0, np.int64), np.zeros(0, np.int64))
                return got
            idx = np.flatnonzero(self.chrom[:, side] == k)
            idx = idx[np.argsort(self.start[idx, side], kind="stable")]
            ends = np.maximum.accumulate(self.end[idx, side]) if len(idx) else \
                np.zeros(0, np.int64)
            self._by[key] = got = (idx, ends)
        return got

    def other_names(self, side: int, name: str) -> list[tuple[str, int]]:
        """Sequences of the other side that ``name`` aligns to, with the bases aligned,
        most first."""
        idx, _ends = self._rows(side, name)
        if not len(idx):
            return []
        o = 1 - side
        tot = np.bincount(self.chrom[idx, o],
                          weights=(self.end[idx, side] - self.start[idx, side]),
                          minlength=len(self.names[o]))
        order = np.argsort(-tot)
        return [(self.names[o][k], int(tot[k])) for k in order if tot[k] > 0]

    def blocks(self, side: int, name: str, start: int, end: int,
               other: str | None = None, chains: bool = False) -> Blocks:
        """Blocks overlapping [start, end) of ``name`` on ``side`` (only those to
        sequence ``other`` of the other side, when given); joined into chains when
        ``chains``."""
        if chains:
            return self._chain_blocks(side, name, start, end, other)
        idx, ends = self._rows(side, name)
        if len(idx):
            hi = int(np.searchsorted(self.start[idx, side], end, side="left"))
            lo = int(np.searchsorted(ends, start, side="right"))
            sel = idx[lo:hi]
            sel = sel[self.end[sel, side] > start]
        else:
            sel = idx
        o = 1 - side
        if other is not None and len(sel):
            try:
                ok = self.names[o].index(other)
            except ValueError:
                sel = sel[:0]
            else:
                sel = sel[self.chrom[sel, o] == ok]
        return Blocks(self.start[sel, side], self.end[sel, side], self.start[sel, o],
                      self.end[sel, o], self.strand[sel].astype(np.int64),
                      self.ident[sel], sel.astype(np.int64))

    def _chains_of(self, side: int, name: str) -> Blocks:
        key = (side, name)
        got = self._chains.get(key)
        if got is not None:
            return got
        idx, _ends = self._rows(side, name)
        o = 1 - side
        out: list[list] = []
        open_: dict[tuple[int, int], list] = {}       # (other chrom, strand) → chain
        for r in idx:
            s, e = int(self.start[r, side]), int(self.end[r, side])
            os_, oe = int(self.start[r, o]), int(self.end[r, o])
            st = int(self.strand[r])
            key2 = (int(self.chrom[r, o]), st)
            c = open_.get(key2)
            joined = False
            if c is not None and s - c[1] <= CHAIN_GAP:
                if st > 0:
                    joined = -CHAIN_GAP // 10 <= os_ - c[3] <= CHAIN_GAP
                else:
                    joined = -CHAIN_GAP // 10 <= c[2] - oe <= CHAIN_GAP
            if joined:
                c[1] = max(c[1], e)
                c[2] = min(c[2], os_)
                c[3] = max(c[3], oe)
                c[5] += float(self.ident[r]) * (e - s)
                c[6] += e - s
            else:
                c = [s, e, os_, oe, st, float(self.ident[r]) * (e - s), e - s, key2[0]]
                open_[key2] = c
                out.append(c)
        if out:
            a = np.array(out, dtype=np.float64)
            order = np.argsort(a[:, 0], kind="stable")
            a = a[order]
            got = Blocks(a[:, 0].astype(np.int64), a[:, 1].astype(np.int64),
                         a[:, 2].astype(np.int64), a[:, 3].astype(np.int64),
                         a[:, 4].astype(np.int64),
                         (a[:, 5] / np.maximum(a[:, 6], 1)).astype(np.float32),
                         -1 - a[:, 7].astype(np.int64))    # -1 - other chrom index
        else:
            z = np.zeros(0, np.int64)
            got = Blocks(z, z, z, z, z, np.zeros(0, np.float32), z)
        self._chains[key] = got
        return got

    def _chain_blocks(self, side, name, start, end, other) -> Blocks:
        c = self._chains_of(side, name)
        m = (c.start < end) & (c.end > start)
        if other is not None:
            try:
                ok = self.names[1 - side].index(other)
            except ValueError:
                ok = -10
            m &= (-1 - c.index) == ok
        return Blocks(c.start[m], c.end[m], c.ostart[m], c.oend[m], c.strand[m],
                      c.ident[m], c.index[m])

    # ------------------------------------------------------------- mapping

    def _cigar(self, row: int) -> str | None:
        if row in self.cigars:
            return self.cigars[row]
        off = int(self.offset[row])
        if off < 0:
            return None
        try:
            with self.path.open("rb") as fh:
                fh.seek(off)
                line = fh.readline()
        except OSError:
            return None
        for tag in line.rstrip(b"\r\n").split(b"\t")[12:]:
            if tag.startswith(b"cg:Z:"):
                cg = tag[5:].decode("ascii", "replace")
                if len(self.cigars) > 2000:
                    self.cigars.clear()
                self.cigars[row] = cg
                return cg
        return None

    def map_in(self, row: int, side: int, pos: int) -> int:
        """Position ``pos`` of ``side`` (inside alignment ``row``) on the other side:
        base by base along the CIGAR when the PAF has one, else in proportion. A base
        in a gap maps to the edge of the gap."""
        o = 1 - side
        s, e = int(self.start[row, side]), int(self.end[row, side])
        os_, oe = int(self.start[row, o]), int(self.end[row, o])
        rev = int(self.strand[row]) < 0
        pos = min(max(pos, s), e - 1)
        cg = self._cigar(row)
        if cg:
            got = self._walk(cg, row, side, pos)
            if got is not None:
                return got
        f = (pos - s + 0.5) / max(1, e - s)
        if rev:
            return int(min(oe - 1, max(os_, oe - f * (oe - os_))))
        return int(min(oe - 1, max(os_, os_ + f * (oe - os_))))

    def _walk(self, cg: str, row: int, side: int, pos: int) -> int | None:
        """The CIGAR's columns: the target runs forward, the query forward (+) or
        backward (−)."""
        q_side = self.query_side
        t_side = 1 - q_side
        ts = int(self.start[row, t_side])
        qs, qe = int(self.start[row, q_side]), int(self.end[row, q_side])
        rev = int(self.strand[row]) < 0
        t = ts
        q = 0                   # bases of the query consumed, in alignment order
        for n, op in _CIGAR.findall(cg):
            n = int(n)
            dt = n if op in "MDN=X" else 0
            dq = n if op in "MI=X" else 0
            if side == t_side:
                if dt and t <= pos < t + dt:
                    k = pos - t if dq else 0
                    q_at = q + k
                    return (qe - 1 - q_at) if rev else (qs + q_at)
            else:
                qpos = (qe - 1 - pos) if rev else (pos - qs)
                if dq and q <= qpos < q + dq:
                    k = qpos - q if dt else 0
                    return t + k
            t += dt
            q += dq
        return None

    def map_pos(self, side: int, name: str, pos: int,
                window: int = 2_000_000) -> tuple[str, int, int] | None:
        """``pos`` of ``name`` on ``side`` on the other genome: (sequence, position,
        strand), through the longest alignment over it, else the nearest one within
        ``window``; None when nothing aligns near."""
        b = self.blocks(side, name, pos - window, pos + window + 1)
        if not len(b):
            return None
        inside = (b.start <= pos) & (b.end > pos)
        if inside.any():
            cand = np.flatnonzero(inside)
            k = cand[np.argmax((b.end - b.start)[cand])]
            p = pos
        else:
            dist = np.where(b.end <= pos, pos - b.end + 1, b.start - pos)
            k = int(np.argmin(dist))
            p = int(b.end[k] - 1) if b.end[k] <= pos else int(b.start[k])
        row = int(b.index[k])
        o = 1 - side
        return (self.names[o][int(self.chrom[row, o])], self.map_in(row, side, p),
                int(self.strand[row]))

    # ------------------------------------------------------------- genes

    def lift_parts(self, side: int, name: str, parts: list[tuple[int, int]]
                   ) -> tuple[str, int, list[tuple[int, int]], list[str]]:
        """Intervals (exons of one transcript) on the other genome: (sequence, strand,
        intervals sorted, notes). They all go through alignments to one sequence in one
        orientation: the one that covers most of them. Raises SyntenyError when a part
        is not aligned."""
        if not parts:
            raise SyntenyError("Nothing to copy.")
        lo = min(s for s, _e in parts)
        hi = max(e for _s, e in parts)
        b = self.blocks(side, name, lo, hi)
        if not len(b):
            raise SyntenyError("This gene is not in the alignment.")
        o = 1 - side
        cover: dict[tuple[int, int], int] = {}
        for k in range(len(b)):
            row = int(b.index[k])
            key = (int(self.chrom[row, o]), int(self.strand[row]))
            for s, e in parts:
                ov = min(e, int(b.end[k])) - max(s, int(b.start[k]))
                if ov > 0:
                    cover[key] = cover.get(key, 0) + ov
        if not cover:
            raise SyntenyError("This gene is not in the alignment.")
        (oc, st), _n = max(cover.items(), key=lambda kv: kv[1])
        rows = [int(b.index[k]) for k in range(len(b))
                if int(self.chrom[int(b.index[k]), o]) == oc
                and int(self.strand[int(b.index[k])]) == st]

        def lift(p: int) -> int | None:
            best = None
            for r in rows:
                if int(self.start[r, side]) <= p < int(self.end[r, side]):
                    ln = int(self.end[r, side]) - int(self.start[r, side])
                    if best is None or ln > best[0]:
                        best = (ln, r)
            return None if best is None else self.map_in(best[1], side, p)

        out: list[tuple[int, int]] = []
        notes: list[str] = []
        order = sorted(parts)
        for k, (s, e) in enumerate(order, 1):
            a, z = lift(s), lift(e - 1)
            if a is None or z is None:
                raise SyntenyError(f"Exon {k} ({s + 1:,}–{e:,}) is not in the alignment "
                                   f"to {self.names[o][oc]}.")
            ns, ne = min(a, z), max(a, z) + 1
            out.append((ns, ne))
            if ne - ns != e - s:
                d = (ne - ns) - (e - s)
                notes.append(f"Exon {k} is {abs(d):,} bp {'longer' if d > 0 else 'shorter'}.")
        out.sort()
        for (_s1, e1), (s2, _e2) in zip(out, out[1:]):
            if s2 < e1:
                raise SyntenyError("The exons overlap on the other genome (a "
                                   "rearrangement inside the gene).")
        return self.names[o][oc], st, out, notes


def lift_gene(smap: SyntenyMap, side: int, gene, tr=None):
    """A copy of ``gene`` (only transcript ``tr`` when given) on the other genome, and
    notes on what changed. Uses gene_models' Gene / Transcript."""
    import copy

    from genomebrowser.backends import gene_models as gm

    parts = [tr] if tr is not None else list(gene.transcripts)
    new_parts = []
    notes: list[str] = []
    seqid = None
    for x in parts:
        oc, st, exons, n1 = smap.lift_parts(side, gene.seqid, x.exons)
        if seqid is not None and oc != seqid:
            raise SyntenyError(f"The transcripts of {gene.name} go to different "
                               "sequences on the other genome.")
        seqid = oc
        cds: list[tuple[int, int]] = []
        if x.cds:
            oc2, st2, cds, n2 = smap.lift_parts(side, gene.seqid, x.cds)
            if (oc2, st2) != (oc, st):
                raise SyntenyError("The CDS goes elsewhere than the exons.")
            n1 = n1 + [s.replace("Exon", "CDS part") for s in n2]
            old = sum(e - s for s, e in x.cds)
            new = sum(e - s for s, e in cds)
            if (new - old) % 3:
                n1.append("The CDS length changed by a number of bases that is not a "
                          "multiple of 3: check the reading frame.")
        y = copy.deepcopy(x)
        y.exons = exons
        y.cds = cds
        if st < 0:
            y.strand = {"+": "-", "-": "+"}.get(x.strand, x.strand)
        new_parts.append(y)
        notes += [f"{x.id}: {s}" for s in n1] if len(parts) > 1 else n1
    g = gm.Gene(gene.id, seqid, gene.kind, dict(gene.attrs), transcripts=new_parts)
    return g, notes
