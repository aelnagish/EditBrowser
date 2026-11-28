"""Proteins aligned to the genome as evidence for gene models.

A protein track is any annotation track whose features carry ``Target=<protein> a b``
(GFF3 from miniprot ``--gff``, also spaln, GenomeThreader, Exonerate converted to
GFF3). Its CDS parts are where the protein lands on the genome. miniprot writes each
alignment's PAF line before it (``##PAF qname qlen qstart qend …``), which gives the
protein's full length, so "covers 96% of the protein" can be said; without it only
the aligned stretch (``Target`` ends) is known.

The checks compare one transcript's CDS with the best matching protein on the same
strand: where the protein goes on past the CDS (start or end may be missing, or the
gene is split), where the CDS goes on past a complete protein (wrong start, or two
genes merged), introns that one has and the other does not, and two proteins that
match two separate halves (merged genes).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

PROTEIN_PREFIX = "Protein"
MIN_GAP = 30           # a gap in the protein's CDS this long is an intron (shorter: a
                       # frameshift / small deletion miniprot jumped over)
END_SLACK = 30         # bp past an end before it is worth a warning (10 codons)
SITE_SLACK = 3         # an intron end this close counts as the same splice site
AGREE = 0.95           # CDS bases shared with the protein, of both, to "agree"
MERGE_SHARE = 0.30     # each of two proteins covers this share of the CDS, apart
MAX_ISSUES = 3         # protein warnings shown per transcript


@dataclass
class ProteinHit:
    """One protein aligned to the genome (0-based, end exclusive)."""
    start: int
    end: int
    strand: str
    protein: str
    cds: list[tuple[int, int]]
    identity: float | None = None
    qstart: int | None = None        # aligned part of the protein, 1-based inclusive
    qend: int | None = None
    qlen: int | None = None          # the whole protein, in amino acids
    track: str = ""
    introns: list[tuple[int, int]] = field(default_factory=list)
    source: object = field(default=None, repr=False, compare=False)   # the track
    item: object = field(default=None, repr=False, compare=False)     # its TrackItem

    @property
    def coverage(self) -> float | None:
        """Share of the protein that is aligned (None without its length)."""
        if not self.qlen or self.qstart is None or self.qend is None:
            return None
        return max(0.0, min(1.0, (self.qend - self.qstart + 1) / self.qlen))

    @property
    def has_start(self) -> bool:
        """The alignment reaches the protein's first amino acid (unknown: True)."""
        return self.qstart is None or self.qstart <= 1

    @property
    def has_end(self) -> bool:
        """The alignment reaches the protein's last amino acid (unknown: True)."""
        return self.qlen is None or self.qend is None or self.qend >= self.qlen


def _target(value) -> tuple[str, int | None, int | None]:
    parts = str(value or "").split()
    if not parts:
        return "", None, None
    try:
        return parts[0], int(parts[1]), int(parts[2])
    except (IndexError, ValueError):
        return parts[0], None, None


def _is_protein_track(track) -> bool:
    """An annotation track whose features carry Target= (asked once per track). The
    edit track never is (a gene copied from a protein keeps its Target=)."""
    got = track.__dict__.get("_is_protein")
    if got is None:
        got = False
        if getattr(track, "format", "") == "annotation" and \
                getattr(track, "doc", None) is None and not getattr(track, "editable", False):
            for ix in (getattr(track, "_chroms", None) or {}).values():
                items = getattr(ix, "items", ())
                got = any(_protein_like(it) for it in items[:50])
                break
        track.__dict__["_is_protein"] = got
    return got


def _protein_like(it) -> bool:
    """A protein alignment: Target= with CDS parts (a cDNA / EST match has no CDS),
    or a protein_match feature."""
    info = getattr(it, "info", None) or {}
    if "Target" not in info:
        return False
    return bool(getattr(it, "thick", None)) or \
        str(getattr(it, "kind", "")).lower() in ("protein_match", "match_part")


def protein_tracks(tracks) -> list:
    return [x for x in (tracks or ()) if _is_protein_track(x)]


_PAF = re.compile(r"^##PAF\t([^\t]+)\t(\d+)\t")


def protein_lengths(path) -> dict[str, int]:
    """Protein name -> length (aa) from miniprot's ##PAF lines (empty when none)."""
    out: dict[str, int] = {}
    try:
        p = Path(path)
        opener = open
        if p.name.lower().endswith(".gz"):
            import gzip
            opener = gzip.open
        with opener(p, "rt", errors="replace") as fh:
            for ln in fh:
                if ln.startswith("##PAF"):
                    m = _PAF.match(ln)
                    if m:
                        out[m.group(1)] = int(m.group(2))
    except OSError:
        return {}
    return out


def _lengths_of(track) -> dict[str, int]:
    got = track.__dict__.get("_protein_lengths")
    if got is None:
        got = track.__dict__["_protein_lengths"] = protein_lengths(track.path)
    return got


def _hit_of(it, lengths: dict[str, int], track_name: str) -> ProteinHit | None:
    if not _protein_like(it):
        return None
    info = getattr(it, "info", None) or {}
    name, qs, qe = _target(info.get("Target"))
    if not name:
        return None
    cds = sorted((int(a), int(b)) for a, b in (getattr(it, "thick", None) or ()))
    if not cds:
        cds = sorted((int(a), int(b)) for a, b, *_ in it.ref_blocks)
    # join parts across tiny gaps (frameshifts): only real introns stay apart
    joined: list[list[int]] = []
    for a, b in cds:
        if joined and a - joined[-1][1] < MIN_GAP:
            joined[-1][1] = max(joined[-1][1], b)
        else:
            joined.append([a, b])
    parts = [(a, b) for a, b in joined]
    try:
        ident = float(info.get("Identity")) if info.get("Identity") else None
    except ValueError:
        ident = None
    if qs is not None and qe is not None and qs > qe:
        qs, qe = qe, qs
    return ProteinHit(it.start, it.end, it.strand, name, parts, ident, qs, qe,
                      lengths.get(name), track_name,
                      [(parts[k][1], parts[k + 1][0]) for k in range(len(parts) - 1)])


def protein_hits(tracks, seqid: str | None, start: int, end: int):
    """Proteins aligned over [start, end) on ``seqid`` in the loaded protein tracks;
    None when no protein track is loaded (the protein checks are off then)."""
    from genomebrowser.backends import genome_tracks as gt

    pt = protein_tracks(tracks)
    if not pt or seqid is None:
        return None
    out: list[ProteinHit] = []
    for x in pt:
        chroms = getattr(x, "_chroms", None) or {}
        idx = chroms.get(seqid)
        if idx is None:
            names = x.__dict__.setdefault("_protein_names", {})
            if seqid not in names:
                names[seqid] = gt.match_chrom(chroms, seqid)
            idx = chroms.get(names[seqid]) if names[seqid] else None
        if idx is None:
            continue
        lengths = _lengths_of(x)
        for i in idx.query(start, end):
            hit = _hit_of(idx.items[i], lengths, getattr(x, "name", ""))
            if hit is not None:
                hit.source, hit.item = x, idx.items[i]
                out.append(hit)
    return out


# ------------------------------------------------------------------ comparing


def _overlap(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> int:
    n, i, j = 0, 0, 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if hi > lo:
            n += hi - lo
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return n


def _size(parts) -> int:
    return sum(e - s for s, e in parts)


def _cds_of(t) -> list[tuple[int, int]]:
    from genomebrowser.backends.gene_models import merge_intervals

    return merge_intervals(t.cds)


def _same_strand(t, h: ProteinHit) -> bool:
    return t.strand not in "+-" or h.strand not in "+-" or h.strand == t.strand


def matching(t, hits) -> list[tuple[ProteinHit, int]]:
    """(hit, CDS bases shared) for the proteins on the transcript's strand that share
    CDS bases with it, best first (most shared, then identity)."""
    cds = _cds_of(t)
    if not cds or not hits:
        return []
    got = []
    for h in hits:
        if not _same_strand(t, h):
            continue
        n = _overlap(cds, h.cds)
        if n > 0:
            got.append((h, n))
    got.sort(key=lambda x: (-x[1] * (x[0].identity or 0.5), x[0].protein))
    return got


def best_match(t, hits) -> ProteinHit | None:
    got = matching(t, hits)
    return got[0][0] if got else None


def _aa(bp: int) -> str:
    n = max(1, round(bp / 3))
    return f"{n:,} aa"


def summary(t, hits) -> str | None:
    """One line for the card: "Protein P1: 96% of it aligned, 92% identity, CDS
    agrees"; "No protein matches the CDS" when proteins are loaded but none match;
    None when no protein track is loaded."""
    if hits is None:
        return None
    if not t.cds:
        return None
    got = matching(t, hits)
    if not got:
        return "No protein matches the CDS"
    h, shared = got[0]
    bits = [f"{PROTEIN_PREFIX} {h.protein}:"]
    cov = h.coverage
    if cov is not None:
        bits.append(f"{round(100 * cov)}% of it aligned,")
    if h.identity is not None:
        bits.append(f"{round(100 * h.identity)}% identity,")
    cds = _size(_cds_of(t))
    agree = shared >= AGREE * cds and shared >= AGREE * _size(h.cds)
    bits.append("CDS agrees" if agree else f"shares {round(100 * shared / cds)}% of the CDS")
    return " ".join(bits)


def check(t, hits) -> list:
    """Warnings from the best matching protein (see the module notes). ``hits`` from
    ``protein_hits``; nothing when it is None or empty, or the transcript has no CDS."""
    from genomebrowser.backends.gene_models import Issue

    got = matching(t, hits or ())
    if not got:
        return []
    h, shared = got[0]
    cds = _cds_of(t)
    out: list = []
    minus = t.strand == "-"
    c0, c1 = cds[0][0], cds[-1][1]
    # the protein going on past the CDS ends, in CDS bases outside the model's span
    left_more = _size([(a, min(b, c0)) for a, b in h.cds if a < c0])
    right_more = _size([(max(a, c1), b) for a, b in h.cds if b > c1])
    five_more, three_more = (right_more, left_more) if minus else (left_more, right_more)
    five_pos = c1 - 1 if minus else c0
    three_pos = c0 if minus else c1 - 1
    if five_more >= END_SLACK:
        out.append(Issue(f"{PROTEIN_PREFIX} {h.protein} starts {_aa(five_more)} earlier "
                         f"(start missing, or gene split)",
                         five_pos))
    if three_more >= END_SLACK:
        out.append(Issue(f"{PROTEIN_PREFIX} {h.protein} goes on {_aa(three_more)} further "
                         f"(end missing, or gene split)",
                         three_pos))
    # the CDS going on past a protein whose own end is aligned
    h0, h1 = h.cds[0][0], h.cds[-1][1]
    left_extra = _size([(a, min(b, h0)) for a, b in cds if a < h0])
    right_extra = _size([(max(a, h1), b) for a, b in cds if b > h1])
    five_extra, three_extra = (right_extra, left_extra) if minus else (left_extra, right_extra)
    two = _two_proteins(t, got, cds)
    if two:
        out.append(Issue(two, None))
    else:
        if five_extra >= END_SLACK and h.has_start:
            out.append(Issue(f"CDS starts {_aa(five_extra)} before protein {h.protein} "
                             f"(start too early?)", five_pos))
        if three_extra >= END_SLACK and h.has_end:
            out.append(Issue(f"CDS goes on {_aa(three_extra)} past the end of protein "
                             f"{h.protein} (end too late?)", three_pos))
    # introns: inside the stretch both cover
    lo, hi = max(c0, h0), min(c1, h1)
    mine = [(s, e) for s, e in _cds_introns(cds) if s >= lo and e <= hi]
    theirs = [(s, e) for s, e in h.introns if s >= lo and e <= hi]

    def near(x, pool):
        return any(abs(x[0] - a) <= SITE_SLACK and abs(x[1] - b) <= SITE_SLACK
                   for a, b in pool)

    for s, e in theirs:
        if not near((s, e), mine):
            out.append(Issue(f"{PROTEIN_PREFIX} {h.protein} splices {s + 1:,}–{e:,}; "
                             f"the model does not", s))
    for s, e in mine:
        if not near((s, e), theirs):
            out.append(Issue(f"Intron {s + 1:,}–{e:,} not in protein {h.protein}", s))
    return out[:MAX_ISSUES]


def _cds_introns(cds) -> list[tuple[int, int]]:
    return [(cds[k][1], cds[k + 1][0]) for k in range(len(cds) - 1)]


def _two_proteins(t, got, cds) -> str | None:
    """Two different proteins that each cover a separate part of the CDS (at least
    MERGE_SHARE of it each, overlapping each other by under 10% of the smaller):
    the model may be two genes joined."""
    total = _size(cds)
    if total <= 0:
        return None
    big = [(h, n) for h, n in got if n >= MERGE_SHARE * total]
    for i, (a, na) in enumerate(big):
        for b, nb in big[i + 1:]:
            if a.protein == b.protein:
                continue
            both = _overlap(a.cds, b.cds)
            if both < 0.1 * min(_size(a.cds), _size(b.cds)):
                first, second = sorted((a, b), key=lambda h: h.start)
                if t.strand == "-":
                    first, second = second, first
                return (f"{PROTEIN_PREFIX}s {first.protein} and {second.protein} match "
                        f"separate parts: maybe two genes")
    return None


def split_partner(t, hits, genes) -> str | None:
    """The other gene that the best protein also covers, when the protein reaches past
    this CDS into another gene's CDS on the same strand ("maybe one gene"). ``genes``:
    the genes near it (from the edit track)."""
    h = best_match(t, hits)
    if h is None:
        return None
    mine = _cds_of(t)
    for g in genes or ():
        for tr in g.transcripts:
            if tr is t or not tr.cds or tr.strand != t.strand:
                continue
            if _overlap(_cds_of(tr), mine):
                continue
            if _overlap(_cds_of(tr), h.cds) >= END_SLACK:
                return g.name
    return None


FIT = 0.97             # the protein's CDS fits the model's exons this well for a CDS fix


def cds_fix(t, hit: ProteinHit | None, fetch=None) -> tuple[int, int] | None:
    """New CDS bounds [lo, hi) taken from the protein, when the protein's CDS lies on
    the model's own exons (only the CDS start or end differs): a one-click fix. The
    stop codon after the protein's last codon is taken in when it is there (miniprot
    leaves it out of the CDS). None when the exons themselves differ, or nothing
    would change."""
    from genomebrowser.backends.gene_models import STOPS, clip_to, reverse_complement

    if hit is None or not t.cds or not hit.cds:
        return None
    lo, hi = hit.cds[0][0], hit.cds[-1][1]
    fit = clip_to(t.exons, lo, hi)
    n_fit, n_hit = _size(fit), _size(hit.cds)
    if not n_fit or _overlap(fit, hit.cds) < FIT * max(n_fit, n_hit):
        return None
    if fetch is not None:
        def inside(a: int, b: int) -> bool:
            return any(s <= a and b <= e for s, e in t.exons)

        if t.strand == "-":
            if inside(lo - 3, lo) and \
                    reverse_complement(fetch(lo - 3, lo)).upper() in STOPS:
                lo -= 3
        elif inside(hi, hi + 3) and fetch(hi, hi + 3).upper() in STOPS:
            hi += 3
    if (lo, hi) == (t.cds[0][0], t.cds[-1][1]):
        return None
    return lo, hi
