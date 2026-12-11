"""BUSCO genes on the gene models: the proteins of the edit track searched with a
BUSCO lineage's HMMs (as BUSCO's protein mode does, with pyhmmer), each BUSCO gene
called complete, duplicated, fragmented or missing, and a check that keeps telling
while the models are edited: a BUSCO protein that is a fragment, too long (two genes
joined?), found in two genes, or no longer found after an edit.

The results go to ``<annotation>.busco.gff3``: ``##domains`` note lines (the same
notes as InterProScan domains, see ``protein_domains``; an entry here starts with
``BUSCO:``) and the matched parts on the genome as a track. Nothing is written into
the gene models."""
from __future__ import annotations

import hashlib
import threading
from dataclasses import dataclass, field
from pathlib import Path

BUSCO_SUFFIX = ".busco.gff3"
MISSING_SUFFIX = ".busco_missing.gff3"
STATUS_KEY = "##busco-status"
LINEAGE_KEY = "##busco-lineage"      # in the notes table: the lineage folder
TAG = "BUSCO:"
FRAGMENT_SIGMA = 2.0                 # shorter than mean - 2 sigma: a fragment (BUSCO)
LONG_SIGMA = 6.0                     # protein longer than mean + 6 sigma ...
LONG_FACTOR = 2.0                    # ... and twice the mean: two genes joined?
# (on Blumeria hordei 1.5 x and 3 sigma flagged 257 genes, mostly real extensions;
# this flags 29)
MAX_PARTNERS = 3
STATUS_NAMES = {"S": "complete", "D": "duplicated", "F": "fragmented", "M": "missing"}

current_lineage: str | None = None   # the lineage of the BUSCO track read last


def available() -> bool:
    try:
        import pyhmmer  # noqa: F401
    except ImportError:
        return False
    return True


@dataclass
class Lineage:
    path: Path
    name: str
    cutoff: dict[str, float]                 # BUSCO -> score cutoff
    length: dict[str, tuple[float, float]]   # BUSCO -> (mean length, sigma)
    desc: dict[str, str]                     # BUSCO -> description

    def ids(self) -> list[str]:
        return sorted(self.cutoff)

    def hmm_path(self, bid: str) -> Path:
        return self.path / "hmms" / f"{bid}.hmm"

    def describe(self, bid: str) -> str:
        return self.desc.get(bid) or bid

    def expected(self, bid: str) -> int:
        """The usual protein length: lengths_cutoff's mean, else the HMM's length
        (LENG; a lineage without usable lengths showed "of 0", qian 2026-11-30)."""
        mean = self.length.get(bid, (0.0, 1.0))[0]
        if mean:
            return int(mean)
        got = _LENG.get((str(self.path), bid))
        if got is None:
            got = 0
            try:
                with open(self.hmm_path(bid), errors="replace") as fh:
                    for _i, ln in zip(range(40), fh):
                        if ln.startswith("LENG"):
                            got = int(ln.split()[1])
                            break
            except (OSError, ValueError, IndexError):
                got = 0
            _LENG[(str(self.path), bid)] = got
        return got


_LENG: dict[tuple[str, str], int] = {}


def is_lineage(path) -> bool:
    p = Path(path)
    return (p / "hmms").is_dir() and (p / "scores_cutoff").is_file()


def find_lineages(path) -> list[Path]:
    """The lineage folders at ``path``: the lineage itself, or a ``busco_downloads``
    (or its ``lineages``) folder holding some."""
    p = Path(path)
    if is_lineage(p):
        return [p]
    out = []
    for base in (p, p / "lineages", p / "busco_downloads" / "lineages"):
        if base.is_dir():
            out.extend(x for x in sorted(base.iterdir()) if is_lineage(x))
    return list(dict.fromkeys(out))


def read_lineage(path) -> Lineage:
    p = Path(path)
    if not is_lineage(p):
        raise ValueError(f"{p} is not a BUSCO lineage folder (no hmms/ and scores_cutoff)")
    cutoff: dict[str, float] = {}
    for ln in (p / "scores_cutoff").read_text(errors="replace").splitlines():
        f = ln.split()
        if len(f) >= 2:
            try:
                cutoff[f[0]] = float(f[1])
            except ValueError:
                pass
    length: dict[str, tuple[float, float]] = {}
    lc = p / "lengths_cutoff"
    if lc.is_file():
        for ln in lc.read_text(errors="replace").splitlines():
            f = ln.split()
            # "id 0 sigma mean" (odb10); fewer columns: the last is the mean
            try:
                if len(f) >= 4:
                    mean, sigma = float(f[3]), float(f[2]) or 1.0
                elif len(f) == 3:
                    mean, sigma = float(f[2]), float(f[1]) or 1.0
                else:
                    continue
            except ValueError:
                continue
            if mean > 0:
                length[f[0]] = (mean, sigma)
    desc: dict[str, str] = {}
    for name in ("links_to_ODB10.txt", "links_to_ODB12.txt"):
        lk = p / name
        if lk.is_file():
            for ln in lk.read_text(errors="replace").splitlines():
                f = ln.split("\t")
                if len(f) >= 2:
                    desc.setdefault(f[0], f[1].strip())
    return Lineage(p, p.name, cutoff, length, desc)


_LINEAGES: dict[str, Lineage] = {}
_HMMS: dict[tuple[str, str], object] = {}
_lock = threading.Lock()


def lineage(path) -> Lineage | None:
    """A lineage read once (None when it can't be read)."""
    key = str(path)
    got = _LINEAGES.get(key)
    if got is None:
        try:
            got = _LINEAGES[key] = read_lineage(path)
        except (OSError, ValueError):
            return None
    return got


def load_hmm(lin: Lineage, bid: str):
    key = (str(lin.path), bid)
    with _lock:
        h = _HMMS.get(key)
    if h is None:
        from pyhmmer.plan7 import HMMFile

        with HMMFile(str(lin.hmm_path(bid))) as fh:
            h = fh.read()
        # odb12 files say NAME 100051 for 100051at4751.hmm (qian 2026-11-30: every
        # BUSCO gene Missing): the hits must carry the lineage's ID
        if _name(h.name) != bid:
            try:
                h.name = bid.encode()
            except TypeError:
                h.name = bid
        with _lock:
            _HMMS[key] = h
    return h


def _name(x) -> str:
    return x.decode() if isinstance(x, bytes) else str(x)


def _union(parts) -> int:
    """Amino acids covered by the domain envelopes (overlaps counted once)."""
    n = 0
    end = 0
    for a, b in sorted(parts):
        if b <= end:
            continue
        n += b - max(a - 1, end)
        end = b
    return n


@dataclass
class Match:
    busco: str
    score: float
    length: int                       # aa matched (envelopes)
    parts: list[tuple[int, int]]      # 1-based aa envelopes
    protein_len: int


def _digitize(proteins: dict[str, str]):
    from pyhmmer.easel import Alphabet, TextSequence

    ab = Alphabet.amino()
    out = []
    for tid, p in proteins.items():
        p = p.rstrip("*").replace("*", "X")
        if p:
            out.append(TextSequence(name=tid.encode(), sequence=p).digitize(ab))
    return out


def search(lin: Lineage, proteins: dict[str, str], cpus: int = 0, progress=None,
           stop=None, ids=None) -> dict[str, Match]:
    """Every protein against the lineage's HMMs: transcript ID -> its best BUSCO
    (hits at or above the BUSCO's score cutoff). ``progress(done, total)`` is called
    after each HMM; ``stop()`` returning True ends the search early."""
    import pyhmmer

    seqs = _digitize(proteins)
    plen = {tid: len(p.rstrip("*")) for tid, p in proteins.items()}
    todo = [b for b in (ids or lin.ids()) if lin.hmm_path(b).is_file()]
    total = len(todo)
    best: dict[str, Match] = {}
    if not seqs or not todo:
        return best

    def hmms():
        for i, bid in enumerate(todo):
            if stop is not None and stop():
                return
            if progress is not None:
                progress(i, total)
            yield load_hmm(lin, bid)

    for top in pyhmmer.hmmsearch(hmms(), seqs, cpus=cpus):
        bid = _name(top.query.name)
        cut = lin.cutoff.get(bid, 0.0)
        for hit in top:
            if hit.score < cut:
                continue
            tid = _name(hit.name)
            parts = [(d.env_from, d.env_to) for d in hit.domains]
            if lin.length.get(bid):
                n = _union(parts)
            else:                    # odb12: BUSCO 6 counts the HMM positions covered
                n = _union([(d.alignment.hmm_from, d.alignment.hmm_to)
                            for d in hit.domains])
            m = Match(bid, float(hit.score), n, parts, plen.get(tid, 0))
            old = best.get(tid)
            if old is None or m.score > old.score:      # one BUSCO per protein
                best[tid] = m
        if stop is not None and stop():
            break
    if progress is not None:
        progress(total, total)
    return best


def score_one(lin: Lineage, bid: str, protein: str) -> Match | None:
    """One protein against one BUSCO (None below the cutoff)."""
    got = search(lin, {"p": protein}, cpus=1, ids=[bid])
    return got.get("p")


def raw_score(lin: Lineage, bid: str, protein: str) -> float:
    """The protein's bit score for one BUSCO, below its cutoff too (0: no hit)."""
    import pyhmmer

    seqs = _digitize({"p": protein})
    if not seqs or not lin.hmm_path(bid).is_file():
        return 0.0
    best = 0.0
    for top in pyhmmer.hmmsearch([load_hmm(lin, bid)], seqs, cpus=1):
        for hit in top:
            best = max(best, float(hit.score))
    return best


HMM_COVER = 0.8      # odb12: complete when the match covers 80% of the HMM (BUSCO 6)
DUP_SHARE = 0.85     # a copy scoring below 85% of the best one is not a duplicate


def is_fragment(lin: Lineage, bid: str, length: int) -> bool:
    """Too short: lengths_cutoff's mean and sigma (odb10), else, as BUSCO 6 does for
    odb12, less than 80% of the HMM covered (``length`` is then that coverage)."""
    mean, sigma = lin.length.get(bid, (0.0, 1.0))
    if mean:
        return (length - mean) / sigma < -FRAGMENT_SIGMA
    full = lin.expected(bid)
    return bool(full) and length < HMM_COVER * full


def is_too_long(lin: Lineage, bid: str, protein_len: int) -> bool:
    mean, sigma = lin.length.get(bid, (0.0, 1.0))
    return bool(mean) and protein_len > mean + LONG_SIGMA * sigma and \
        protein_len > LONG_FACTOR * mean


@dataclass
class Result:
    lineage: Lineage
    status: dict[str, str]                       # BUSCO -> S / D / F / M
    genes: dict[str, list[str]]                  # BUSCO -> gene IDs (best first)
    best: dict[str, tuple[str, Match]]           # gene ID -> (transcript ID, match)
    matches: dict[str, Match] = field(default_factory=dict)   # transcript -> match

    def count(self, s: str) -> int:
        return sum(1 for v in self.status.values() if v == s)

    @property
    def n(self) -> int:
        return len(self.status)

    def summary(self) -> str:
        """BUSCO's short summary: C:95.0%[S:94.0%,D:1.0%],F:2.0%,M:3.0%,n:3234."""
        n = self.n or 1
        s, d, f, m = (self.count(x) for x in "SDFM")
        pc = lambda k: f"{100.0 * k / n:.1f}%"      # noqa: E731
        return (f"C:{pc(s + d)}[S:{pc(s)},D:{pc(d)}],F:{pc(f)},M:{pc(m)},n:{self.n}")

    def missing(self) -> list[str]:
        return [b for b, v in self.status.items() if v == "M"]


def classify(lin: Lineage, matches: dict[str, Match], gene_of: dict[str, str]) -> Result:
    """BUSCO's calls: a gene counts once for a BUSCO (its best transcript); two or
    more complete genes = duplicated, else one = single, else a fragment, else
    missing."""
    best: dict[str, tuple[str, Match]] = {}
    for tid, m in matches.items():
        gid = gene_of.get(tid)
        if gid is None:
            continue
        old = best.get(gid)
        if old is None or (m.score, m.length) > (old[1].score, old[1].length):
            best[gid] = (tid, m)
    # as BUSCO: a gene scoring below 85% of the best one for its BUSCO is no copy
    top: dict[str, float] = {}
    for _tid, m in best.values():
        top[m.busco] = max(top.get(m.busco, 0.0), m.score)
    best = {gid: v for gid, v in best.items()
            if v[1].score >= DUP_SHARE * top[v[1].busco]}
    complete: dict[str, list[tuple[float, str]]] = {}
    frags: dict[str, list[tuple[float, str]]] = {}
    for gid, (_tid, m) in best.items():
        into = frags if is_fragment(lin, m.busco, m.length) else complete
        into.setdefault(m.busco, []).append((m.score, gid))
    status: dict[str, str] = {}
    genes: dict[str, list[str]] = {}
    for bid in lin.ids():
        if bid in complete:
            got = sorted(complete[bid], reverse=True)
            status[bid] = "D" if len(got) > 1 else "S"
        elif bid in frags:
            got = sorted(frags[bid], reverse=True)
            status[bid] = "F"
        else:
            status[bid] = "M"
            got = []
        genes[bid] = [g for _s, g in got]
    return Result(lin, status, genes, best, dict(matches))


def _hash(protein: str) -> str:
    return hashlib.md5(protein.rstrip("*").upper().encode()).hexdigest()[:8]


def _slug(text: str, n: int = 48) -> str:
    s = "_".join(str(text).split()).replace("|", "/")
    return s[:n] or "-"


def cds_key(t) -> str:
    """The transcript's CDS as a short hash: unchanged CDS = unchanged protein."""
    text = f"{t.strand}:{t.cds_phase}:" + ",".join(f"{a}-{b}" for a, b in sorted(t.cds))
    return hashlib.md5(text.encode()).hexdigest()[:8]


@dataclass
class Noted:
    busco: str
    status: str
    length: int
    digest: str
    desc: str
    partners: list[str]
    cds: str = "-"                    # cds_key when BUSCO ran


def encode_entry(bid, status, length, protein, desc, partners, cds="-") -> str:
    """'BUSCO:688at147548 S 1190 1a2b3c4d Ornithine_aminotransferase GeneB,GeneC
    9f8e7d6c' (the last: cds_key)."""
    ps = ",".join(_slug(p, 40).replace(",", "_") for p in partners[:MAX_PARTNERS]) or "-"
    return f"{TAG}{bid} {status} {int(length)} {_hash(protein)} {_slug(desc)} {ps} {cds}"


def decode(value: str) -> list[Noted]:
    out = []
    for part in str(value or "").split("|"):
        if not part.startswith(TAG):
            continue
        f = part[len(TAG):].split()
        if len(f) not in (6, 7):
            continue
        try:
            n = int(f[2])
        except ValueError:
            continue
        out.append(Noted(f[0], f[1], n, f[3], f[4].replace("_", " "),
                         [] if f[5] == "-" else f[5].split(","),
                         f[6] if len(f) > 6 else "-"))
    return out


def has_busco(value: str) -> bool:
    return TAG in str(value or "")


_RESCORED: dict[tuple[str, str, str], Match | None] = {}


def _rescore(lin: Lineage, bid: str, protein: str):
    key = (str(lin.path), bid, _hash(protein))
    if key not in _RESCORED:
        try:
            _RESCORED[key] = score_one(lin, bid, protein)
        except Exception:                      # pyhmmer missing, HMM unreadable
            _RESCORED[key] = False             # unknown
    return _RESCORED[key]


def _is_accession(text: str) -> bool:
    """A UniProt name such as A7E4A8_SCLS1 rather than a description."""
    import re

    return bool(re.fullmatch(r"[A-Z0-9]+_[A-Z0-9]+", text or ""))


def _label(k: Noted) -> str:
    d = k.desc if k.desc and k.desc != "-" and k.desc != k.busco else ""
    d = "" if _is_accession(d) else d
    d = d if len(d) <= 40 else d[:39].rstrip() + "…"
    return f"BUSCO {d} ({k.busco})" if d else f"BUSCO {k.busco}"


def _protein_len(t) -> int:
    """Amino acids the CDS codes for (without the stop), from its length alone."""
    return max(0, (sum(b - a for a, b in t.cds) - t.cds_phase) // 3 - 1)


def state(t, fetch, k: Noted, lin):
    """The BUSCO now in transcript ``t``: (status, matched aa, protein aa); status
    "S"/"D" complete, "F" fragment, "L" lost; None when it can't be told (no
    pyhmmer or lineage). An unchanged CDS keeps the call BUSCO made."""
    if k.cds != "-" and k.cds == cds_key(t):
        return k.status, k.length, _protein_len(t)
    if fetch is None:
        return None
    protein = t.protein(fetch).rstrip("*")
    if k.digest == _hash(protein):
        return k.status, k.length, len(protein)
    got = _rescore(lin, k.busco, protein) if lin is not None else False
    if got is False:
        return None
    if got is None:                    # "G": the genome matched, the model still not
        return (k.status if k.status in ("G", "W") else "L"), k.length, len(protein)
    st = "F" if is_fragment(lin, k.busco, got.length) else ("D" if k.status == "D" else "S")
    return st, got.length, len(protein)


def partner_label(name_of: dict, gid: str, own: str) -> str:
    """How a gene that holds the same BUSCO is named in a note: its name, or its
    ID when the name is the same as this gene's (qian 2026-11-30: two copies on
    scaffold_8 and scaffold_44 both named bgh00853 read as "also in" itself). One
    word: the notes keep partners without spaces."""
    name = name_of.get(gid, gid)
    return gid if name == name_of.get(own, own) else name


def check(t, fetch, table) -> list:
    """✕ for a BUSCO protein the transcript has: a fragment, much too long, also in
    another gene, or (after an edit) no longer found. An edited protein is searched
    with its BUSCO's HMM again."""
    from editbrowser.backends.gene_models import Issue

    kept = decode((table or {}).get(t.id, ""))
    if not kept or not t.cds:
        return []
    path = (table or {}).get(LINEAGE_KEY) or current_lineage
    lin = lineage(path) if path else None
    out = []
    for k in kept:
        what = _label(k)
        got = state(t, fetch, k, lin)
        if got is None:
            continue                                 # can't tell now
        status, length, plen = got
        if status == "L":
            out.append(Issue(f"{what} lost: the protein no longer matches it", None))
            continue
        if status == "W":
            continue                  # just under the cutoff: no ✕, the window says so
        if status == "G":
            out.append(Issue(f"{what} matches the genome here, but not this protein "
                             "(wrong exons or frame?)", None))
            continue
        mean = lin.expected(k.busco) if lin is not None else 0
        if status == "F":
            about = f" of about {mean}" if mean else ""
            out.append(Issue(f"{what} fragmented: the protein matches {length}{about} aa",
                             None))
        elif lin is not None and is_too_long(lin, k.busco, plen):
            out.append(Issue(f"{what}: protein {plen} aa, about {mean} expected (two "
                             "genes joined?)", None))
        if status == "D" and k.partners:
            out.append(Issue(f"{what}: the same protein is also in "
                             f"{', '.join(k.partners)}", None))
    return out


@dataclass
class Done:
    """What a BUSCO run on the edit track gave."""
    result: Result
    notes: dict
    lines: list[str]
    proteins: int


def proteins_of(doc, fetch, fetch_of=None) -> tuple[dict[str, str], dict[str, str]]:
    """transcript ID -> protein, transcript ID -> gene ID (transcripts with a CDS).
    ``fetch_of(t, g)``: the bases for a gene on any sequence (else ``fetch``)."""
    prots: dict[str, str] = {}
    gene_of: dict[str, str] = {}
    for gid, g in doc.genes.items():
        if g is None:
            continue
        for t in g.transcripts:
            if not t.cds:
                continue
            f = fetch_of(t, g) if fetch_of is not None else fetch
            if f is None:
                continue
            p = t.protein(f).rstrip("*")
            if p:
                prots[t.id] = p
                gene_of[t.id] = gid
    return prots, gene_of


def results(doc, fetch, res: Result, prots: dict[str, str]) -> Done:
    """The notes (every transcript with a BUSCO hit, with its gene's call) and the
    track: the matched parts on the genome."""
    from editbrowser.backends.gene_models import escape
    from editbrowser.backends.protein_domains import domain_parts

    lin = res.lineage
    name_of = {}
    for gid, g in doc.genes.items():
        if g is not None:
            name_of[gid] = getattr(g, "name", None) or gid
    gene_status: dict[str, str] = {}
    for bid, gids in res.genes.items():
        for gid in gids:
            gene_status[gid] = res.status[bid]
    notes: dict[str, str] = {LINEAGE_KEY: str(lin.path)}
    body: list[str] = []
    k = 0
    tx_of = {t.id: (g, t) for g in doc.genes.values() if g is not None
             for t in g.transcripts}
    for tid, m in res.matches.items():
        g, t = tx_of.get(tid, (None, None))
        if t is None:
            continue
        gid = g.id
        if gid not in res.best or res.best[gid][1].busco != m.busco:
            continue            # the gene counts for another BUSCO (as BUSCO calls it)
        st = gene_status.get(gid) or ("F" if is_fragment(lin, m.busco, m.length) else "S")
        partners = [partner_label(name_of, x, gid)
                    for x in res.genes.get(m.busco, []) if x != gid] \
            if st == "D" else []
        notes[tid] = encode_entry(m.busco, st, m.length, prots[tid], lin.describe(m.busco),
                                  partners, cds_key(t))
        if res.best.get(gid, (None,))[0] != tid:
            continue                                  # one feature per gene
        k += 1
        ident = f"busco{k}"
        desc = lin.describe(m.busco)
        attrs = (f"ID={ident};Name={escape(desc)};busco={escape(m.busco)};"
                 f"status={STATUS_NAMES.get(st, st)};protein={escape(tid)};"
                 f"score={m.score:.1f};matched={m.length}")
        mean = lin.expected(m.busco)
        if mean:
            attrs += f";expected={int(mean)}"
        parts = []
        for a, b in sorted(m.parts):
            parts.extend(domain_parts(t, a, b))
        parts = sorted(set(parts))
        if not parts:
            continue
        body.append("\t".join([g.seqid, "BUSCO", "BUSCO_" + STATUS_NAMES.get(st, st),
                               str(parts[0][0] + 1), str(max(e for _s, e in parts)), ".",
                               t.strand, ".", attrs]))
        for s, e in parts:
            body.append("\t".join([g.seqid, "BUSCO", "exon", str(s + 1), str(e), ".",
                                   t.strand, ".", f"Parent={ident}"]))
    head = ["##gff-version 3", f"# BUSCO {lin.name}: {res.summary()}"]
    head += [f"##domains\t{tid}\t{v}" for tid, v in notes.items() if tid != LINEAGE_KEY]
    head.append(f"{LINEAGE_KEY}\t{lin.path}")
    # every BUSCO's call when it ran (the BUSCO window's rows, read back later)
    head += [f"{STATUS_KEY}\t{bid}\t{st}\t{','.join(res.genes.get(bid) or []) or '-'}"
             for bid, st in res.status.items()]
    return Done(res, notes, head + body, len(prots))


def run(doc, fetch, lineage_path, cpus: int = 0, progress=None, stop=None,
        fetch_of=None) -> Done | None:
    """Search, call and note: None when stopped."""
    lin = read_lineage(lineage_path)
    prots, gene_of = proteins_of(doc, fetch, fetch_of)
    matches = search(lin, prots, cpus=cpus, progress=progress, stop=stop)
    if stop is not None and stop():
        return None
    res = classify(lin, matches, gene_of)
    return results(doc, fetch, res, prots)


def missing_fasta(lin: Lineage, ids) -> str:
    """The lineage's ancestral (consensus) proteins of these BUSCOs, as FASTA, to look
    for the missing genes with miniprot."""
    want = set(ids)
    out = []
    keep = False
    for name in ("ancestral", "ancestral_variants"):
        p = lin.path / name
        if not p.is_file():
            continue
        with open(p, errors="replace") as fh:
            for ln in fh:
                if ln.startswith(">"):
                    bid = ln[1:].split()[0].split("_")[0]
                    keep = bid in want
                    if keep:
                        want.discard(bid)
                        desc = lin.desc.get(bid, "")
                        out.append(f">{bid} {desc}".rstrip() + "\n")
                elif keep:
                    out.append(ln if ln.endswith("\n") else ln + "\n")
        break
    return "".join(out)


# ---------------------------------------------------------------- read back, live


@dataclass
class Saved:
    """A BUSCO results file read back: the lineage, every BUSCO's call when it ran
    and its genes, and the transcript notes."""
    path: Path
    lineage: Lineage | None
    status: dict[str, str]
    genes: dict[str, list[str]]
    notes: dict[str, str]
    summary: str = ""
    source: str = ""             # "genome mode, full_table.tsv" for a BUSCO run's output
    ran_here: bool = False       # that run was started from EditBrowser

    @property
    def genome(self) -> bool:
        """A check of the genome sequence (BUSCO genome mode), not of the models."""
        return self.source.startswith("genome mode")

    def label(self) -> str:
        """What was checked and how, in words (qian 2026-11-30: always say whether a
        result comes from the genome or from the gene models)."""
        lin = f", {self.lineage.name}" if self.lineage is not None else ""
        if self.genome:
            how = ("BUSCO genome mode on the genome FASTA, run from EditBrowser"
                   if self.ran_here else "imported BUSCO run, genome mode")
            return f"Genome check{lin} ({how})"
        if self.source.startswith("transcriptome"):
            return f"Gene model check{lin} (imported BUSCO run, transcriptome mode)"
        if self.source:
            how = ("BUSCO protein mode, run from EditBrowser" if self.ran_here
                   else "imported BUSCO run, protein mode")
            return f"Gene model check{lin} ({how})"
        return f"Gene model check{lin} (this track's proteins, searched in EditBrowser)"


def read_saved(path) -> Saved:
    lin_path, status, genes, notes, summary, source = None, {}, {}, {}, "", ""
    here = False
    with open(path, errors="replace") as fh:
        for ln in fh:
            if not ln.startswith("#"):
                break
            f = ln.rstrip("\n").split("\t")
            if f[0] == STATUS_KEY and len(f) >= 4:
                status[f[1]] = f[2]
                genes[f[1]] = [] if f[3] == "-" else f[3].split(",")
            elif f[0] == LINEAGE_KEY and len(f) >= 2:
                lin_path = f[1]
            elif f[0] == "##domains" and len(f) >= 3:
                notes[f[1]] = f[2]
            elif ln.startswith("# BUSCO "):
                summary = ln[2:].strip()
            elif ln.startswith("# from a BUSCO run ("):
                source = ln.strip()[len("# from a BUSCO run ("):].rstrip(")")
            elif ln.startswith((RAN_HERE, "# run from GenomeBrowser")):
                here = True
    return Saved(Path(path), lineage(lin_path) if lin_path else None, status, genes,
                 notes, summary, source, here)


RAN_HERE = "# run from EditBrowser"


def result_name(lin_name: str, genome: bool) -> str:
    """The lineage part of a results file name: a genome check is kept apart from a
    check of the gene models (<annotation>.<lineage>[.genome].busco.gff3)."""
    return f"{lin_name}.genome" if genome else lin_name


@dataclass
class Row:
    """One BUSCO as the BUSCO window lists it."""
    busco: str
    desc: str
    status: str                  # S D F M, or "L" (long: complete but much too long)
    genes: list[str]             # gene IDs, best first
    length: int = 0              # aa matched (best gene)
    protein: int = 0             # aa of that protein
    expected: int = 0
    was: str = ""                # the call when BUSCO ran


ROW_NAMES = {"S": "Complete", "D": "Duplicated", "F": "Fragmented", "M": "Missing",
             "L": "Too long"}


class Live:
    """The BUSCO calls as the gene models are now: an edited CDS is searched with its
    BUSCO again, a deleted gene no longer counts, and a new or changed transcript is
    searched with the BUSCOs still missing, so fixing or adding a gene shows at once."""

    def __init__(self, saved: Saved) -> None:
        self.saved = saved
        self.lin = saved.lineage
        self.noted: dict[str, list[Noted]] = {}
        for tid, v in saved.notes.items():
            got = decode(v)
            if got:
                self.noted[tid] = got
        self._seen: dict[str, str] | None = None    # un-noted transcript -> cds key
        self._found: dict[str, tuple[str, Noted]] = {}   # tid -> (cds key, noted)
        self._state: dict[str, tuple] = {}           # tid -> (cds key, state)
        self.rows: list[Row] = []

    def _searched(self, tid, t, fetch, missing) -> Noted | None:
        """A transcript not noted by the run: does it hold a missing BUSCO now?"""
        key = cds_key(t)
        old = self._found.get(tid)
        if old is not None and old[0] == key:
            return old[1]
        got = None
        if fetch is not None and self.lin is not None and missing and available():
            protein = t.protein(fetch).rstrip("*")
            if protein:
                hits = search(self.lin, {tid: protein}, cpus=1, ids=sorted(missing))
                m = hits.get(tid)
                if m is not None:
                    st = "F" if is_fragment(self.lin, m.busco, m.length) else "S"
                    got = Noted(m.busco, st, m.length, _hash(protein),
                                self.lin.describe(m.busco), [], key)
        self._found[tid] = (key, got)
        return got

    def refresh(self, doc, fetch_of) -> list[Row]:
        """Work out every BUSCO's call now. ``fetch_of(t, g)``: bases for a gene."""
        lin = self.lin
        if lin is None:
            self.rows = []
            return self.rows
        per: dict[str, list[tuple[str, str, int, int]]] = {}   # busco -> (gene, st, ..)
        self.hints: dict[str, str] = {}                  # busco -> gene ID (status G)
        self.weak: dict[str, tuple[str, int]] = {}       # busco -> (gene, score) (W)
        for tid, ks in self.noted.items():
            gid = doc.tx_gene.get(tid)
            if gid is None:
                continue                                   # deleted
            g, t = doc.find(tid)
            if not t.cds:
                continue
            key = cds_key(t)
            for k in ks:
                old = self._state.get((tid, k.busco))
                if old is not None and old[0] == key:
                    got = old[1]
                else:
                    f = None if k.cds == key else fetch_of(t, g)
                    got = state(t, f, k, lin)
                    self._state[(tid, k.busco)] = (key, got)
                if got is None or got[0] == "L":
                    continue
                if got[0] == "G":
                    self.hints.setdefault(k.busco, gid)
                    continue
                if got[0] == "W":
                    if k.length > self.weak.get(k.busco, ("", -1))[1]:
                        self.weak[k.busco] = (gid, k.length)
                    continue
                per.setdefault(k.busco, []).append((gid, got[0], got[1], got[2]))
        have = {b for b, v in per.items() if any(st != "F" for _g, st, _l, _p in v)}
        missing = set(lin.ids()) - set(per)
        # transcripts made or changed since the run: the BUSCOs still missing
        keys = {}
        for g in doc.genes.values():
            if g is None:
                continue
            for t in g.transcripts:
                if t.cds and t.id not in self.noted:
                    keys[t.id] = (cds_key(t), g, t)
        if self._seen is None:
            self._seen = {tid: v[0] for tid, v in keys.items()}
        for tid, (key, g, t) in keys.items():
            if self._seen.get(tid) == key:
                continue
            k = self._searched(tid, t, fetch_of(t, g), missing | (set(per) - have))
            if k is not None:
                per.setdefault(k.busco, []).append((g.id, k.status, k.length,
                                                    _protein_len(t)))
        rows = []
        for bid in lin.ids():
            got = per.get(bid, [])
            best: dict[str, tuple] = {}
            for gid, st, n, plen in got:                  # one per gene: its best
                if gid not in best or (st != "F", n) > (best[gid][0] != "F", best[gid][1]):
                    best[gid] = (st, n, plen)
            done = [(n, gid, plen) for gid, (st, n, plen) in best.items() if st != "F"]
            frag = [(n, gid, plen) for gid, (st, n, plen) in best.items() if st == "F"]
            if done:
                done.sort(reverse=True)
                st = "D" if len(done) > 1 else "S"
                n, _gid, plen = done[0]
                if st == "S" and is_too_long(lin, bid, plen):
                    st = "L"
                gids = [x[1] for x in done]
            elif frag:
                frag.sort(reverse=True)
                st, (n, _gid, plen) = "F", frag[0]
                gids = [x[1] for x in frag]
            else:
                st, n, plen, gids = "M", 0, 0, []
            rows.append(Row(bid, lin.describe(bid), st, gids, n, plen,
                            lin.expected(bid),
                            self.saved.status.get(bid, "")))
        self.rows = rows
        return rows

    def counts(self) -> dict[str, int]:
        c = {k: 0 for k in "SDFML"}
        for r in self.rows:
            c[r.status] += 1
        return c

    def summary(self) -> str:
        """C:97.6%[S:96.5%,D:1.1%],F:0.5%,M:1.9%,n:3234 (too long counts complete)."""
        c = self.counts()
        n = max(1, len(self.rows))
        pc = lambda k: f"{100.0 * k / n:.1f}%"      # noqa: E731
        s = c["S"] + c["L"]
        return (f"C:{pc(s + c['D'])}[S:{pc(s)},D:{pc(c['D'])}],F:{pc(c['F'])},"
                f"M:{pc(c['M'])},n:{len(self.rows)}")


# ---------------------------------------------------------------- missing genes

SCAN_MIN_AA = 40          # open reading frames (stop to stop) this long are searched
LOCUS_GAP = 5000          # hits closer than this (same strand) are one locus (introns)
CANDIDATE_SHARE = 0.5     # a locus scoring this share of the BUSCO cutoff is shown
NEAR_SHARE = 0.9          # a model protein scoring this share of the cutoff is "W"


@dataclass
class Candidate:
    """Where a missing BUSCO gene may be: open reading frames that match its HMM."""
    busco: str
    seqid: str
    strand: str
    start: int
    end: int
    score: float
    parts: list[tuple[int, int]]     # 0-based genome parts the HMM matched


def _orfs(seqid: str, seq: str, min_aa: int = SCAN_MIN_AA):
    """(protein, seqid, strand, genome start, end) of every stop-to-stop stretch of at
    least ``min_aa`` amino acids, in the six frames."""
    from pyhmmer.easel import Alphabet, TextSequence

    from editbrowser.backends.gene_models import reverse_complement

    dna = Alphabet.dna()
    seq = seq.upper()
    n = len(seq)
    for strand in "+-":
        x = seq if strand == "+" else reverse_complement(seq)
        for f in range(3):
            m = (n - f) // 3 * 3
            if m < 3 * min_aa:
                continue
            chunk = x[f:f + m]
            try:
                prot = TextSequence(sequence=chunk).digitize(dna).translate().textize().sequence
            except Exception:                    # noqa: BLE001 - letters it can't read
                import re

                chunk = re.sub("[^ACGTN]", "N", chunk)
                try:
                    prot = TextSequence(sequence=chunk).digitize(dna).translate() \
                        .textize().sequence
                except Exception:                # noqa: BLE001
                    continue
            i = 0
            for piece in prot.split("*"):
                if len(piece) >= min_aa:
                    a = f + 3 * i
                    b = a + 3 * len(piece)
                    if strand == "-":
                        a, b = n - b, n - a
                    yield piece, seqid, strand, a, b
                i += len(piece) + 1


def scan_genome(lin: Lineage, ids, sequences, cpus: int = 0, progress=None,
                stop=None) -> list[Candidate]:
    """Search the six-frame open reading frames of the genome with these BUSCOs'
    HMMs (the missing ones); the best locus of each that scores at least half its
    cutoff. ``sequences``: (seqid, bases) pairs."""
    import pyhmmer
    from pyhmmer.easel import Alphabet, TextSequence

    aa = Alphabet.amino()
    ids = [b for b in ids if lin.hmm_path(b).is_file()]
    if not ids:
        return []
    where: list[tuple] = []
    orfs = []
    for seqid, bases in sequences:
        if stop is not None and stop():
            return []
        for prot, sid, strand, a, b in _orfs(seqid, bases):
            where.append((sid, strand, a, b))
            orfs.append(TextSequence(name=str(len(where) - 1).encode(),
                                     sequence=prot).digitize(aa))
    total = len(ids)

    def hmms():
        for i, bid in enumerate(ids):
            if stop is not None and stop():
                return
            if progress is not None:
                progress(i, total)
            yield load_hmm(lin, bid)

    hits: dict[str, list[tuple]] = {}
    for top in pyhmmer.hmmsearch(hmms(), orfs, cpus=cpus):
        bid = _name(top.query.name)
        for h in top:
            if not h.included:
                continue
            sid, strand, a, b = where[int(_name(h.name))]
            for d in h.domains:
                if not d.included:
                    continue
                if strand == "+":
                    s, e = a + 3 * (d.env_from - 1), a + 3 * d.env_to
                else:
                    s, e = b - 3 * d.env_to, b - 3 * (d.env_from - 1)
                hits.setdefault(bid, []).append((sid, strand, s, e, float(d.score)))
    out = []
    for bid, hs in hits.items():
        hs.sort()
        loci: list[list] = []
        for sid, strand, s, e, sc in hs:
            cur = loci[-1] if loci else None
            if cur is not None and cur[0] == sid and cur[1] == strand and \
                    s - cur[3] <= LOCUS_GAP:
                cur[3] = max(cur[3], e)
                cur[4] += sc
                cur[5].append((s, e))
            else:
                loci.append([sid, strand, s, e, sc, [(s, e)]])
        best = max(loci, key=lambda x: x[4])
        if best[4] >= CANDIDATE_SHARE * lin.cutoff.get(bid, 0.0):
            out.append(Candidate(bid, best[0], best[1], best[2], best[3], best[4],
                                 sorted(best[5])))
    if progress is not None:
        progress(total, total)
    out.sort(key=lambda c: (c.seqid, c.start))
    return out


def candidate_lines(lin: Lineage, cands: list[Candidate], doc=None) -> list[str]:
    """GFF3 of the candidate loci (a track); the gene each overlaps, if any."""
    from editbrowser.backends.gene_models import escape

    out = ["##gff-version 3", f"# BUSCO {lin.name}: where missing BUSCO genes may be"]
    for k, c in enumerate(cands, 1):
        ident = f"cand{k}"
        cut = lin.cutoff.get(c.busco, 0.0)
        attrs = (f"ID={ident};Name={escape(lin.describe(c.busco))};busco={c.busco};"
                 f"score={c.score:.1f};cutoff={cut:.1f}")
        inside = overlapping_gene(doc, c) if doc is not None else None
        if inside:
            attrs += f";in_gene={escape(inside)}"
        out.append("\t".join([c.seqid, "BUSCO", "BUSCO_candidate", str(c.start + 1),
                              str(c.end), f"{c.score:.1f}", c.strand, ".", attrs]))
        for s, e in c.parts:
            out.append("\t".join([c.seqid, "BUSCO", "exon", str(s + 1), str(e), ".",
                                  c.strand, ".", f"Parent={ident}"]))
    return out


def overlapping_gene(doc, c: Candidate) -> str | None:
    """The ID of a gene on the candidate's strand that overlaps it, if any."""
    for gid in doc.on_seq.get(c.seqid, ()):
        g = doc.genes.get(gid)
        if g is None:
            continue
        if g.start < c.end and c.start < g.end and \
                any(t.strand == c.strand for t in g.transcripts):
            return gid
    return None


def note_candidates(path, doc, lin: Lineage, cands: list[Candidate],
                    protein_of=None) -> int:
    """Add to a BUSCO results file a "G" note on each transcript of a gene a candidate
    lies in (the genome matches the BUSCO, the model does not), replacing the earlier
    ones; the card then says so and an edit that fixes it counts at once. Returns the
    genes noted. ``protein_of(t, g)``: the transcript's protein; one that scores at
    least as well as the genome there and near the cutoff gets a "W" note instead
    (the model is likely right, BUSCO's cutoff is just strict), its score as length."""
    p = Path(path)
    text = p.read_text(errors="replace").split("\n")
    notes: dict[str, str] = {}
    head, body, k = [], [], 0
    for k, ln in enumerate(text):
        if not ln.startswith("#"):
            body = text[k:]
            break
        f = ln.split("\t")
        if f[0] == "##domains" and len(f) >= 3:
            keep = [x for x in f[2].split("|") if not (x.startswith(TAG)
                                                      and len(x.split()) > 1
                                                      and x.split()[1] in ("G", "W"))]
            if keep:
                notes[f[1]] = "|".join(keep)
        else:
            head.append(ln)
    n = 0
    for c in cands:
        gid = overlapping_gene(doc, c)
        g = doc.genes.get(gid) if gid else None
        if g is None:
            continue
        n += 1
        for t in g.transcripts:
            if not t.cds or t.strand != c.strand:
                continue
            st, val = "G", int(c.score)
            if protein_of is not None:
                try:
                    sc = raw_score(lin, c.busco, protein_of(t, g).rstrip("*"))
                except Exception:                    # noqa: BLE001
                    sc = 0.0
                if sc >= max(c.score, NEAR_SHARE * lin.cutoff.get(c.busco, 0.0)):
                    st, val = "W", int(round(sc))
            e = encode_entry(c.busco, st, val, "", lin.describe(c.busco), [], cds_key(t))
            notes[t.id] = notes[t.id] + "|" + e if t.id in notes else e
    at = next((i for i, ln in enumerate(head) if ln.startswith(LINEAGE_KEY)), len(head))
    lines = head[:at] + [f"##domains\t{tid}\t{v}" for tid, v in notes.items()] + head[at:]
    p.write_text("\n".join(lines + body))
    return n


def read_candidates(path) -> dict[str, tuple[str, int, int, float, str]]:
    """busco -> (seqid, start, end, score, gene it overlaps) from a candidates file."""
    out = {}
    try:
        with open(path, errors="replace") as fh:
            for ln in fh:
                f = ln.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] != "BUSCO_candidate":
                    continue
                a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
                from editbrowser.backends.gene_models import unescape

                out[a.get("busco", "")] = (f[0], int(f[3]) - 1, int(f[4]),
                                           float(a.get("score", 0) or 0),
                                           unescape(a.get("in_gene", "")))
    except OSError:
        return {}
    return out


# ---------------------------------------------------------------- a BUSCO run's output

FULL_STATUS = {"complete": "S", "duplicated": "D", "fragmented": "F", "missing": "M"}


@dataclass
class TableRow:
    """One line of a BUSCO run's full_table.tsv."""
    busco: str
    status: str                   # S D F M
    seq: str = ""                 # genome mode: the sequence; protein mode: protein ID
    start: int = 0                # genome mode, 0-based
    end: int = 0
    strand: str = ""
    score: float = 0.0
    length: int = 0               # aa
    desc: str = ""


@dataclass
class Table:
    rows: list[TableRow]
    lineage: str = ""             # leotiomycetes_odb10
    genome_mode: bool = False
    path: Path | None = None


def find_full_table(path) -> Path | None:
    """full_table.tsv in a BUSCO run folder (or the file itself)."""
    p = Path(path)
    if p.is_file():
        return p
    if p.is_dir():
        got = sorted(p.glob("**/full_table*.tsv"), key=lambda x: len(x.parts))
        return got[0] if got else None
    return None


def read_full_table(path) -> Table:
    """A BUSCO run's full_table.tsv, genome mode (sequence, start, end, strand) or
    protein mode (the protein's ID): BUSCO 5 writes either."""
    import re

    rows: list[TableRow] = []
    lineage_name, cols = "", []
    p = Path(path)
    with open(p, errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith("#"):
                m = re.search(r"lineage dataset is:\s*(\S+)", ln)
                if m:
                    lineage_name = m.group(1)
                elif ln.lower().startswith("# busco id"):
                    cols = [c.strip().lower() for c in ln[1:].split("\t")]
                continue
            f = ln.split("\t")
            if len(f) < 2 or not f[0]:
                continue
            st = FULL_STATUS.get(f[1].strip().lower())
            if st is None:
                continue
            at = {c: (f[i] if i < len(f) else "") for i, c in enumerate(cols)} if cols \
                else {}
            if not cols:                 # no header: guess from the number of columns
                names = (["busco id", "status", "sequence", "gene start", "gene end",
                          "strand", "score", "length", "orthodb url", "description"]
                         if len(f) >= 8 and f[3].strip().isdigit() else
                         ["busco id", "status", "sequence", "score", "length",
                          "orthodb url", "description"])
                at = {c: (f[i] if i < len(f) else "") for i, c in enumerate(names)}
            seq = at.get("sequence", "").strip()
            start = end = 0
            try:
                start = int(at.get("gene start", "") or 0)
                end = int(at.get("gene end", "") or 0)
            except ValueError:
                start = end = 0
            m = re.match(r"^(.*):(\d+)-(\d+)$", seq)
            if m and start == 0:          # older genome mode: scaffold_1:1234-5678
                seq, start, end = m.group(1), int(m.group(2)), int(m.group(3))
            elif m:
                seq = m.group(1)
            if start > end:
                start, end = end, start

            def num(key, kind):
                try:
                    return kind(float(at.get(key, "") or 0))
                except ValueError:
                    return kind(0)

            rows.append(TableRow(f[0].strip(), st, seq, max(0, start - 1), end,
                                 at.get("strand", "").strip(), num("score", float),
                                 num("length", int),
                                 at.get("description", "").strip()))
    genome = any(r.end > 0 for r in rows)
    return Table(rows, lineage_name, genome, p)


def _run_exons(table: Table, row: TableRow) -> list[tuple[int, int]]:
    """The exons BUSCO (MetaEuk / miniprot) predicted for a row, from the run's
    busco_sequences/*/<id>.gff, when there."""
    if table.path is None:
        return []
    run = table.path.parent
    out = []
    for gff in run.glob(f"busco_sequences/*/{row.busco}.gff"):
        try:
            for ln in gff.read_text(errors="replace").splitlines():
                f = ln.split("\t")
                if len(f) < 9 or f[2] not in ("CDS", "exon") or \
                        f[0].split(":")[0] != row.seq:
                    continue
                s, e = int(f[3]) - 1, int(f[4])
                if s < row.end and row.start < e:
                    out.append((s, e))
        except (OSError, ValueError):
            continue
    return sorted(set(out))


def _model_at(doc, seqid: str, start: int, end: int, strand: str):
    """The transcript with a CDS that overlaps [start, end) most on that strand."""
    best, most = None, 0
    for gid in doc.on_seq.get(seqid, ()):
        g = doc.genes.get(gid)
        if g is None or g.end <= start or g.start >= end:
            continue
        for t in g.transcripts:
            if not t.cds or (strand in "+-" and t.strand in "+-" and t.strand != strand):
                continue
            n = sum(max(0, min(b, end) - max(a, start)) for a, b in t.cds)
            if n > most:
                best, most = (g, t), n
    return best


def run_mode(table: Table, doc) -> str:
    """"genome", "protein" or "transcriptome": how the BUSCO run was made. A
    transcriptome run has places too, but on transcripts, not on the genome
    (qian 2026-11-30): its sequences are transcript IDs. BUSCO's short summary says
    the mode; else the sequence names tell."""
    if not table.genome_mode:
        return "protein"
    if table.path is not None:
        for f in list(table.path.parent.glob("short_summary*.txt")) + \
                list(table.path.parent.parent.glob("short_summary*.txt")):
            try:
                text = f.read_text(errors="replace")[:4000].lower()
            except OSError:
                continue
            if "mode: tran" in text or "mode is: tran" in text or "euk_tran" in text:
                return "transcriptome"
            if "mode: genome" in text or "mode is: genome" in text or "euk_genome" in text:
                return "genome"
    seqs = {r.seq for r in table.rows if r.status != "M" and r.seq}
    known = set(doc.on_seq) | {s.split()[0] for s in doc.on_seq}
    if seqs and not seqs & known:
        return "transcriptome"
    return "genome"


def _model_named(doc, name: str):
    """Protein mode: the transcript (or gene) a protein ID names."""
    gid = doc.tx_gene.get(name)
    if gid is not None:
        return doc.find(name)
    g = doc.genes.get(name)
    if g is not None:
        ts = [t for t in g.transcripts if t.cds]
        if ts:
            return g, max(ts, key=lambda t: sum(b - a for a, b in t.cds))
    for cut in (".p1", "-P1", ".1", "-RA"):       # a common suffix the FASTA added
        if name.endswith(cut) and name[: -len(cut)] in doc.tx_gene:
            return doc.find(name[: -len(cut)])
    return None


def import_table(doc, table: Table, lin: Lineage) -> tuple[list[str], list[str], dict]:
    """A BUSCO run's calls as our results file (notes on the models it found, its
    calls per BUSCO) and, in genome mode, the BUSCO genes no model holds as the
    "missing" track (a gene to add). Returns (results lines, missing lines, counts)."""
    from editbrowser.backends.gene_models import escape

    seq_of = {}
    for sid in doc.on_seq:
        seq_of[sid] = sid
    name_of = {gid: (getattr(g, "name", None) or gid) for gid, g in doc.genes.items()
               if g is not None}
    found: dict[str, list[tuple]] = {}         # busco -> [(gene, tx, row)]
    no_model: list[TableRow] = []
    unmatched = 0
    mode = run_mode(table, doc)
    by_place = mode == "genome"
    for r in table.rows:
        if r.status == "M":
            continue
        got = None
        if by_place and r.end > 0:
            sid = r.seq if r.seq in doc.on_seq else next(
                (s for s in doc.on_seq if s.split()[0] == r.seq), r.seq)
            got = _model_at(doc, sid, r.start, r.end, r.strand)
            if got is None:
                no_model.append(r)
                continue
        else:
            got = _model_named(doc, r.seq)
            if got is None:
                unmatched += 1
                continue
        found.setdefault(r.busco, []).append((got[0], got[1], r))
    status: dict[str, str] = {}
    genes: dict[str, list[str]] = {}
    notes: dict[str, str] = {}
    body: list[str] = []
    k = 0
    for bid in lin.ids():
        hits = found.get(bid, [])
        by_gene: dict[str, tuple] = {}
        for g, t, r in hits:                    # isoforms of one gene count once
            old = by_gene.get(g.id)
            if old is None or (r.status != "F", r.score) > (old[2].status != "F",
                                                            old[2].score):
                by_gene[g.id] = (g, t, r)
        done = [v for v in by_gene.values() if v[2].status != "F"]
        if done:
            st = "D" if len(done) > 1 else "S"
            use = sorted(done, key=lambda v: -v[2].score)
        elif by_gene:
            st, use = "F", sorted(by_gene.values(), key=lambda v: -v[2].score)
        else:
            status[bid], genes[bid] = "M", []
            continue
        status[bid] = st
        genes[bid] = [v[0].id for v in use]
        for g, t, r in use:
            partners = [partner_label(name_of, v[0].id, g.id) for v in use
                        if v[0] is not g] \
                if st == "D" else []
            gst = "F" if r.status == "F" else st
            desc = r.desc or lin.describe(bid)
            e = encode_entry(bid, gst, r.length or _protein_len(t), "", desc, partners,
                             cds_key(t))
            notes[t.id] = notes[t.id] + "|" + e if t.id in notes else e
            k += 1
            ident = f"busco{k}"
            parts = _run_exons(table, r) if by_place else []
            if not parts:
                parts = sorted(t.cds) or sorted(t.exons)
            attrs = (f"ID={ident};Name={escape(desc)};busco={escape(bid)};"
                     f"status={STATUS_NAMES.get(gst, gst)};protein={escape(t.id)};"
                     f"score={r.score:.1f};matched={r.length};source=BUSCO run")
            body.append("\t".join([g.seqid, "BUSCO", "BUSCO_" + STATUS_NAMES.get(gst, gst),
                                   str(parts[0][0] + 1), str(max(e for _s, e in parts)),
                                   ".", t.strand, ".", attrs]))
            for s, e in parts:
                body.append("\t".join([g.seqid, "BUSCO", "exon", str(s + 1), str(e), ".",
                                       t.strand, ".", f"Parent={ident}"]))
    n = max(1, len(status))
    c = {x: sum(1 for v in status.values() if v == x) for x in "SDFM"}
    pc = lambda x: f"{100.0 * x / n:.1f}%"      # noqa: E731
    summary = (f"C:{pc(c['S'] + c['D'])}[S:{pc(c['S'])},D:{pc(c['D'])}],F:{pc(c['F'])},"
               f"M:{pc(c['M'])},n:{len(status)}")
    src = table.path.name if table.path is not None else "full_table.tsv"
    head = ["##gff-version 3", f"# BUSCO {lin.name}: {summary}",
            f"# from a BUSCO run ({mode} mode, "
            f"{src})"]
    head += [f"##domains\t{tid}\t{v}" for tid, v in notes.items()]
    head.append(f"{LINEAGE_KEY}\t{lin.path}")
    head += [f"{STATUS_KEY}\t{bid}\t{st}\t{','.join(genes.get(bid) or []) or '-'}"
             for bid, st in status.items()]
    # BUSCO genes the run found in the genome where no model is: genes to add
    miss = ["##gff-version 3", f"# BUSCO {lin.name}: found by the BUSCO run where "
            "no gene model is"]
    seen = set()
    for j, r in enumerate(sorted(no_model, key=lambda r: -r.score), 1):
        if r.busco in seen or status.get(r.busco) != "M":
            continue
        seen.add(r.busco)
        cut = lin.cutoff.get(r.busco, 0.0)
        ident = f"cand{j}"
        desc = r.desc or lin.describe(r.busco)
        miss.append("\t".join([r.seq, "BUSCO", "BUSCO_candidate", str(r.start + 1),
                               str(r.end), f"{r.score:.1f}", r.strand or ".", ".",
                               f"ID={ident};Name={escape(desc)};busco={r.busco};"
                               f"score={r.score:.1f};cutoff={cut:.1f};source=BUSCO run"]))
        for s, e in _run_exons(table, r) or [(r.start, r.end)]:
            miss.append("\t".join([r.seq, "BUSCO", "exon", str(s + 1), str(e), ".",
                                   r.strand or ".", ".", f"Parent={ident}"]))
    counts = {"mode": mode,
              "matched": sum(len(v) for v in found.values()), "no_model": len(seen),
              "unmatched": unmatched, **c}
    return head + body, miss, counts


class _Names:
    """Sequence names only, for run_mode when no gene track is open."""

    def __init__(self, names) -> None:
        self.on_seq = {str(n): None for n in names}


def run_mode_on_genome(table: Table, names) -> str:
    """run_mode with only the genome's sequence names (no gene models open)."""
    return run_mode(table, _Names(names))


def genome_run_lines(table: Table, lin_name: str = "") -> tuple[list[str], dict]:
    """A genome mode run alone (qian 2026-12-11: no gene track needed): each BUSCO
    gene the run found, at its place in the genome, as GFF3 (BUSCO_complete,
    BUSCO_duplicated or BUSCO_fragmented with its exons). Returns (lines, counts:
    S D F M per BUSCO gene, n)."""
    from editbrowser.backends.gene_models import escape

    status: dict[str, str] = {}
    for r in table.rows:
        old = status.get(r.busco)
        if old is None or "SDFM".index(r.status) < "SDFM".index(old):
            status[r.busco] = r.status
    c = {x: sum(1 for v in status.values() if v == x) for x in "SDFM"}
    n = max(1, len(status))
    pc = lambda x: f"{100.0 * x / n:.1f}%"      # noqa: E731
    name = lin_name or table.lineage or "BUSCO"
    src = table.path.name if table.path is not None else "full_table.tsv"
    out = ["##gff-version 3",
           f"# BUSCO {name}: C:{pc(c['S'] + c['D'])}[S:{pc(c['S'])},D:{pc(c['D'])}],"
           f"F:{pc(c['F'])},M:{pc(c['M'])},n:{len(status)}",
           f"# from a BUSCO run (genome mode, {src}), no gene models"]
    k = 0
    for r in sorted((r for r in table.rows if r.status != "M" and r.end > 0),
                    key=lambda r: (r.seq, r.start)):
        k += 1
        ident = f"busco{k}"
        st = STATUS_NAMES.get(r.status, r.status)
        desc = r.desc or r.busco
        parts = _run_exons(table, r) or [(r.start, r.end)]
        out.append("\t".join([r.seq, "BUSCO", "BUSCO_" + st, str(r.start + 1),
                              str(r.end), f"{r.score:.1f}", r.strand or ".", ".",
                              f"ID={ident};Name={escape(desc)};busco={escape(r.busco)};"
                              f"status={st};score={r.score:.1f};matched={r.length};"
                              "source=BUSCO run"]))
        for s0, e0 in parts:
            out.append("\t".join([r.seq, "BUSCO", "exon", str(s0 + 1), str(e0), ".",
                                  r.strand or ".", ".", f"Parent={ident}"]))
    return out, {**c, "n": len(status), "placed": k}


def lineage_for_table(table: Table, hints=()) -> Path | None:
    """The lineage folder a run used: beside the run (busco_downloads) or in the
    places given."""
    name = table.lineage
    if not name:
        return None
    places = [Path(h) for h in hints if h]
    if table.path is not None:
        places += list(table.path.parents)[:5]
    for base in places:
        for cand in (base, base / name, base / "lineages" / name,
                     base / "busco_downloads" / "lineages" / name):
            if cand.name == name and is_lineage(cand):
                return cand
    return None
