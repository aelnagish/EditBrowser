"""Other gene models at a gene: the models other annotation tracks (Helixer, AUGUSTUS,
BRAKER, StringTie, miniprot, an older release) have where the edit track has a gene.

Editing stays on one GFF (the edit track); these are the alternatives the Curate card
lists under the selected transcript. Each one says how it differs from that transcript
("skips exon 3", "other CDS"), and can be put in its place, added as an isoform or
copied as a new gene (``gene_copy`` does the copying, so undo, history, team records
and ``copied_from`` work as for every edit).

Models are read from the tracks' own indexes (the drawn items), never by parsing the
whole file, so the card stays quick with 30,000-gene annotations."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from genomebrowser.backends import gene_models as gm

MAX_ROWS = 6            # other models listed on the card (the most different last)

# Which GFF tracks are compared with the editing track is the user's choice (qian
# 2026-12-05): track right-click › Compare with editing track. Kept in the track's
# settings (saved with a session) and per file, as Denote as TEs is.
COMPARE_SETTING = "compare_models"
_REMEMBER_KEY = "compare_tracks/files"


def _remembered_files() -> list[str]:
    import json

    try:
        from PySide6.QtCore import QSettings

        got = QSettings().value(_REMEMBER_KEY, "")
    except Exception:                    # noqa: BLE001 - no settings: nothing remembered
        return []
    if isinstance(got, (list, tuple)):
        return [str(x) for x in got if x]
    try:
        out = json.loads(got) if got else []
    except (TypeError, ValueError):
        return []
    return [str(x) for x in out] if isinstance(out, list) else []


def _remember_file(path, on: bool) -> None:
    import json

    key = str(path)
    files = [f for f in _remembered_files() if f != key]
    if on:
        files.append(key)
    try:
        from PySide6.QtCore import QSettings

        QSettings().setValue(_REMEMBER_KEY, json.dumps(files[-500:]))
    except Exception:                    # noqa: BLE001 - only the memory of it is lost
        pass


def can_compare(t) -> bool:
    """A read-only GFF / GTF track with gene models (exons or CDS), not a TE track."""
    from genomebrowser.backends import genome_tracks as gt

    if getattr(t, "kind", None) != gt.KIND_ANNOTATION or getattr(t, "editable", False) \
            or getattr(t, "doc", None) is not None or getattr(t, "team_blocks", False):
        return False
    if getattr(t, "format", "annotation") not in ("annotation", ""):
        return False
    path = getattr(t, "path", None)
    if path is None:
        return False
    try:
        key = (str(path), Path(path).stat().st_mtime_ns)
    except OSError:
        return False
    got = t.__dict__.get("_models_ok")
    if got is None or got[0] != key:
        ok = gm.has_gene_models(Path(path))
        if ok:
            try:
                from genomebrowser.backends import protein_domains

                ok = not protein_domains.is_domain_track(t)
            except Exception:            # noqa: BLE001 - an odd file: keep it
                pass
        got = (key, ok)
        t.__dict__["_models_ok"] = got
    if not got[1]:
        return False
    try:
        from genomebrowser.backends import te_classes

        return not te_classes.is_te_track(t)
    except Exception:                    # noqa: BLE001
        return True


def is_compared(t) -> bool:
    """The user ticked Compare with editing track on this track (this session, else
    the last time this file was open)."""
    on = (getattr(t, "settings", None) or {}).get(COMPARE_SETTING)
    if on is None:
        memo = t.__dict__
        on = memo.get("_compare_remembered")
        if on is None:
            on = memo["_compare_remembered"] = \
                str(getattr(t, "path", "")) in _remembered_files()
    return bool(on)


def set_compared(t, on: bool) -> None:
    t.settings[COMPARE_SETTING] = bool(on)
    t.__dict__.pop("_compare_remembered", None)
    _remember_file(getattr(t, "path", ""), bool(on))


@dataclass
class OtherModel:
    source: str                         # the track's name (file name without extension)
    track: object
    item: object                        # the track's transcript item
    tid: str
    gene_id: str
    strand: str
    exons: list[tuple[int, int]]
    cds: list[tuple[int, int]] = field(default_factory=list)
    diff: str = ""                      # how it differs from the transcript ("" = same)
    introns: int = 0
    supported: int = 0                  # of its introns, those the reads show
    ref_id: str = ""
    score: "Score | None" = None        # its evidence (``evaluate``)
    better: str = ""                    # why it is better than the transcript ("" = not)

    @property
    def same(self) -> bool:
        return not self.diff

    def evidence(self, reads: bool) -> str:
        """ "3 of 4 introns in reads" (nothing without reads or introns)."""
        if not reads or not self.introns:
            return ""
        if self.supported == self.introns:
            return "all introns in reads" if self.introns > 1 else "intron in reads"
        return f"{self.supported} of {self.introns} introns in reads"


def source_name(track) -> str:
    """A short name for the track: its name without .gff3 / .gtf / .gz."""
    name = str(getattr(track, "name", "") or Path(str(getattr(track, "path", ""))).name)
    low = name.lower()
    for ext in (".gz", ".gff3", ".gff", ".gtf", ".bed"):
        if low.endswith(ext):
            name, low = name[: -len(ext)], low[: -len(ext)]
    return name or "Other"


def model_tracks(tracks) -> list:
    """The GFF tracks the user chose to compare with the editing track (Compare with
    editing track); protein (miniprot) tracks and the edit track's own source file
    are left out."""
    try:
        from genomebrowser.backends import protein_evidence

        proteins = {id(x) for x in protein_evidence.protein_tracks(tracks)}
    except Exception:                    # noqa: BLE001 - no protein tracks then
        proteins = set()
    edited = [Path(str(x.path)).name for x in tracks or ()
              if getattr(x, "doc", None) is not None]
    return [t for t in tracks or ()
            if id(t) not in proteins and is_compared(t) and can_compare(t)
            and not _made_from(t, edited)]


def _made_from(track, edited: list[str]) -> bool:
    """True when an edit track is the working copy of this track's file."""
    try:
        name = gm.curated_path(Path(str(track.path))).name
    except Exception:                    # noqa: BLE001
        return False
    stem = gm.curated_stem(name)
    return any(e == name or e.startswith(stem + ".") for e in edited)


def _index(track, seqid: str):
    chroms = getattr(track, "_chroms", None) or {}
    idx = chroms.get(seqid)
    if idx is None:
        from genomebrowser.backends import genome_tracks as gt

        names = track.__dict__.setdefault("_models_names", {})
        if seqid not in names:
            names[seqid] = gt.match_chrom(chroms, seqid)
        idx = chroms.get(names[seqid]) if names[seqid] else None
    return idx


def _exons_of(item) -> list[tuple[int, int]]:
    blocks = gm.blocks_of(item) if getattr(item, "blocks", None) else []
    return blocks or [(item.start, item.end)]


def _is_transcript(item) -> bool:
    """A transcript of a gene model (a gene's own bar and its loose parts are not)."""
    info = getattr(item, "info", None) or {}
    if "_gid" in info or str(item.kind).lower() in ("gene", "pseudogene"):
        return False
    if str(item.kind).lower() in ("exon", "cds", "five_prime_utr", "three_prime_utr",
                                  "start_codon", "stop_codon", "intron", "utr"):
        return False
    return bool(getattr(item, "blocks", None) or getattr(item, "thick", None))


def _overlap(a, b) -> int:
    n = 0
    for s, e in a:
        for x, y in b:
            lo, hi = max(s, x), min(e, y)
            if hi > lo:
                n += hi - lo
    return n


def difference(t: gm.Transcript, exons, cds) -> str:
    """How a model differs from transcript ``t``, in the words the isoform rows use
    ("skips exon 3; other start or end"), plus "other CDS" / "no CDS"; "" when it is
    the same model (exons and CDS)."""
    exons = gm.merge_intervals(exons)
    cds = sorted(cds)
    same_chain = [(a[1], b[0]) for a, b in zip(exons, exons[1:])] == t.introns()
    parts: list[str] = []
    if not same_chain:
        introns = [(a[1], b[0]) for a, b in zip(exons, exons[1:])]
        one = gm.Gene("x", "x", transcripts=[t])
        try:
            text, _tid = gm._against_annotation(one, exons, introns)
        except Exception:                # noqa: BLE001 - only the words are lost
            text = ""
        if len(exons) == 1 and len(t.exons) > 1:
            text = "one exon, no introns"
        parts.append(text or f"{len(exons)} exons")
    elif (exons[0][0], exons[-1][1]) != (t.start, t.end):
        parts.append("other start or end")
    if cds != sorted(t.cds):
        if not cds:
            parts.append("no CDS")
        elif not t.cds:
            parts.append("has a CDS")
        elif same_chain or "CDS" not in " ".join(parts):
            a, b = cds[0][0], cds[-1][1]
            s0, e0 = t.cds[0][0], t.cds[-1][1]
            rev = t.strand == "-"
            begin, stop = ((b != e0), (a != s0)) if rev else ((a != s0), (b != e0))
            if same_chain and begin and not stop:
                parts.append("other CDS start")
            elif same_chain and stop and not begin:
                parts.append("other CDS end")
            else:
                parts.append("other CDS")
    # one entry per kind, in order
    seen, out = set(), []
    for p in parts:
        for x in p.split("; "):
            if x and x not in seen:
                seen.add(x)
                out.append(x)
    return "; ".join(out)


def find(tracks, ref_id: str, g: gm.Gene, t: gm.Transcript, junctions=None) -> list[OtherModel]:
    """The models of the other tracks on ``t``'s strand whose exons overlap the gene's;
    the ones that differ from ``t`` first (best read support, then fewest changes), the
    ones equal to ``t`` last. Every model is listed once per track."""
    out: list[OtherModel] = []
    gene_exons = gm.merge_intervals([e for x in g.transcripts for e in x.exons])
    for track in model_tracks(tracks):
        idx = _index(track, ref_id)
        if idx is None:
            continue
        name = source_name(track)
        seen: set = set()
        for i in idx.query(g.start, g.end):
            it = idx.items[i]
            if not _is_transcript(it) or it.strand != t.strand:
                continue
            exons = gm.merge_intervals(_exons_of(it))
            if _overlap(exons, gene_exons) <= 0:
                continue
            cds = gm.merge_intervals(list(it.thick or ()))
            key = (tuple(exons), tuple(cds))
            if key in seen:
                continue
            seen.add(key)
            info = it.info or {}
            tid = str(info.get("ID") or info.get("transcript_id") or it.name or "")
            gid = str(info.get("Parent") or info.get("gene_id") or "").split(",")[0]
            introns = [(a[1], b[0]) for a, b in zip(exons, exons[1:])]
            ok = sum(1 for s, e in introns if gm.intron_supported(junctions or {}, s, e))
            out.append(OtherModel(name, track, it, tid, gid, it.strand, exons, cds,
                                  difference(t, exons, cds), len(introns), ok, ref_id))
    reads = junctions is not None

    def rank(m: OtherModel):
        share = m.supported / m.introns if (reads and m.introns) else 0.0
        return (m.same, -share, m.diff.count(";"), m.source.lower(), m.exons[0][0])

    return sorted(out, key=rank)


def transcript_of(m: OtherModel, tid: str = "", kind: str = "mRNA") -> gm.Transcript:
    """The model as a transcript to copy (exons, CDS; the strand of the model)."""
    tr = gm.Transcript(tid or m.tid or "copy", m.strand, kind, list(m.exons), list(m.cds))
    if m.tid:
        tr.attrs["Name"] = gm.escape(m.tid)
    return tr


def gene_of(m: OtherModel) -> gm.Gene:
    """The model's whole gene (all its transcripts in the track) as a gene to copy."""
    idx = _index(m.track, m.ref_id)
    lo, hi = m.item.start, m.item.end
    if idx is not None and m.gene_id:
        for i in idx.query(lo, hi):
            it = idx.items[i]
            info = it.info or {}
            if info.get("_gid") == m.gene_id or (info.get("ID") == m.gene_id
                                                 and not _is_transcript(it)):
                lo, hi = min(lo, it.start), max(hi, it.end)
    parts, seen = [], set()
    for i in (idx.query(lo, hi) if idx is not None else ()):
        it = idx.items[i]
        info = it.info or {}
        parent = str(info.get("Parent") or info.get("gene_id") or "").split(",")[0]
        if not _is_transcript(it) or it.strand != m.strand:
            continue
        if it is not m.item and (not m.gene_id or parent != m.gene_id):
            continue
        tid = str(info.get("ID") or info.get("transcript_id") or it.name or "")
        if tid in seen:
            continue
        seen.add(tid)
        parts.append(gm.Transcript(tid or f"{m.gene_id}.{len(parts) + 1}", it.strand,
                                   "mRNA", gm.merge_intervals(_exons_of(it)),
                                   gm.merge_intervals(list(it.thick or ()))))
    if not parts:
        parts = [transcript_of(m)]
    return gm.Gene(m.gene_id or f"{m.tid}.gene", m.ref_id, "gene", {}, transcripts=parts)


# ------------------------------------------------------------------ evaluation
#
# RefAnno's idea (design doc, 2026-12-04): rank by evidence tier first and by detail
# second, never by one blended score, so the reason can be said in words.
#   2 all introns in reads, 3 protein full length, 4 some introns in reads (none
#   contradicted), 5 files agree, 6 one file only; an intron the reads contradict
#   (they splice elsewhere there) costs a tier; a stop inside the CDS or a broken
#   frame puts the model last (9).

TIER_WORDS = {2: "all introns in reads", 3: "protein full length",
              4: "some introns in reads", 5: "tracks agree", 6: "no evidence",
              7: "no evidence", 8: "no evidence", 9: "broken CDS"}
CONTRADICT_MIN = 5          # reads splicing elsewhere over an unsupported intron
PROTEIN_FULL = 0.8          # a protein sharing this much of the CDS (both ways)


@dataclass
class Score:
    tier: int
    introns: int = 0
    supported: int = 0
    contradicted: list = field(default_factory=list)   # [(start, end, reads elsewhere)]
    protein: str = ""                                  # the best protein's name
    protein_share: float = 0.0
    files: int = 1                                     # tracks with this intron chain
    complete: bool | None = None                       # ATG … stop (None: unknown)
    faults: list = field(default_factory=list)         # "stop codon inside the CDS"

    def key(self):
        """Smaller is better."""
        share = self.supported / self.introns if self.introns else 0.0
        return (self.tier, 0 if self.complete in (True, None) else 1, -share,
                -self.protein_share, -self.files)

    def words(self) -> str:
        """ "all 4 introns in reads; protein P1 96%" (the facts behind the tier)."""
        out = []
        if self.faults:
            out.append(self.faults[0])
        if self.introns:
            if self.supported == self.introns:
                out.append(f"all {self.introns} introns in reads" if self.introns > 1
                           else "its intron in reads")
            elif self.supported:
                out.append(f"{self.supported} of {self.introns} introns in reads")
        if self.contradicted:
            n = len(self.contradicted)
            out.append(f"{n} intron{'s' if n > 1 else ''} the reads splice elsewhere")
        if self.protein and self.protein_share >= PROTEIN_FULL:
            out.append(f"protein {self.protein} full length")
        elif self.protein:
            out.append(f"protein {self.protein} {round(100 * self.protein_share)}%")
        if self.files > 1:
            out.append(f"{self.files} tracks agree")
        if self.complete is False and not self.faults:
            out.append("incomplete CDS")
        return "; ".join(out)


def _chain(exons, cds) -> tuple:
    """What two models must share to count as the same: the CDS intron chain (the
    exon chain when there is no CDS)."""
    parts = gm.merge_intervals(cds) if cds else gm.merge_intervals(exons)
    return tuple((a[1], b[0]) for a, b in zip(parts, parts[1:])) or (
        (parts[0][0], parts[-1][1]) if parts else ())


def evaluate(strand: str, exons, cds, junctions=None, prot=None, fetch=None,
             files: int = 1) -> Score:
    """The evidence for one model: read introns (``junctions``; None = no reads
    loaded), proteins (``prot``: protein_evidence hits; None = none loaded), the
    reference (``fetch``) for the ORF, and how many tracks have this chain."""
    exons = gm.merge_intervals(exons)
    tr = gm.Transcript("candidate", strand, "mRNA", exons, sorted(cds))
    introns = tr.introns()
    sc = Score(6, len(introns), files=files)
    if junctions is not None:
        for s, e in introns:
            if gm.intron_supported(junctions, s, e):
                sc.supported += 1
                continue
            rival, most = gm.intron_rival(junctions, s, e)
            if rival is not None and most >= CONTRADICT_MIN:
                sc.contradicted.append((s, e, most))
    if prot and tr.cds:
        try:
            from genomebrowser.backends import protein_evidence as pe

            got = pe.matching(tr, prot)
            if got:
                h, shared = got[0]
                size = sum(b - a for a, b in gm.merge_intervals(tr.cds))
                hsize = sum(b - a for a, b in h.cds) or size
                sc.protein = h.protein
                sc.protein_share = min(shared / max(1, size), shared / max(1, hsize))
                cov = h.coverage
                if cov is not None and cov < PROTEIN_FULL:
                    sc.protein_share = min(sc.protein_share, cov)
        except Exception:                # noqa: BLE001 - only the protein part is lost
            pass
    if fetch is not None and tr.cds:
        try:
            issues = [i.text for i in gm.check_transcript(tr, fetch, None)]
        except Exception:                # noqa: BLE001
            issues = []
        for text in issues:
            low = text.lower()
            if "stop codon inside" in low:
                sc.faults.append("stop codon inside the CDS")
            elif "whole number of codons" in low or "does not follow" in low:
                sc.faults.append("CDS frame broken")
        sc.complete = not any(("not ATG" in x) or ("not a stop codon" in x) for x in issues)
    if sc.faults:
        sc.tier = 9
        return sc
    if sc.introns and sc.supported == sc.introns:
        sc.tier = 2
    elif sc.protein and sc.protein_share >= PROTEIN_FULL:
        sc.tier = 3
    elif sc.supported:
        sc.tier = 4
    elif files >= 2:
        sc.tier = 5
    if sc.contradicted:
        sc.tier = min(8, sc.tier + 1)
    return sc


def why_better(mine: Score, other: Score) -> str:
    """Why ``other`` is clearly better than the transcript's ``mine`` ("" when it is
    not: a tier above, or the same tier with a complete CDS where the transcript's is
    broken or incomplete). Close calls are left to the curator."""
    if other.tier < mine.tier:
        pass
    elif other.tier == mine.tier and other.complete is True and mine.complete is False:
        pass
    else:
        return ""
    have = other.words() or TIER_WORDS.get(other.tier, "")
    lack = mine.words() or TIER_WORDS.get(mine.tier, "")
    return f"{have} (this transcript: {lack})"


def rank(models: list[OtherModel], t: gm.Transcript, junctions=None, prot=None,
         fetch=None) -> Score:
    """Score every model and the transcript; mark models clearly better than it
    (``better``) and sort: better first, then by evidence, equal models last.
    Returns the transcript's own score."""
    chains: dict = {}
    for m in models:
        chains.setdefault(_chain(m.exons, m.cds), set()).add(m.source)
    mine_chain = _chain(t.exons, t.cds)
    mine = evaluate(t.strand, t.exons, t.cds, junctions, prot, fetch,
                    files=len(chains.get(mine_chain, set()) | {"edit"}))
    for m in models:
        c = _chain(m.exons, m.cds)
        n = len(chains.get(c, set())) + (1 if c == mine_chain else 0)
        m.score = evaluate(m.strand, m.exons, m.cds, junctions, prot, fetch, files=n)
        m.better = "" if m.same else why_better(mine, m.score)
    models.sort(key=lambda m: (m.same, not m.better, m.score.key(), m.diff.count(";"),
                               m.source.lower()))
    return mine
