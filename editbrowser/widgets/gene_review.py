"""The "To check" list of the Gene editor: every transcript of the editing track that
fails a check (splice site, intron without read support, CDS start / stop / frame).

The checks are the ones that turn a name red on the track (``gm.check_transcript``).
They are cheap: about 20 µs a transcript, so a 30,000-gene annotation is checked in
well under a second. The work is still done a slice at a time on a timer so the window
never waits, and after an edit only the genes that changed are checked again.

Bases come from the sequence on screen, or straight from the FASTA (one read per gene)
for the other sequences. Read support needs the whole-genome junction cache of an
alignment track (``.rvcov.npz``); without one the intron-support check is left out of
this list (the track still shows it for the region in view)."""

from __future__ import annotations

import time
from dataclasses import dataclass

from PySide6.QtCore import QObject, QTimer, Signal

from editbrowser.backends import gene_models as gm
from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import web_genome as wg

SLICE_MS = 12          # work per timer tick, so the window stays responsive
# While the view moves (scroll, zoom) the checks wait this long after the last move,
# so a whole-genome check (226,811 human GENCODE genes take minutes) never takes the
# window's time from drawing (qian 2026-12-15: browsing slow after Edit gene models).
QUIET_S = 0.4
KINDS = (("All problems", ""), ("Splice sites", "splice"), ("Read support", "reads"),
         ("CDS, start, stop", "cds"),
         ("TE overlap", "te"), ("Protein match", "protein"),
         ("Better model in another track", "other"))


def issue_kind(text: str) -> str:
    """"reads", "minor" (a GC–AG / AT–AC splice site), "splice" (any other
    non-canonical site), "te" (TEs cover the CDS) or "cds"."""
    import re

    if text.startswith(gm.MARKED_PROBLEM):
        return "marked"
    if text.startswith(BETTER_PREFIX):  # another track's model has more evidence
        return "other"
    if "read support" in text:
        return "reads"
    if text.startswith(gm.TE_OVERLAP_PREFIX):
        return "te"
    if "protein" in text.lower():       # the best matching protein disagrees
        return "protein"
    if text.startswith("Intron"):
        m = re.search(r" is (\w+)…(\w+), not", text)
        if m and gm.is_minor_site(m.group(1), m.group(2)):
            return "minor"
        return "splice"
    return "cds"


WORST_FIRST_KEY = "gene_editor/worst_first"
# how much each kind of problem weighs when the list puts the worst first: a broken
# protein (CDS, protein match, lost domain) or a marked problem most, a splice site,
# missing read support or TEs next, an alternative splice site least
SEVERITY = {"marked": 3.0, "protein": 3.0, "cds": 3.0, "splice": 2.0, "reads": 2.0,
            "te": 2.0, "other": 2.0, "minor": 0.5}
BETTER_PREFIX = "Better model in "


def worst_first() -> bool:
    """Curation › Show ▾ › Worst problems first (kept between sessions)."""
    from PySide6.QtCore import QSettings

    v = QSettings().value(WORST_FIRST_KEY, False)
    return v is True or str(v).lower() in ("true", "1")


def severity(flag) -> float:
    """How bad a flagged transcript is: its problems weighed by kind (SEVERITY)."""
    return sum(SEVERITY.get(issue_kind(i.text), 1.0) for i in flag.issues)


@dataclass
class Flag:
    """One transcript that fails at least one check."""
    gene: object               # gm.Gene (as checked; replaced by the next edit)
    tid: str
    name: str
    seqid: str
    start: int
    end: int
    issues: list               # gm.Issue
    kinds: frozenset

    def first(self) -> str:
        more = len(self.issues) - 1
        return self.issues[0].text + (f"  (+{more} more)" if more > 0 else "")


class GeneReview(QObject):
    """Keeps ``flags`` (gene id -> [Flag]) up to date for the editor's track."""

    changed = Signal()

    def __init__(self, editor) -> None:
        super().__init__(editor)
        self.editor = editor
        self.flags: dict[str, list[Flag]] = {}
        self._checked: dict[str, object] = {}     # gene id -> the Gene object checked
        self._todo: list[str] = []
        self._key = None
        self._rev = None
        self.total = 0
        self.done = 0
        self.version = 0          # changes whenever ``flags`` may have
        self.with_reads = False
        self.seconds = 0.0
        self._timer = QTimer(self)
        self._timer.setInterval(0)
        self._timer.timeout.connect(self._tick)
        self._fetchers: dict[str, object] = {}
        self._moved = 0.0             # when the view last moved (perf_counter)
        self._watched = None          # the canvas whose moves pause the checks
        # an online genome: genes checked before their bases were here, by sequence
        # (checked again as the bases come; never fetched for the checks)
        self._no_bases: dict[str, set] = {}
        self._gene_no_bases = False

    # ------------------------------------------------------------------ state

    @property
    def busy(self) -> bool:
        return bool(self._todo)

    def count(self) -> int:
        return sum(len(v) for v in self.flags.values())

    def gene_ids(self) -> set[str]:
        return set(self.flags)

    def ordered(self, kind: str = "") -> list[Flag]:
        """Flagged transcripts along the genome (sequence order of the annotation),
        or the worst first (``worst_first``), then along the genome."""
        t = self.editor.track()
        order = {s: i for i, s in enumerate(t.doc.seqids())} if t is not None else {}
        out = [f for fl in self.flags.values() for f in fl
               if not kind or kind in f.kinds]
        if worst_first():
            out.sort(key=lambda f: (-severity(f), order.get(f.seqid, 1 << 30), f.seqid,
                                    f.start, f.tid))
        else:
            out.sort(key=lambda f: (order.get(f.seqid, 1 << 30), f.seqid, f.start, f.tid))
        return out

    # ------------------------------------------------------------------ scheduling

    def _support_tracks(self) -> list:
        """Alignment tracks whose junctions cover the whole genome cheaply."""
        out = []
        for x in getattr(self.editor.canvas, "tracks", []):
            if x.kind != gt.KIND_ALIGNMENT or x.settings.get("gene_checks") is False:
                continue                     # not an RNA track, or left out by the user
            try:
                if x.has_junction_cache() and x.has_spliced_reads():
                    out.append(x)
            except AttributeError:
                continue
        return out

    def schedule(self) -> None:
        """Bring the list up to the track: everything again when the track, the
        accepted splice pairs or the read evidence changed, else the edited genes."""
        t = self.editor.track()
        if t is None:
            if self.flags or self._todo:
                self.flags, self._checked, self._todo = {}, {}, []
                self.total = self.done = 0
                self._key = None
                self.version += 1
                self.changed.emit()
            self._timer.stop()
            return
        from editbrowser.widgets.gene_editor import (allowed_canonical_sites,
                                                        te_overlap_share)

        support = self._support_tracks()
        # a RepeatMasker track loaded / closed, or the TE share changed: check again
        from editbrowser.backends.te_classes import is_te_track   # + GFFs marked TE

        rm = tuple(id(x) for x in getattr(self.editor.canvas, "tracks", ())
                   if is_te_track(x))
        from editbrowser.backends import protein_evidence as pe   # miniprot GFF too
        rm += tuple(id(x) for x in pe.protein_tracks(getattr(self.editor.canvas,
                                                             "tracks", ())))
        from editbrowser.backends import protein_domains as pd   # BUSCO results
        rm += tuple(id(x) for x in getattr(self.editor.canvas, "tracks", ())
                    if pd.is_domain_track(x))
        from editbrowser.backends import other_models as om   # Helixer, AUGUSTUS, …
        rm += tuple(id(x) for x in om.model_tracks(getattr(self.editor.canvas,
                                                           "tracks", ())))
        key = (id(t), id(t.doc), frozenset(allowed_canonical_sites()),
               tuple(id(x) for x in support), str(self.editor.owner._reference_fasta()),
               rm, te_overlap_share())
        if key != self._key:
            self._key = key
            self.flags, self._checked = {}, {}
            self._fetchers = {}
            self._no_bases = {}
            self._rev = None
            self.version += 1
            self.with_reads = bool(support)
        if self._rev == t.revision and not self._todo:
            return
        self._rev = t.revision
        genes = t.doc.genes
        for gid in [g for g in self._checked if g not in genes]:
            self._checked.pop(gid, None)
            self.flags.pop(gid, None)
        self._todo = [gid for gid, g in genes.items() if self._checked.get(gid) is not g]
        self.total = len(genes)
        self.done = self.total - len(self._todo)
        self._started = time.perf_counter()
        if self._todo:
            self._timer.start()
        else:
            self.changed.emit()

    def finish_now(self) -> None:
        """Check whatever is left straight away (a jump that needs the whole list)."""
        while self._todo:
            self._tick(budget=None)

    # ------------------------------------------------------------------ the work

    def _fetch_for(self, t, g):
        """fetch(start, end) for the bases around one gene, read once."""
        owner = self.editor.owner
        m = self.editor.canvas.model
        if m is not None and t.seqid_for(m.ref_id) == g.seqid:
            ref = m.reference or ""
            if len(ref) >= m.length > 0:
                if isinstance(ref, wg.PartRef):
                    # an online genome: only bases already here; reading others
                    # would ask the web for them, gene after gene
                    if not ref.is_known(g.start - 4, g.end + 4):
                        self._gene_no_bases = True
                        return None
                    return lambda s, e: str.__getitem__(ref, slice(max(0, s), max(0, e)))
                return lambda s, e: ref[max(0, s):max(0, e)]
        fai = getattr(owner, "_fai", {}) or {}
        path = owner._reference_fasta()
        if not fai or path is None:
            return None
        if self._web_genome(path):
            # bases of another sequence of an online genome: read only when it is in
            # view (each read here waited for the web on the window thread)
            self._gene_no_bases = True
            return None
        name = self._fetchers.get(g.seqid, ...)
        if name is ...:
            name = g.seqid if g.seqid in fai else gt.match_chrom(list(fai), g.seqid)
            self._fetchers[g.seqid] = name
        entry = fai.get(name) if name else None
        if entry is None:
            return None
        lo, hi = max(0, g.start - 4), g.end + 4
        try:
            win = gt.fetch_sequence(path, entry, lo, hi)
        except OSError:
            return None
        return lambda s, e: win[max(0, s - lo):max(0, e - lo)]

    def _web_genome(self, path) -> bool:
        key = str(path)
        got = self._fetchers.get(("web", key))
        if got is None:
            try:
                got = wg.is_web_genome(path)
            except Exception:  # noqa: BLE001 - read as a local file then
                got = False
            self._fetchers[("web", key)] = got
        return got

    def bases_came(self, spans) -> None:
        """Bases of the online sequence in view came (``spans``: [(start, end)]):
        genes there that were checked without them are checked again."""
        t = self.editor.track()
        m = getattr(self.editor.canvas, "model", None)
        if t is None or m is None or not self._no_bases:
            return
        seqid = t.seqid_for(m.ref_id)
        waiting = self._no_bases.get(seqid)
        ref = m.reference
        if not waiting or not isinstance(ref, wg.PartRef):
            return
        lo = min(a for a, _b in spans)
        hi = max(b for _a, b in spans)
        genes = t.doc.genes
        again = []
        for gid in list(waiting):
            g = genes.get(gid)
            if g is None:
                waiting.discard(gid)
                continue
            if g.end + 4 > lo and g.start - 4 < hi and ref.is_known(g.start - 4, g.end + 4):
                waiting.discard(gid)
                self._checked.pop(gid, None)
                again.append(gid)
        if again:
            self._todo.extend(again)
            self.done = max(0, self.done - len(again))
            if not self._timer.isActive():
                self._timer.start()

    def _watch_view(self) -> None:
        """Note each move of the view, so the checks wait while the user browses."""
        canvas = getattr(self.editor, "canvas", None)
        if canvas is None or canvas is self._watched:
            return
        sig = getattr(canvas, "viewChanged", None)
        if sig is None:
            return
        try:
            sig.connect(self._view_moved)
        except (RuntimeError, TypeError):
            return
        self._watched = canvas

    def _view_moved(self) -> None:
        self._moved = time.perf_counter()

    def _support(self, tracks, g, strand: str):
        if not tracks:
            return None
        out: dict = {}
        for x in tracks:
            try:
                rows = x.junctions(g.seqid, g.start, g.end)
            except Exception:       # noqa: BLE001 — a broken cache only loses this check
                continue
            for row in rows:
                plus, minus, unk = int(row[2]), int(row[3]), int(row[4])
                n = plus + unk if strand == "+" else minus + unk if strand == "-" \
                    else plus + minus + unk
                if n:
                    k = (int(row[0]), int(row[1]))
                    out[k] = out.get(k, 0) + n
        return out

    def check_gene(self, t, g, want, tracks) -> list[Flag]:
        from editbrowser.widgets.gene_editor import (canvas_domains,
                                                       canvas_protein_hits,
                                                       canvas_te_hits, te_overlap_share)

        self._gene_no_bases = False
        fetch = self._fetch_for(t, g)
        if self._gene_no_bases:
            self._no_bases.setdefault(g.seqid, set()).add(g.id)
        out = []
        from editbrowser.backends.te_classes import is_te_track

        same = getattr(self, "_per_tick", None)     # read once per tick (_tick)
        if same is None:
            same = (any(is_te_track(x) for x in getattr(self.editor.canvas, "tracks", ())),
                    te_overlap_share(), canvas_domains(self.editor.canvas))
        rm, share, doms = same
        for tr in g.transcripts:
            sup = self._support(tracks, g, tr.strand) if tracks and tr.introns() else (
                {} if tracks else None)
            # the curator's ✕ Problem / not a problem is part of the answer
            te = canvas_te_hits(self.editor.canvas, tr.start, tr.end, g.seqid) \
                if rm else None
            prot = canvas_protein_hits(self.editor.canvas, tr.start, tr.end, g.seqid) \
                if tr.cds else None
            raw = gm.check_transcript(tr, fetch, sup, allowed=want, te=te,
                                      te_share=share, prot=prot, domains=doms)
            better = self.better_model(g, tr, sup, fetch)
            found = gm.with_curator_flag(tr, raw + ([better] if better else []))
            if found:
                name = g.name if len(g.transcripts) == 1 else f"{g.name} ({tr.name})"
                out.append(Flag(g, tr.id, name, g.seqid, tr.start, tr.end, found,
                                frozenset(issue_kind(i.text) for i in found)))
        return out

    def better_model(self, g, tr, sup, fetch):
        """An issue when another track's model at this transcript is clearly better
        supported (other_models.rank), else None."""
        try:
            from editbrowser.backends import other_models as om
            from editbrowser.widgets.gene_editor import canvas_protein_hits

            tracks = getattr(self.editor.canvas, "tracks", ())
            if not om.model_tracks(tracks):
                return None
            found = om.find(tracks, g.seqid, g, tr, sup)
            if not found:
                return None
            om.rank(found, tr, sup, canvas_protein_hits(
                self.editor.canvas, g.start, g.end, g.seqid), fetch)
            best = next((x for x in found if x.better), None)
        except Exception:           # noqa: BLE001 - a broken track only loses this check
            return None
        if best is None:
            return None
        return gm.Issue(f"{BETTER_PREFIX}{best.source} ({best.tid}): {best.better}")

    def _tick(self, budget: float | None = SLICE_MS / 1000) -> None:
        t = self.editor.track()
        if t is None:
            self._todo = []
            self._timer.stop()
            return
        if budget is not None:
            self._watch_view()
            wait = self._moved + QUIET_S - time.perf_counter()
            if wait > 0:
                # the user is scrolling or zooming: drawing first, checks after
                self._timer.start(int(wait * 1000) + 1)
                return
            if self._timer.interval():
                self._timer.setInterval(0)
        from editbrowser.widgets.gene_editor import allowed_canonical_sites

        want = allowed_canonical_sites()
        tracks = self._support_tracks() if self.with_reads else []
        genes = t.doc.genes
        t0 = time.perf_counter()
        # the same for every gene of this tick: the TE tracks, the TE share setting
        # and the domain hits (read again per gene: thousands of settings reads)
        self._per_tick = None
        try:
            from editbrowser.backends.te_classes import is_te_track
            from editbrowser.widgets.gene_editor import canvas_domains, te_overlap_share

            self._per_tick = (
                any(is_te_track(x) for x in getattr(self.editor.canvas, "tracks", ())),
                te_overlap_share(), canvas_domains(self.editor.canvas))
        except Exception:  # noqa: BLE001 - each gene then reads them itself
            self._per_tick = None
        try:
            self._check_todo(t, genes, want, tracks, t0, budget)
        finally:
            self._per_tick = None
        self.version += 1
        if not self._todo:
            self._timer.stop()
            self.done = self.total
            self.seconds = time.perf_counter() - getattr(self, "_started", t0)
        self.changed.emit()

    def _check_todo(self, t, genes, want, tracks, t0, budget) -> None:
        while self._todo:
            gid = self._todo.pop()
            g = genes.get(gid)
            if g is None:
                continue
            got = self.check_gene(t, g, want, tracks)
            self._checked[gid] = g
            if got:
                self.flags[gid] = got
            else:
                self.flags.pop(gid, None)
            self.done += 1
            if budget is not None and time.perf_counter() - t0 > budget:
                break
