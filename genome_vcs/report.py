"""The curation report: every recorded change, one row per change to a transcript.

Built from the save points (commits) of a branch, oldest first, plus the edits not in a
save point yet. Each row says when, who, which gene and transcript, where on the genome
(the part that changed, 1-based as in GFF3), what changed, the value before and after,
and the note that came with it (a status change carries who approved it; a manager's
word carries its note). Rows can be read by transcript (gene -> transcript -> changes)
or by position (chromosome, then start).

It knows nothing about Qt: the GenomeBrowser window (widgets/curation_report.py) shows
it, and ``to_tsv`` / ``to_html`` write it as files.
"""

from __future__ import annotations

import datetime as _dt
import html
import re
from dataclasses import dataclass, field
from urllib.parse import unquote

from genome_vcs import diff as df
from genome_vcs import serialization as ser

# the kinds of change, in the order the report lists them
GENE, TRANSCRIPT, EXON, CDS, PART, STRAND, STATUS, NOTE, ATTR, MANAGER, TWO = (
    "Gene", "Transcript", "Exon", "CDS", "UTR / other part", "Strand", "Status", "Note",
    "Attribute", "Manager", "Two versions")
KINDS = (GENE, TRANSCRIPT, EXON, CDS, PART, STRAND, STATUS, NOTE, ATTR, MANAGER, TWO)

# attributes told inside the status row (who approved it, when, who edited it after)
_WITH_STATUS = ("approved_by", "approved_at", "edited_by", "confirmed_by", "confirmed_at")
_NOTE_KEYS = ("Note", "note", "comment", "curator_note")
NOT_SAVED = "not saved"           # the commit id of the edits not in a save point yet


@dataclass
class Row:
    """One change to one transcript (or to the gene itself: transcript "")."""
    time: str                     # ISO time of the save point
    who: str
    commit: str                   # save point id ("not saved": edits since the last one)
    gene: str
    transcript: str
    seqid: str
    start: int                    # the part that changed, 1-based, inclusive
    end: int
    strand: str
    kind: str
    what: str                     # "Exon 3 moved", "Status", "Transcript added", ...
    before: str
    after: str
    note: str = ""
    sync: bool = False            # made when a Sync put two members' work together
    message: str = ""             # the save point's message

    @property
    def where(self) -> str:
        if not self.seqid:
            return ""
        return f"{self.seqid}:{self.start:,}-{self.end:,}"


@dataclass
class GeneTrail:
    """A gene's versions: as the team started (None: a new gene), each save point that
    changed it (commit, time, who, text before, text after), and now (None: deleted)."""
    gene: str
    start: str | None = None
    steps: list[tuple[str, str, str, str | None, str | None]] = field(default_factory=list)
    now: str | None = None

    @property
    def place(self) -> tuple[str, int, int, str]:
        return ser.unit_place(self.now or self.start or next(
            (b or a for _c, _t, _w, a, b in reversed(self.steps) if b or a), "") or "")


@dataclass
class Report:
    rows: list[Row]
    genes: dict[str, GeneTrail]
    first: str = ""               # time of the first save point (the team's start)
    last: str = ""
    branch: str = ""

    # the two ways to read it -------------------------------------------------

    def by_transcript(self) -> list[tuple[str, list[tuple[str, list[Row]]]]]:
        """[(gene, [(transcript, rows oldest first)])], genes in genome order;
        the gene's own changes (transcript "") come first."""
        tree: dict[str, dict[str, list[Row]]] = {}
        for r in self.rows:
            tree.setdefault(r.gene, {}).setdefault(r.transcript, []).append(r)
        out = []
        for g in sorted(tree, key=lambda g: _place_key(self.place_of(g)) + (g,)):
            txs = tree[g]
            out.append((g, [(t, sorted(txs[t], key=_time_key))
                            for t in sorted(txs, key=lambda t: (t != "", _natural(t)))]))
        return out

    def by_position(self) -> list[Row]:
        """Every row, by chromosome (natural order), start, end, then time."""
        return sorted(self.rows, key=lambda r: (_natural(r.seqid), r.start, r.end,
                                                _natural(r.gene), _natural(r.transcript),
                                                _time_key(r)))

    def place_of(self, gene: str) -> tuple[str, int, int, str]:
        g = self.genes.get(gene)
        if g is not None:
            return g.place
        r = next((r for r in self.rows if r.gene == gene), None)
        return (r.seqid, r.start, r.end, r.strand) if r else ("", 0, 0, ".")

    def summary(self) -> dict:
        """Counts for the top of the report."""
        kinds: dict[str, int] = {}
        for r in self.rows:
            kinds[r.kind] = kinds.get(r.kind, 0) + 1
        added = sum(1 for g in self.genes.values() if g.start is None and g.now is not None)
        removed = sum(1 for g in self.genes.values() if g.start is not None and g.now is None)
        return {"rows": len(self.rows),
                "genes": len({r.gene for r in self.rows}),
                "transcripts": len({(r.gene, r.transcript) for r in self.rows
                                    if r.transcript}),
                "people": sorted({r.who for r in self.rows if r.who}),
                "kinds": kinds, "genes_added": added, "genes_removed": removed,
                "save_points": len({r.commit for r in self.rows})}

    def filtered(self, text: str = "", who: str = "", kind: str = "") -> "Report":
        """The rows a search, a person and a kind leave (empty: any)."""
        words = text.lower().split()

        def keep(r: Row) -> bool:
            if who and r.who != who:
                return False
            if kind and r.kind != kind:
                return False
            if words:
                hay = " ".join((r.gene, r.transcript, r.where, r.seqid, r.who, r.what,
                                r.before, r.after, r.note, r.kind)).lower()
                return all(w in hay for w in words)
            return True

        rows = [r for r in self.rows if keep(r)]
        return Report(rows, self.genes, self.first, self.last, self.branch)


# ---------------------------------------------------------------- building it


def build(repo, ref: str | None = None, working: bool = True,
          genes: set[str] | None = None, progress=None) -> Report:
    """The report of a branch (default: this one), with the edits not in a save point
    yet when ``working``. ``genes``: only these genes. ``progress(frac)`` is called now
    and then (0..1)."""
    tip = repo.resolve_ref(ref) if ref else repo.head_commit()
    if tip is None:
        return Report([], {}, branch=ref or repo.head)
    graph = repo._graph()
    ids = repo.ancestors(tip, graph)
    commits = sorted((repo.get_commit(c) for c in ids), key=lambda c: (c.depth, c.time))
    children: dict[str, int] = {}
    for c in commits:
        for p in (c.parent, c.parent2):
            if p:
                children[p] = children.get(p, 0) + 1
    states: dict[str, dict[str, str]] = {}
    rows: list[Row] = []
    trails: dict[str, GeneTrail] = {}

    def wanted(unit: str) -> bool:
        if unit in (ser.HEADER, ser.FASTA):
            return False
        g = _gene_of(unit)
        return genes is None or g in genes

    def changes_of(cid: str) -> list[tuple[str, str | None]]:
        return repo.db.execute("SELECT unit, hash FROM changes WHERE commit_id=?",
                               (cid,)).fetchall()

    def state_of(cid: str) -> dict[str, str]:
        got = states.get(cid)
        return got if got is not None else repo.state(cid)

    root = None
    n = len(commits)
    for i, c in enumerate(commits):
        if progress is not None and i % 20 == 0:
            progress(i / max(1, n))
        before = state_of(c.parent) if c.parent else {}
        now = dict(before)
        changed = changes_of(c.id)
        for unit, h in changed:
            if h is None:
                now.pop(unit, None)
            else:
                now[unit] = h
        states[c.id] = now
        if c.parent is None and root is None:
            root = c
            for unit, h in now.items():
                if wanted(unit) and not ser.is_extra(unit):
                    trails.setdefault(unit, GeneTrail(unit)).start = repo.blob(h)
        else:
            other = state_of(c.parent2) if c.parent2 else None
            for unit, h in sorted(changed):
                if not wanted(unit):
                    continue
                if other is not None and other.get(unit) == h:
                    continue           # taken whole from the other side: told there
                ha = before.get(unit)
                ta = repo.blob(ha) if ha else None
                tb = repo.blob(h) if h else None
                rows += _unit_rows(unit, ta, tb, c.time, c.author, c.id,
                                   sync=c.parent2 is not None, message=c.message)
                if not ser.is_extra(unit) and ser.semantic(ta) != ser.semantic(tb):
                    trails.setdefault(unit, GeneTrail(unit)).steps.append(
                        (c.id, c.time, c.author, ta, tb))
        for p in (c.parent, c.parent2):
            if p and p in states:
                children[p] -= 1
                if children[p] <= 0 and p != tip:
                    del states[p]
    head = states.get(tip) or repo.state(tip)
    final = head
    if working:
        try:
            final = repo.read_working()
        except Exception:                  # noqa: BLE001 - no file: the save point
            final = head
        when = _dt.datetime.now(_dt.timezone.utc).replace(microsecond=0).isoformat()
        for unit in sorted(set(head) | set(final)):
            if head.get(unit) == final.get(unit) or not wanted(unit):
                continue
            ta = repo.blob(head[unit]) if unit in head else None
            tb = repo.blob(final[unit]) if unit in final else None
            got = _unit_rows(unit, ta, tb, when, repo.user or "", NOT_SAVED,
                             message="Not in a save point yet")
            if got:
                rows += got
                if not ser.is_extra(unit):
                    trails.setdefault(unit, GeneTrail(unit)).steps.append(
                        (NOT_SAVED, when, repo.user or "", ta, tb))
    for unit, trail in trails.items():
        h = final.get(unit)
        trail.now = repo.blob(h) if h else None
    # genes the team never changed are not in the report
    trails = {u: t for u, t in trails.items() if t.steps}
    if progress is not None:
        progress(1.0)
    times = sorted(r.time for r in rows)
    return Report(rows, trails, first=root.time if root else (times[0] if times else ""),
                  last=times[-1] if times else "", branch=ref or repo.head)


def _gene_of(unit: str) -> str:
    for pre in (ser.REVIEW, ser.TWO):
        if unit.startswith(pre):
            return unit[len(pre):]
    return unit


# ------------------------------------------------------------- one gene's rows


def _unit_rows(unit: str, a: str | None, b: str | None, time: str, who: str, cid: str,
               sync: bool = False, message: str = "") -> list[Row]:
    def row(tx, place, kind, what, before="", after="", note=""):
        seqid, s, e, strand = place
        return Row(time, who, cid, gene, tx, seqid, s, e, strand, kind, what, before,
                   after, note, sync, message)

    gene = _gene_of(unit)
    if unit.startswith(ser.REVIEW):
        if b is None:
            return [row("", ("", 0, 0, "."), MANAGER, "Manager's word taken back")]
        info = ser.review_parse(b)
        state = (info.get("state") or "?").capitalize()
        return [row("", ("", 0, 0, "."), MANAGER, f"{state} by manager",
                    "", f"{state} by {info.get('by') or '?'}", info.get("note", ""))]
    if unit.startswith(ser.TWO):
        text = b if b is not None else a
        place = ser.unit_place((text or "").partition("\n")[2])
        if b is None:
            return [row("", place, TWO, "Two versions settled")]
        info, _kept = ser.two_parse(b)
        return [row("", place, TWO, "Two versions kept",
                    f"{info.get('kept') or '?'}'s version (kept aside)",
                    f"{info.get('shown') or '?'}'s version (shown)",
                    f"{info['ask']} asked a manager" if info.get("ask") else "")]
    if a is not None and b is not None and ser.semantic(a) == ser.semantic(b):
        return []
    sa, sb = df.structure(a), df.structure(b)
    if (a is not None and sa is None) or (b is not None and sb is None):
        place = ser.unit_place(b or a or "")
        what = "Gene added" if a is None else "Gene removed" if b is None else \
            "Feature lines changed"
        return [row("", place, GENE, what, "" if a is None else _feature_sum(a),
                    "" if b is None else _feature_sum(b))]
    out: list[Row] = []
    if sa is None and sb is not None:
        out.append(row("", _place(sb.root), GENE, "Gene added", "",
                       f"{len(sb.transcripts)} transcript(s)"))
        for tid, lines in sb.transcripts.items():
            out.append(row(tid, _place(lines[0]), TRANSCRIPT, "Transcript added", "",
                           _tx_sum(lines)))
        return out
    if sb is None and sa is not None:
        out.append(row("", _place(sa.root), GENE, "Gene removed",
                       f"{len(sa.transcripts)} transcript(s)", ""))
        for tid, lines in sa.transcripts.items():
            out.append(row(tid, _place(lines[0]), TRANSCRIPT, "Transcript removed",
                           _tx_sum(lines), ""))
        return out
    assert sa is not None and sb is not None
    out += _feature_rows("", sa.root, sb.root, _place(sb.root), row)
    for tid in sorted(set(sa.transcripts) - set(sb.transcripts), key=_natural):
        lines = sa.transcripts[tid]
        out.append(row(tid, _place(lines[0]), TRANSCRIPT, "Transcript removed",
                       _tx_sum(lines), ""))
    for tid in sorted(set(sb.transcripts) - set(sa.transcripts), key=_natural):
        lines = sb.transcripts[tid]
        out.append(row(tid, _place(lines[0]), TRANSCRIPT, "Transcript added", "",
                       _tx_sum(lines)))
    for tid in sorted(set(sa.transcripts) & set(sb.transcripts), key=_natural):
        la, lb = sa.transcripts[tid], sb.transcripts[tid]
        place = _place(lb[0])
        out += _feature_rows(tid, la[0], lb[0], place, row)
        out += _exon_rows(tid, la, lb, place, row)
        ca, cb = _parts(la, "CDS"), _parts(lb, "CDS")
        if ca != cb:
            span = _cover(ca + cb)
            out.append(row(tid, (place[0], span[0], span[1], place[3]), CDS,
                           "CDS added" if not ca else "CDS removed" if not cb else
                           "CDS changed", _cds_sum(ca, la[0].strand),
                           _cds_sum(cb, lb[0].strand)))
        for kind in sorted({f.type for f in la[1:] + lb[1:]} - {"exon", "CDS"}):
            pa, pb = _parts(la, kind), _parts(lb, kind)
            if pa != pb:
                span = _cover(pa + pb)
                out.append(row(tid, (place[0], span[0], span[1], place[3]), PART,
                               f"{kind} changed", _spans(pa) or "(none)",
                               _spans(pb) or "(none)"))
    if not out:
        out.append(row("", _place(sb.root), GENE, "Feature lines changed"))
    return out


def _feature_rows(tid: str, a: ser.Feature, b: ser.Feature, place, row) -> list[Row]:
    out = []
    if a.type != b.type:
        out.append(row(tid, place, ATTR, "Feature type", a.type, b.type))
    if a.strand != b.strand:
        out.append(row(tid, place, STRAND, "Strand", a.strand, b.strand))
    aa = {k: unquote(v) for k, v in a.attrs if k not in ser.STAMP_ATTRS}
    bb = {k: unquote(v) for k, v in b.attrs if k not in ser.STAMP_ATTRS}
    keys = [k for k in sorted(set(aa) | set(bb)) if k not in ("ID", "Parent")
            and aa.get(k) != bb.get(k)]
    status = "status" in keys
    if status:
        extra = [f"{k.replace('_', ' ')}: {bb[k]}" for k in _WITH_STATUS
                 if k in bb and bb.get(k) != aa.get(k)]
        gone = [f"{k.replace('_', ' ')} cleared" for k in _WITH_STATUS
                if k in aa and k not in bb]
        out.append(row(tid, place, STATUS, "Status", aa.get("status", "(none)"),
                       bb.get("status", "(none)"), "; ".join(extra + gone)))
    for k in keys:
        if k == "status" or (status and k in _WITH_STATUS):
            continue
        if k in _WITH_STATUS:
            out.append(row(tid, place, STATUS, k.replace("_", " ").capitalize(),
                           aa.get(k, "(none)"), bb.get(k, "(none)")))
        elif k in _NOTE_KEYS:
            out.append(row(tid, place, NOTE, k, aa.get(k, "(none)"),
                           bb.get(k, "(none)")))
        else:
            out.append(row(tid, place, ATTR, k, aa.get(k, "(none)"), bb.get(k, "(none)")))
    return out


def _exon_rows(tid: str, la, lb, place, row) -> list[Row]:
    """One row per exon moved, added or removed; exons numbered in the direction of
    transcription (exon 1 is the 5' one)."""
    a, b = _parts(la, "exon"), _parts(lb, "exon")
    if a == b:
        return []
    num_a = _numbers(a, la[0].strand)
    num_b = _numbers(b, lb[0].strand)
    gone = [p for p in a if p not in b]
    new = [p for p in b if p not in a]
    out = []
    seqid, strand = place[0], place[3]
    for p in list(gone):
        q = next((q for q in new if q[0] <= p[1] and p[0] <= q[1]), None)
        if q is None:
            continue
        gone.remove(p)
        new.remove(q)
        moved = []
        if p[0] != q[0]:
            moved.append(f"left edge {q[0] - p[0]:+,} bp")
        if p[1] != q[1]:
            moved.append(f"right edge {q[1] - p[1]:+,} bp")
        span = _cover([p, q])
        label = f"Exon {num_b[q]}" + (f" (was {num_a[p]})" if num_a[p] != num_b[q] else "")
        out.append(row(tid, (seqid, span[0], span[1], strand), EXON, f"{label} changed",
                       _span(p), _span(q), ", ".join(moved)))
    for p in gone:
        out.append(row(tid, (seqid, p[0], p[1], strand), EXON,
                       f"Exon {num_a[p]} removed", _span(p), ""))
    for q in new:
        out.append(row(tid, (seqid, q[0], q[1], strand), EXON,
                       f"Exon {num_b[q]} added", "", _span(q)))
    if len(a) != len(b):
        out.append(row(tid, place, EXON, "Exon count", _n(len(a), "exon"), _n(len(b), "exon")))
    return out


def _n(k: int, word: str) -> str:
    return f"{k:,} {word}{'' if k == 1 else 's'}"


def _numbers(parts: list[tuple[int, int]], strand: str) -> dict[tuple[int, int], int]:
    order = parts[::-1] if strand == "-" else parts
    return {p: i + 1 for i, p in enumerate(order)}


def _parts(lines, kind: str) -> list[tuple[int, int]]:
    return sorted((f.start, f.end) for f in lines[1:] if f.type == kind)


def _cover(parts) -> tuple[int, int]:
    return (min(p[0] for p in parts), max(p[1] for p in parts)) if parts else (0, 0)


def _place(f: ser.Feature) -> tuple[str, int, int, str]:
    return (f.seqid, f.start, f.end, f.strand)


def _span(p: tuple[int, int]) -> str:
    return f"{p[0]:,}-{p[1]:,}"


def _spans(parts) -> str:
    return ", ".join(_span(p) for p in parts)


def _tx_sum(lines) -> str:
    exons = _parts(lines, "exon")
    cds = _parts(lines, "CDS")
    head = lines[0]
    out = f"{len(exons)} exon{'s' if len(exons) != 1 else ''}, {_span((head.start, head.end))}"
    if cds:
        out += f", CDS {_cds_sum(cds, head.strand)}"
    st = unquote(head.attr("status"))
    if st:
        out += f", {st}"
    return out


def _cds_sum(cds, strand: str) -> str:
    if not cds:
        return "(none)"
    length = sum(e - s + 1 for s, e in cds)
    return f"{_span(_cover(cds))} ({len(cds)} part{'s' if len(cds) != 1 else ''}, " \
           f"{length:,} bp, {length // 3:,} aa)"


def _feature_sum(text: str) -> str:
    fs = ser.features(text)
    return f"{len(fs)} feature line{'s' if len(fs) != 1 else ''}"


def _natural(s: str):
    return [int(p) if p.isdigit() else p.lower() for p in re.split(r"(\d+)", s or "")]


def _place_key(p) -> tuple:
    return (_natural(p[0]), p[1], p[2])


def _time_key(r: Row) -> tuple:
    return (r.time, r.commit == NOT_SAVED)


# ----------------------------------------------------------------------- files

COLUMNS = ("Chromosome", "Start", "End", "Strand", "Gene", "Transcript", "When", "Who",
           "Kind", "Change", "Before", "After", "Note", "Save point", "Sync")


def row_cells(r: Row) -> list[str]:
    return [r.seqid, str(r.start or ""), str(r.end or ""), r.strand, r.gene, r.transcript,
            r.time.replace("T", " ")[:19], r.who, r.kind, r.what, r.before, r.after,
            r.note, r.commit[:8] if r.commit != NOT_SAVED else NOT_SAVED,
            "yes" if r.sync else ""]


def to_tsv(rep: Report, order: str = "position") -> str:
    """Tab-separated, one row per change; ``order`` "position" or "transcript"."""
    if order == "transcript":
        rows = [r for _g, txs in rep.by_transcript() for _t, rs in txs for r in rs]
    else:
        rows = rep.by_position()

    def clean(x: str) -> str:
        return str(x).replace("\t", " ").replace("\n", " ")

    out = ["\t".join(COLUMNS)]
    out += ["\t".join(clean(c) for c in row_cells(r)) for r in rows]
    return "\n".join(out) + "\n"


def model_of(text: str | None) -> list[dict]:
    """A gene's transcripts for drawing: [{id, strand, start, end, exons, cds, status}]
    (1-based, inclusive)."""
    st = df.structure(text)
    if st is None:
        return []
    out = []
    for tid, lines in st.transcripts.items():
        head = lines[0]
        exons = _parts(lines, "exon") or [(head.start, head.end)]
        out.append({"id": tid, "strand": head.strand, "start": head.start,
                    "end": head.end, "exons": exons, "cds": _parts(lines, "CDS"),
                    "status": unquote(head.attr("status"))})
    out.sort(key=lambda m: (m["start"], _natural(m["id"])))
    return out


def svg_compare(before: str | None, after: str | None, width: int = 760,
                labels: tuple[str, str] = ("Before", "After")) -> str:
    """Before and after of one gene as an SVG: each transcript twice (before grey,
    after in colour), changed bases marked (gained: teal band, lost: red hatch)."""
    ma, mb = model_of(before), model_of(after)
    rows = _pair_rows(ma, mb)
    allp = [p for m in ma + mb for p in m["exons"]]
    if not allp:
        return ""
    lo, hi = min(p[0] for p in allp), max(p[1] for p in allp)
    pad = max(1, (hi - lo) // 40)
    lo, hi = lo - pad, hi + pad
    left, right = 150, 12
    w = width - left - right

    def x(pos: float) -> float:
        return left + (pos - lo) / max(1, hi - lo) * w

    row_h, gap = 16, 10
    h = 26 + len(rows) * (2 * row_h + gap) + 8
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{h}" '
           f'viewBox="0 0 {width} {h}" font-family="sans-serif" font-size="11">',
           '<defs><pattern id="lost" width="5" height="5" patternUnits="userSpaceOnUse" '
           'patternTransform="rotate(45)"><rect width="2" height="5" fill="#d7191c"/>'
           '</pattern></defs>']
    # axis
    for t in _ticks(lo, hi, 6):
        out.append(f'<line x1="{x(t):.1f}" y1="14" x2="{x(t):.1f}" y2="{h - 6}" '
                   'stroke="#999" stroke-opacity="0.25"/>')
        out.append(f'<text x="{x(t):.1f}" y="11" text-anchor="middle" fill="#777">'
                   f'{t:,}</text>')
    y = 26
    for tid, a, b in rows:
        for k, (m, lab) in enumerate(((a, labels[0]), (b, labels[1]))):
            yy = y + k * row_h
            name = html.escape(f"{tid} · {lab}")
            out.append(f'<text x="4" y="{yy + 11}" fill="{"#888" if k == 0 else "#222"}">'
                       f'{name}</text>')
            if m is None:
                out.append(f'<text x="{left}" y="{yy + 11}" fill="#999" font-style="italic">'
                           f'{"not there" if k == 0 else "removed"}</text>')
                continue
            col = "#9aa0a6" if k == 0 else ("#d9a21b" if m["strand"] != "-" else "#3f7fbf")
            ex = m["exons"]
            mid = yy + row_h / 2
            out.append(f'<line x1="{x(ex[0][0]):.1f}" y1="{mid}" x2="{x(ex[-1][1]):.1f}" '
                       f'y2="{mid}" stroke="{col}" stroke-width="1"/>')
            for s, e in ex:
                out.append(f'<rect x="{x(s - 0.5):.1f}" y="{yy + 4}" '
                           f'width="{max(1.0, x(e + 0.5) - x(s - 0.5)):.1f}" height="{row_h - 8}" '
                           f'fill="{col}"/>')
            for s, e in _clip(m["cds"], ex):
                out.append(f'<rect x="{x(s - 0.5):.1f}" y="{yy + 1}" '
                           f'width="{max(1.0, x(e + 0.5) - x(s - 0.5)):.1f}" height="{row_h - 2}" '
                           f'fill="{col}"/>')
        # what changed, on the after row
        ea = a["exons"] if a else []
        eb = b["exons"] if b else []
        for s, e in _minus(eb, ea):
            out.append(f'<rect x="{x(s - 0.5):.1f}" y="{y + row_h + row_h - 3}" '
                       f'width="{max(2.0, x(e + 0.5) - x(s - 0.5)):.1f}" height="3" '
                       'fill="#00a6a6"/>')
        for s, e in _minus(ea, eb):
            out.append(f'<rect x="{x(s - 0.5):.1f}" y="{y + 1}" '
                       f'width="{max(2.0, x(e + 0.5) - x(s - 0.5)):.1f}" height="{row_h - 2}" '
                       'fill="url(#lost)" stroke="#d7191c" stroke-width="0.8"/>')
        y += 2 * row_h + gap
    out.append("</svg>")
    return "".join(out)


def _pair_rows(ma: list[dict], mb: list[dict]) -> list[tuple[str, dict | None, dict | None]]:
    a = {m["id"]: m for m in ma}
    b = {m["id"]: m for m in mb}
    ids = list(dict.fromkeys([m["id"] for m in mb] + [m["id"] for m in ma]))
    ids.sort(key=lambda t: ((b.get(t) or a.get(t))["start"], _natural(t)))
    return [(t, a.get(t), b.get(t)) for t in ids]


def _clip(cds, exons):
    """CDS parts inside exons (a CDS is drawn thick only where an exon is)."""
    out = []
    for s, e in cds:
        for es, ee in exons:
            lo, hi = max(s, es), min(e, ee)
            if lo <= hi:
                out.append((lo, hi))
    return out or list(cds)


def _minus(a, b) -> list[tuple[int, int]]:
    """Bases in intervals ``a`` not in ``b`` (1-based, inclusive), as intervals."""
    out = []
    for s, e in a:
        cur = [(s, e)]
        for bs, be in b:
            nxt = []
            for cs, ce in cur:
                if be < cs or bs > ce:
                    nxt.append((cs, ce))
                    continue
                if cs < bs:
                    nxt.append((cs, bs - 1))
                if be < ce:
                    nxt.append((be + 1, ce))
            cur = nxt
        out += cur
    return out


def changed_bases(a: list[dict] | None, b: list[dict] | None) -> tuple[list, list]:
    """(gained, lost) exon bases of one transcript from model ``a`` to ``b``."""
    ea = a["exons"] if a else []
    eb = b["exons"] if b else []
    return _minus(eb, ea), _minus(ea, eb)


def _ticks(lo: int, hi: int, n: int) -> list[int]:
    span = max(1, hi - lo)
    raw = span / max(1, n)
    mag = 10 ** max(0, len(str(int(raw))) - 1)
    step = next(m * mag for m in (1, 2, 5, 10) if m * mag >= raw)
    first = (lo // step + 1) * step
    return list(range(int(first), int(hi), int(step)))


def to_html(rep: Report, title: str = "Curation report", max_pictures: int = 500) -> str:
    """One page: the summary, then each changed gene (genome order) with its before /
    after picture (as the team started vs now) and the table of its changes, by
    transcript; then the full table by position."""
    s = rep.summary()
    esc = html.escape
    kinds = ", ".join(f"{k} {n:,}" for k, n in sorted(s["kinds"].items(),
                                                      key=lambda kv: -kv[1]))
    parts = [
        "<!doctype html><html><head><meta charset='utf-8'>",
        f"<title>{esc(title)}</title>",
        "<style>body{font:13px -apple-system,Helvetica,Arial,sans-serif;margin:24px;"
        "color:#222}h1{font-size:20px}h2{font-size:15px;margin:28px 0 4px}"
        "table{border-collapse:collapse;width:100%;margin:6px 0 10px}"
        "th,td{text-align:left;padding:3px 6px;border-bottom:1px solid #e4e4e4;"
        "vertical-align:top}th{background:#f4f4f4;font-weight:600}"
        ".muted{color:#777}.tx{font-weight:600;background:#fafafa}"
        ".legend span{display:inline-block;margin-right:16px}"
        "@media (prefers-color-scheme: dark){body{background:#1e1e1e;color:#ddd}"
        "th{background:#2a2a2a}.tx{background:#262626}td,th{border-color:#333}}"
        "</style></head><body>",
        f"<h1>{esc(title)}</h1>",
        f"<p class='muted'>Branch {esc(rep.branch)} · from {esc(_day(rep.first))} to "
        f"{esc(_day(rep.last))} · {s['rows']:,} changes to {s['transcripts']:,} "
        f"transcripts in {s['genes']:,} genes · {s['save_points']:,} save points · "
        f"by {esc(', '.join(s['people']) or '-')}</p>",
        f"<p class='muted'>{esc(kinds)}</p>",
        "<p class='legend muted'><span>Grey: as the team started</span>"
        "<span>Colour: now</span><span style='color:#00a6a6'>Teal line: exon bases "
        "added</span><span style='color:#d7191c'>Red hatch: exon bases removed</span>"
        "</p>"]
    head = ("<tr><th>When</th><th>Who</th><th>Where</th><th>Change</th><th>Before</th>"
            "<th>After</th><th>Note</th></tr>")
    for i, (g, txs) in enumerate(rep.by_transcript()):
        seqid, st, en, strand = rep.place_of(g)
        parts.append(f"<h2>{esc(g)} <span class='muted'>{esc(seqid)}:{st:,}-{en:,} "
                     f"({esc(strand)})</span></h2>")
        trail = rep.genes.get(g)
        if trail is not None and i < max_pictures:
            parts.append(svg_compare(trail.start, trail.now,
                                     labels=("start", "now")))
        parts.append("<table>" + head)
        for t, rows in txs:
            parts.append(f"<tr class='tx'><td colspan='7'>{esc(t or 'Gene ' + g)}</td></tr>")
            for r in rows:
                parts.append("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in (
                    _day(r.time, True), r.who, r.where, r.what, r.before, r.after,
                    r.note + (" (merged at Sync)" if r.sync else ""))) + "</tr>")
        parts.append("</table>")
    parts.append("<h2>All changes by position</h2><table><tr>"
                 + "".join(f"<th>{esc(c)}</th>" for c in COLUMNS) + "</tr>")
    for r in rep.by_position():
        parts.append("<tr>" + "".join(f"<td>{esc(c)}</td>" for c in row_cells(r)) + "</tr>")
    parts.append("</table></body></html>")
    return "\n".join(parts)


def _day(iso: str, time: bool = False) -> str:
    try:
        when = _dt.datetime.fromisoformat(str(iso).replace("Z", "+00:00"))
    except (TypeError, ValueError):
        return str(iso or "")
    if when.tzinfo is not None:
        when = when.astimezone()
    return when.strftime("%d %b %Y %H:%M" if time else "%d %b %Y")
