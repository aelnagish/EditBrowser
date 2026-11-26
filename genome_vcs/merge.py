"""The semantic three-way merge of annotation states.

Each unit (gene) is merged against the version both sides started from (the base):

* changed on one side only (edited, added or deleted): that side;
* changed the same way on both sides (stamps aside): that version;
* changed differently on both sides: merged piece by piece. The gene's own fields
  (name, notes, type, strand), each transcript, and inside a transcript its fields
  (name, status, …), each exon edge and each CDS edge are separate pieces; a piece
  only one side changed is taken from that side. The result must still be a sound
  gene (parts in order, not overlapping, the CDS inside exons, one strand), and the
  spans are recomputed;
* the same model on both sides, only the transcript ends moved a little (``tolerance``
  bp: every intron and the CDS the same; UTR ends are rarely known to the base): no
  conflict, the version curated first stays (so its curator keeps the credit);
* otherwise a conflict. With ``prefer`` (the team's Sync) nothing stops: one version
  is shown for now and the other is kept beside it (a ``#two/<gene>`` unit) until the
  two curators settle it. Without it the conflict is returned for the caller.

It also warns about what a gene-by-gene merge cannot see: new genes from both sides
overlapping on the same strand (the same gene curated twice), and feature IDs used in
two genes.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from genome_vcs import diff as df
from genome_vcs import serialization as ser


@dataclass
class StateMerge:
    merged: dict[str, str]                         # unit -> hash
    conflicts: list[tuple[str, str | None, str | None, str | None]]   # unit, base, ours, theirs
    auto: dict[str, str] = field(default_factory=dict)   # unit -> how it was merged
    new_blobs: dict[str, str] = field(default_factory=dict)   # hash -> text made here
    warnings: list[str] = field(default_factory=list)
    two: list[str] = field(default_factory=list)   # units now kept in two versions
    near: list[str] = field(default_factory=list)  # same model, ends apart: one kept


def _pick(b, o, t):
    if o == t:
        return "ours"
    if b == o:
        return "theirs"
    if b == t:
        return "ours"
    return None


def _key_root(f: ser.Feature) -> str:
    g = f.without_stamps()
    g.start = g.end = 0                   # the span follows the transcripts
    return g.line()


def _key_tx(lines: list[ser.Feature | None]) -> str:
    return "\n".join(sorted(f.without_stamps().line() for f in lines if f is not None))


_MISSING = object()


def _merge_feature(b: ser.Feature, o: ser.Feature, t: ser.Feature) -> ser.Feature | None:
    """One feature line both sides changed, field by field (each attribute, the type,
    the strand, each end): None when the same field was changed differently."""
    out = ser.Feature(**{**o.__dict__, "attrs": []})
    for name in ("seqid", "source", "type", "start", "end", "score", "strand", "phase"):
        side = _pick(getattr(b, name), getattr(o, name), getattr(t, name))
        if side is None:
            return None
        setattr(out, name, getattr(o if side == "ours" else t, name))
    ab, ao, at = (dict(f.attrs) for f in (b, o, t))
    newest = max((o, t), key=lambda f: f.attr("last_edited"))
    for key in list(ao) + [k for k in at if k not in ao]:
        if key in ser.STAMP_ATTRS:
            continue
        vb, vo, vt = (a.get(key, _MISSING) for a in (ab, ao, at))
        side = _pick(vb, vo, vt)
        if side is None:
            return None
        value = vo if side == "ours" else vt
        if value is not _MISSING:
            out.attrs.append((key, value))
    out.attrs += [(k, v) for k, v in newest.attrs if k in ser.STAMP_ATTRS]
    return out


def _merge_transcript(b: list[ser.Feature], o: list[ser.Feature],
                      t: list[ser.Feature]) -> list[ser.Feature] | None:
    """A transcript both sides changed: its own line field by field, then its parts by
    kind (exons, CDS, …). A kind only one side changed is that side's; changed on both
    sides it is merged edge by edge when the number of parts is unchanged. None when
    the same piece was changed differently or the result is not a sound transcript."""
    head = _merge_feature(b[0], o[0], t[0])
    if head is None:
        return None
    parts: list[ser.Feature] = []
    kinds = []
    for f in o[1:] + t[1:] + b[1:]:
        if f.type not in kinds:
            kinds.append(f.type)
    for kind in kinds:
        lb, lo, lt = (sorted((f for f in x[1:] if f.type == kind), key=lambda f: f.start)
                      for x in (b, o, t))
        side = _pick(*(_key_tx([None] + x) for x in (lb, lo, lt)))
        if side is not None:
            got = lo if side == "ours" else lt
        elif len(lb) == len(lo) == len(lt):
            got = [_merge_feature(*three) for three in zip(lb, lo, lt)]
            if any(f is None for f in got):
                return None
        else:
            return None
        parts += got
    # a sound transcript: one strand, parts of a kind in order, the CDS inside exons
    exons = sorted((f.start, f.end) for f in parts if f.type == "exon")
    for kind in kinds:
        last = 0
        for f in sorted((f for f in parts if f.type == kind), key=lambda f: f.start):
            if f.start > f.end or f.start <= last or f.strand != head.strand:
                return None
            last = f.end
            if kind == "CDS" and exons and not any(a <= f.start and f.end <= z
                                                    for a, z in exons):
                return None
    if parts:
        spans = exons or [(f.start, f.end) for f in parts]
        head.start = min(a for a, _z in spans)
        head.end = max(z for _a, z in spans)
    return [head] + parts


def merge_transcripts(base: str, ours: str, theirs: str) -> str | None:
    """A gene both sides changed, merged piece by piece; None when the two sides
    changed the same piece differently."""
    sb, so, st = df.structure(base), df.structure(ours), df.structure(theirs)
    if sb is None or so is None or st is None or not (sb.root.id == so.root.id == st.root.id):
        return None
    root = _merge_feature(sb.root, so.root, st.root)
    if root is None:
        # the gene's span follows its transcripts: not a piece of its own
        flat = [ser.Feature(**{**f.__dict__, "start": 0, "end": 0})
                for f in (sb.root, so.root, st.root)]
        root = _merge_feature(*flat)
        if root is None:
            return None
        root.start, root.end = so.root.start, so.root.end
    tx: dict[str, list[ser.Feature]] = {}
    for tid in list(so.transcripts) + [k for k in st.transcripts if k not in so.transcripts] \
            + [k for k in sb.transcripts if k not in so.transcripts and k not in st.transcripts]:
        b, o, t = (s.transcripts.get(tid) for s in (sb, so, st))
        got = _pick(*(None if x is None else _key_tx(x) for x in (b, o, t)))
        if got is None:
            if b is None or o is None or t is None:
                return None
            lines = _merge_transcript(b, o, t)
            if lines is None:
                return None
        else:
            lines = o if got == "ours" else t
        if lines is not None:
            if lines[0].strand != root.strand:
                return None
            tx[tid] = lines
    if tx:
        root.start = min(f.start for v in tx.values() for f in v)
        root.end = max(f.end for v in tx.values() for f in v)
    out = [root.line()]
    for _tid, lines in sorted(tx.items(), key=lambda kv: (kv[1][0].start, kv[0])):
        out.append(lines[0].line())
        out += [f.line() for f in sorted(lines[1:], key=lambda f: (f.start, f.type))]
    return "\n".join(out) + "\n"


# ---- a Sync conflict shown as two transcripts (qian 2026-11-26) ---------------------

CONFLICT_ATTR = "sync_conflict"      # on a transcript of a Sync conflict: whose version


def _tag(f: ser.Feature, who: str) -> ser.Feature:
    from urllib.parse import quote

    attrs = [(k, v) for k, v in f.attrs if k != CONFLICT_ATTR]
    return ser.Feature(**{**f.__dict__, "attrs": attrs + [(CONFLICT_ATTR,
                                                           quote(who, safe=""))]})


def conflict_name(f: ser.Feature) -> str:
    """Whose version a transcript line is in a Sync conflict ("" when it is not)."""
    from urllib.parse import unquote

    return unquote(f.attr(CONFLICT_ATTR))


def _write(root: ser.Feature, tx: dict[str, list[ser.Feature]]) -> str:
    if tx:
        root.start = min(f.start for v in tx.values() for f in v)
        root.end = max(f.end for v in tx.values() for f in v)
    out = [root.line()]
    for _tid, lines in sorted(tx.items(), key=lambda kv: (kv[1][0].start, kv[0])):
        out.append(lines[0].line())
        out += [f.line() for f in sorted(lines[1:], key=lambda f: (f.start, f.type))]
    return "\n".join(out) + "\n"


def show_both(shown: str, kept: str, shown_by: str, kept_by: str) -> str | None:
    """A gene two curators changed differently, with both versions in it: each
    transcript that differs is there twice, as separate transcripts, each marked with
    its curator (``sync_conflict``); the other version's copy gets its own ID
    (``<id>.<name>``). Everyone sees both on the track; deleting one version's
    transcripts settles it. None when the two cannot be put in one gene (another
    strand or sequence, not a plain gene)."""
    import re

    sa, sk = df.structure(shown), df.structure(kept)
    if sa is None or sk is None or sa.root.id != sk.root.id or \
            sa.root.seqid != sk.root.seqid or sa.root.strand != sk.root.strand:
        return None
    differ = [tid for tid, lines in sk.transcripts.items()
              if tid not in sa.transcripts or _key_tx(lines) != _key_tx(sa.transcripts[tid])]
    only_shown = [tid for tid in sa.transcripts if tid not in sk.transcripts]
    if not differ:
        return None          # the other version only lacks transcripts: kept aside
    root = ser.Feature(**sa.root.__dict__)
    tx: dict[str, list[ser.Feature]] = {}
    for tid, lines in sa.transcripts.items():
        mark = tid in differ or tid in only_shown
        tx[tid] = [_tag(f, shown_by) if mark and i == 0 else f for i, f in enumerate(lines)]
    tag = _tag_of(kept_by)
    taken = set(sa.transcripts) | {f.id for v in sa.transcripts.values() for f in v if f.id}
    for tid in differ:
        new = f"{tid}.{tag}" if tid in taken else tid
        k = 2
        while new in taken:
            new, k = f"{tid}.{tag}{k}", k + 1
        taken.add(new)
        lines = []
        for i, f in enumerate(sk.transcripts[tid]):
            g = ser.Feature(**f.__dict__)
            g.attrs = list(f.attrs)
            if i == 0:
                g.attrs = [("ID", new) if a == "ID" else (a, v) for a, v in g.attrs]
                g = _tag(g, kept_by)
            else:
                g.attrs = [(a, new if a == "Parent" else v) for a, v in g.attrs]
                if g.id:
                    cid = f"{g.id}.{tag}"
                    while cid in taken:
                        cid += "_"
                    taken.add(cid)
                    g.attrs = [(a, cid if a == "ID" else v) for a, v in g.attrs]
            lines.append(g)
        tx[new] = lines
    return _write(root, tx)


def _tag_of(name: str) -> str:
    import re

    return re.sub(r"[^A-Za-z0-9_]+", "_", name).strip("_") or "other"


def conflict_names(text: str | None) -> set[str]:
    """The curators whose transcripts a gene still shows as a Sync conflict."""
    return {conflict_name(f) for f in ser.features(text or "") if conflict_name(f)}


def keep_one(text: str, who: str) -> str:
    """A gene shown as two versions, with only ``who``'s transcripts (and those not
    in the conflict) left, unmarked; a copy's ID goes back to the original one when
    that is free."""
    s = df.structure(text)
    if s is None:
        return text
    tx: dict[str, list[ser.Feature]] = {}
    copies = set()
    for tid, lines in s.transcripts.items():
        name = conflict_name(lines[0])
        if name and name != who:
            continue
        if name and "." + _tag_of(who) in tid:
            copies.add(tid)
        tx[tid] = [ser.Feature(**{**f.__dict__, "attrs": [(k, v) for k, v in f.attrs
                                                           if k != CONFLICT_ATTR]})
                   for f in lines]
    return _write(ser.Feature(**s.root.__dict__), _unmark_ids(tx, copies))


def _unmark_ids(tx: dict[str, list[ser.Feature]], copies: set[str]) -> dict[str, list[ser.Feature]]:
    """A kept copy (``<id>.<name>``) gets its original ID back when that is free."""
    out: dict[str, list[ser.Feature]] = {}
    for tid, lines in tx.items():
        base = tid.rsplit(".", 1)[0] if tid in copies else ""
        if base and base not in tx and base not in out and not any(
                f.id == base for v in tx.values() for f in v):
            suffix = tid[len(base):]
            fixed = []
            for i, f in enumerate(lines):
                attrs = []
                for k, v in f.attrs:
                    if i == 0 and k == "ID":
                        v = base
                    elif k == "Parent" and v == tid:
                        v = base
                    elif i and k == "ID" and v.endswith(suffix):
                        v = v[:-len(suffix)]
                    attrs.append((k, v))
                fixed.append(ser.Feature(**{**f.__dict__, "attrs": attrs}))
            out[base] = fixed
        else:
            out[tid] = lines
    return out


def settled_text(text: str | None) -> str | None:
    """A gene shown as two versions once one version's transcripts were deleted (by
    anyone; qian 2026-11-26): unmarked, so the conflict is over. None while both are
    still there (or it never was one)."""
    names = conflict_names(text)
    if len(names) != 1:
        return None
    return keep_one(text, next(iter(names)))


# ---- the same model, the ends a little apart ---------------------------------------

UTR_TOLERANCE = 30          # bp the 5' / 3' end of a transcript may differ (team default)
_TAG_ATTRS = ("curation_status", "approved_by", "approved_at", "edited_by", "Note")


def _exons(lines: list[ser.Feature]) -> list[tuple[int, int]]:
    """A transcript's exons (1-based, closed); from its CDS and UTRs when it has no exon
    lines."""
    ex = sorted((f.start, f.end) for f in lines[1:] if f.type == "exon")
    if ex:
        return ex
    parts = sorted((f.start, f.end) for f in lines[1:]
                   if f.type in ("CDS", "five_prime_UTR", "three_prime_UTR", "UTR"))
    out: list[list[int]] = []
    for a, z in parts:
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], z)
        else:
            out.append([a, z])
    return [(a, z) for a, z in out]


def _cds(lines: list[ser.Feature]) -> list[tuple[int, int]]:
    return sorted((f.start, f.end) for f in lines[1:] if f.type == "CDS")


def _head_key(f: ser.Feature) -> str:
    """A transcript's or gene's own line without its span, stamps or status."""
    g = ser.Feature(f.seqid, f.source, f.type, 0, 0, f.score, f.strand, f.phase,
                    [(k, v) for k, v in f.attrs
                     if k not in ser.STAMP_ATTRS and k not in _TAG_ATTRS])
    return g.line()


def ends_apart(a: list[ser.Feature], b: list[ser.Feature]) -> tuple[int, int] | None:
    """How far apart the two ends of two versions of a transcript are (bp, start and
    end), when they are the same model otherwise: one strand, every intron (so every
    splice site) the same, the same CDS. None when they are not."""
    if a[0].strand != b[0].strand or _head_key(a[0]) != _head_key(b[0]):
        return None
    ea, eb = _exons(a), _exons(b)
    if not ea or len(ea) != len(eb):
        return None
    for i in range(len(ea) - 1):
        if ea[i][1] != eb[i][1] or ea[i + 1][0] != eb[i + 1][0]:
            return None
    if _cds(a) != _cds(b):
        return None
    return abs(ea[0][0] - eb[0][0]), abs(ea[-1][1] - eb[-1][1])


def near_same(ours: str | None, theirs: str | None, tolerance: int) -> tuple[int, int] | None:
    """Two versions of a gene that are the same model but for transcript ends at most
    ``tolerance`` bp apart: the largest (start, end) distance; None otherwise. Their
    transcripts pair up by ID, else by their intron chains."""
    if tolerance <= 0 or ours is None or theirs is None:
        return None
    so, st = df.structure(ours), df.structure(theirs)
    if so is None or st is None or so.root.id != st.root.id:
        return None
    if _head_key(so.root) != _head_key(st.root) or len(so.transcripts) != len(st.transcripts):
        return None
    left = dict(st.transcripts)
    worst = (0, 0)
    for tid, lines in so.transcripts.items():
        other = left.pop(tid, None)
        if other is None:
            other = next((v for k, v in left.items() if ends_apart(lines, v) is not None
                          and max(ends_apart(lines, v)) <= tolerance), None)
            if other is None:
                return None
            left = {k: v for k, v in left.items() if v is not other}
        got = ends_apart(lines, other)
        if got is None or max(got) > tolerance:
            return None
        worst = (max(worst[0], got[0]), max(worst[1], got[1]))
    return worst


def first_made(ours: str, theirs: str) -> str:
    """"ours" or "theirs": the version curated first (the earlier stamp on its gene
    or transcripts), the same answer on every computer."""
    def when(text: str):
        stamps = [f.attr("last_edited") for f in ser.features(text) if f.attr("last_edited")]
        return (min(stamps) if stamps else "~", ser.digest(text))
    return "ours" if when(ours) <= when(theirs) else "theirs"


def default_prefer(owner=None):
    """Which of two versions of a gene is shown until its curators settle it: the one
    by the curator who holds the gene's block (``owner(unit) -> name``), else the one
    that still has the gene, else the later one. The same answer on every computer."""
    def prefer(unit: str, ours: str | None, theirs: str | None) -> str:
        if ours is None or theirs is None:
            return "theirs" if ours is None else "ours"
        if owner is not None:
            name = owner(unit)
            mine, other = ser.author_of(ours) == name, ser.author_of(theirs) == name
            if name and mine != other:
                return "ours" if mine else "theirs"

        def rank(text):
            top = next((f for f in ser.features(text) if not f.parents), None)
            return (top.attr("last_edited") if top is not None else "", ser.digest(text))
        return "ours" if rank(ours) >= rank(theirs) else "theirs"
    return prefer


def merge_states(base: dict[str, str], ours: dict[str, str], theirs: dict[str, str],
                 load, prefer=None, names: tuple[str, str] = ("", ""),
                 tolerance: int = 0) -> StateMerge:
    """Merge states of unit -> blob hash; ``load(hash)`` gives a unit's text.

    ``prefer(unit, ours_text, theirs_text) -> "ours" | "theirs"``: with it a gene both
    sides changed differently is no conflict: that version is shown and the other is
    kept under ``#two/<unit>`` (``names``: who to name for a version with no curator
    stamp, ours and theirs).

    ``tolerance`` (bp, 0: off): a gene both sides curated to the same model, with the
    transcript ends at most this far apart, is no conflict: the version made first
    stays (``auto`` says how far apart the ends were)."""
    merged = dict(ours)
    result = StateMerge(merged, [])
    touched: list[str] = []
    twos: dict[str, str] = {}
    for key in sorted(set(base) | set(ours) | set(theirs)):
        b, o, t = base.get(key), ours.get(key), theirs.get(key)
        side = _pick(b, o, t)
        if side is None and key.startswith(ser.TWO):
            # the kept version itself differs: settled (gone) wins, else one of them,
            # the same one on every computer
            side = "ours" if (o is None or (t is not None and o > t)) else "theirs"
        elif side is None and key.startswith(ser.REVIEW):
            # two managers' words on a gene: the later one stands
            if o is None or t is None:
                side = "theirs" if o is None else "ours"
            else:
                when = [(ser.review_parse(load(h)).get("at", ""), h) for h in (o, t)]
                side = "ours" if when[0] >= when[1] else "theirs"
        if side is None:
            texts = [load(h) if h else None for h in (b, o, t)]
            sem = [ser.semantic(x) for x in texts]
            side = _pick(*sem)
            if side is None and all(texts):
                text = merge_transcripts(*texts)
                if text is not None:
                    h = ser.digest(text)
                    result.new_blobs[h] = text
                    merged[key] = h
                    result.auto[key] = "merged piece by piece"
                    touched.append(key)
                    continue
            if side is None and texts[1] and texts[2] and not key.startswith("#"):
                apart = near_same(texts[1], texts[2], tolerance)
                if apart is not None:
                    side = first_made(texts[1], texts[2])
                    who = ser.author_of(texts[1 if side == "ours" else 2])
                    result.auto[key] = (f"same model, 5' end {apart[0]} bp and 3' end "
                                        f"{apart[1]} bp apart: "
                                        f"{who + chr(39) + 's' if who else 'the first'} "
                                        "version (curated first) stays")
                    result.near.append(key)
                    if side == "theirs":
                        merged[key] = t
                    touched.append(key)
                    continue
            if side is None and prefer is not None and key not in (ser.HEADER, ser.FASTA):
                side = prefer(key, texts[1], texts[2])
                shown, kept = (1, 2) if side == "ours" else (2, 1)
                who = [ser.author_of(texts[i]) or names[i - 1] or "?" for i in (shown, kept)]
                # both versions in the gene, as separate transcripts everyone sees
                # (qian 2026-11-26); a deleted gene cannot be shown: kept aside
                both = show_both(texts[shown], texts[kept], who[0], who[1]) \
                    if texts[shown] and texts[kept] and who[0] != who[1] else None
                twos[key] = ser.two_text(who[0], who[1], b, texts[kept],
                                         both="1" if both else "")
                if both is not None:
                    h = ser.digest(both)
                    result.new_blobs[h] = both
                    merged[key] = h
                    side = None
                result.two.append(key)
                touched.append(key)
                if both is not None:
                    continue
            elif side is None:
                result.conflicts.append((key, b, o, t))
                touched.append(key)
                continue
        if side == "theirs":
            if t is None:
                merged.pop(key, None)
            else:
                merged[key] = t
            result.auto[key] = "theirs"
        if o != b or t != b:
            touched.append(key)
    for key, text in twos.items():
        h = ser.digest(text)
        result.new_blobs[h] = text
        merged[ser.TWO + key] = h
    result.warnings = _warnings(base, ours, theirs, merged, touched, load)
    return result


def _warnings(base, ours, theirs, merged, touched, load) -> list[str]:
    out = []
    new_o = [k for k in ours if k not in base and k not in theirs and not k.startswith("#")]
    new_t = [k for k in theirs if k not in base and k not in ours and not k.startswith("#")]
    po = {k: ser.unit_place(load(ours[k])) for k in new_o}
    pt = {k: ser.unit_place(load(theirs[k])) for k in new_t}
    for a, (sa, a0, a1, xa) in po.items():
        for b, (sb, b0, b1, xb) in pt.items():
            if sa == sb and xa == xb and a0 <= b1 and b0 <= a1:
                out.append(f"New genes {a} (yours) and {b} (theirs) overlap at "
                           f"{sa}:{max(a0, b0):,}-{min(a1, b1):,}: the same gene twice?")
    seen: dict[str, str] = {}
    for key in touched:
        h = merged.get(key)
        if not h or key.startswith("#"):
            continue
        text = load(h) if h in (ours.get(key), theirs.get(key)) else None
        for f in ser.features(text or ""):
            if f.id and seen.setdefault(f.id, key) != key:
                out.append(f"ID {f.id} is used in {seen[f.id]} and in {key}.")
    return out
