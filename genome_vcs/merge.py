"""The semantic three-way merge of annotation states.

Each unit (gene) is merged against the version both sides started from (the base):

* changed on one side only (edited, added or deleted): that side;
* changed the same way on both sides (stamps aside): that version;
* changed differently on both sides: merged transcript by transcript when the two
  sides touched different transcripts (and not the gene's own fields the same way):
  the gene's span is then recomputed from its transcripts;
* otherwise a conflict, for the curators to settle.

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


def _key_tx(lines: list[ser.Feature]) -> str:
    return "\n".join(sorted(f.without_stamps().line() for f in lines))


def merge_transcripts(base: str, ours: str, theirs: str) -> str | None:
    """A gene both sides changed, merged transcript by transcript; None when the two
    sides changed the same part differently."""
    sb, so, st = df.structure(base), df.structure(ours), df.structure(theirs)
    if sb is None or so is None or st is None or not (sb.root.id == so.root.id == st.root.id):
        return None
    side = _pick(_key_root(sb.root), _key_root(so.root), _key_root(st.root))
    if side is None:
        return None
    root = so.root if side == "ours" else st.root
    tx: dict[str, list[ser.Feature]] = {}
    for tid in list(so.transcripts) + [k for k in st.transcripts if k not in so.transcripts] \
            + [k for k in sb.transcripts if k not in so.transcripts and k not in st.transcripts]:
        b, o, t = (s.transcripts.get(tid) for s in (sb, so, st))
        got = _pick(*(None if x is None else _key_tx(x) for x in (b, o, t)))
        if got is None:
            return None
        lines = o if got == "ours" else t
        if lines is not None:
            tx[tid] = lines
    root = ser.Feature(**{**root.__dict__, "attrs": list(root.attrs)})
    if tx:
        root.start = min(f.start for v in tx.values() for f in v)
        root.end = max(f.end for v in tx.values() for f in v)
    # the latest stamp of the two
    newest = max((so.root, st.root), key=lambda f: f.attr("last_edited"))
    root.attrs = [(k, v) for k, v in root.attrs if k not in ser.STAMP_ATTRS] + \
                 [(k, v) for k, v in newest.attrs if k in ser.STAMP_ATTRS]
    out = [root.line()]
    for _tid, lines in sorted(tx.items(), key=lambda kv: (kv[1][0].start, kv[0])):
        out.append(lines[0].line())
        out += [f.line() for f in sorted(lines[1:], key=lambda f: (f.start, f.type))]
    return "\n".join(out) + "\n"


def merge_states(base: dict[str, str], ours: dict[str, str], theirs: dict[str, str],
                 load) -> StateMerge:
    """Merge states of unit -> blob hash; ``load(hash)`` gives a unit's text."""
    merged = dict(ours)
    result = StateMerge(merged, [])
    touched: list[str] = []
    for key in sorted(set(base) | set(ours) | set(theirs)):
        b, o, t = base.get(key), ours.get(key), theirs.get(key)
        side = _pick(b, o, t)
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
                    result.auto[key] = "merged transcript by transcript"
                    touched.append(key)
                    continue
            if side is None:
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
    result.warnings = _warnings(base, ours, theirs, merged, touched, load)
    return result


def _warnings(base, ours, theirs, merged, touched, load) -> list[str]:
    out = []
    new_o = [k for k in ours if k not in base and k not in theirs]
    new_t = [k for k in theirs if k not in base and k not in ours]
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
        if not h:
            continue
        text = load(h) if h in (ours.get(key), theirs.get(key)) else None
        for f in ser.features(text or ""):
            if f.id and seen.setdefault(f.id, key) != key:
                out.append(f"ID {f.id} is used in {seen[f.id]} and in {key}.")
    return out
