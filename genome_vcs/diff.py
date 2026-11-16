"""Feature-level differences between two annotation states.

A state is ``{unit key: unit text}`` (or hashes and a loader). The diff says which genes
were added, removed or changed, and for a changed gene what changed in it: transcripts
added or removed, exons moved, added or removed, the CDS, the feature type, attributes.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from genome_vcs import serialization as ser


@dataclass
class Change:
    unit: str
    kind: str                       # "added", "removed", "changed"
    place: tuple[str, int, int, str]
    details: list[str] = field(default_factory=list)

    def __str__(self) -> str:
        seqid, start, end, _s = self.place
        head = f"{self.kind:8} {self.unit}  {seqid}:{start:,}-{end:,}"
        return "\n".join([head] + [f"           {d}" for d in self.details])


@dataclass
class Structure:
    """A gene as gene -> transcripts -> parts (exons, CDS, UTRs)."""
    root: ser.Feature
    transcripts: dict[str, list[ser.Feature]]    # transcript id -> [its line, its parts]


def structure(text: str | None) -> Structure | None:
    """The gene -> transcript -> part tree of a unit; None when it is not one (several
    parents, deeper levels, parts with no transcript)."""
    if text is None:
        return None
    fs = ser.features(text)
    roots = [f for f in fs if not f.parents]
    if len(roots) != 1 or not roots[0].id:
        return None
    root = roots[0]
    tx: dict[str, list[ser.Feature]] = {}
    for f in fs:
        if f is root:
            continue
        if f.parents == [root.id] and f.id:
            if f.id in tx:
                return None                 # the same transcript ID twice
            tx[f.id] = [f]
    for f in fs:
        if f is root or (f.parents == [root.id] and f.id):
            continue
        if len(f.parents) != 1 or f.parents[0] not in tx:
            return None
        tx[f.parents[0]].append(f)
    return Structure(root, tx)


def _attrs(f: ser.Feature) -> dict[str, str]:
    return {k: v for k, v in f.attrs if k not in ser.STAMP_ATTRS}


def _parts(lines: list[ser.Feature], kind: str) -> list[tuple[int, int]]:
    return sorted((f.start, f.end) for f in lines[1:] if f.type == kind)


def _span(p: tuple[int, int]) -> str:
    return f"{p[0]:,}-{p[1]:,}"


def _attr_changes(who: str, a: ser.Feature, b: ser.Feature) -> list[str]:
    out = []
    if a.type != b.type:
        out.append(f"{who}: type {a.type} -> {b.type}")
    if a.strand != b.strand:
        out.append(f"{who}: strand {a.strand} -> {b.strand}")
    aa, bb = _attrs(a), _attrs(b)
    for k in sorted(set(aa) | set(bb)):
        if k in ("ID", "Parent"):
            continue
        if aa.get(k) != bb.get(k):
            out.append(f"{who}: {k} {aa.get(k, '(none)')} -> {bb.get(k, '(none)')}")
    return out


def _exon_changes(who: str, a: list[tuple[int, int]], b: list[tuple[int, int]],
                  kind: str) -> list[str]:
    gone = [p for p in a if p not in b]
    new = [p for p in b if p not in a]
    out = []
    for p in list(gone):
        q = next((q for q in new if q[0] <= p[1] and p[0] <= q[1]), None)
        if q is not None:
            out.append(f"{who}: {kind} {_span(p)} -> {_span(q)}")
            gone.remove(p)
            new.remove(q)
    out += [f"{who}: {kind} removed {_span(p)}" for p in gone]
    out += [f"{who}: {kind} added {_span(p)}" for p in new]
    return out


def describe(a: str | None, b: str | None) -> list[str]:
    """What changed from unit text ``a`` to ``b``, in words."""
    sa, sb = structure(a), structure(b)
    if sa is None or sb is None:
        fa = {f.without_stamps().line() for f in ser.features(a or "")}
        fb = {f.without_stamps().line() for f in ser.features(b or "")}
        return [f"{len(fa - fb)} feature line(s) removed, {len(fb - fa)} added"]
    out = _attr_changes(sa.root.type, sa.root, sb.root)
    for tid in sorted(set(sa.transcripts) - set(sb.transcripts)):
        out.append(f"transcript {tid} removed")
    for tid in sorted(set(sb.transcripts) - set(sa.transcripts)):
        lines = sb.transcripts[tid]
        out.append(f"transcript {tid} added ({len(_parts(lines, 'exon'))} exons, "
                   f"{_span((lines[0].start, lines[0].end))})")
    for tid in sorted(set(sa.transcripts) & set(sb.transcripts)):
        la, lb = sa.transcripts[tid], sb.transcripts[tid]
        out += _attr_changes(tid, la[0], lb[0])
        out += _exon_changes(tid, _parts(la, "exon"), _parts(lb, "exon"), "exon")
        ca, cb = _parts(la, "CDS"), _parts(lb, "CDS")
        if ca != cb:
            if ca and cb:
                out.append(f"{tid}: CDS {_span((ca[0][0], ca[-1][1]))} -> "
                           f"{_span((cb[0][0], cb[-1][1]))}"
                           + ("" if len(ca) == len(cb) else f" ({len(ca)} -> {len(cb)} parts)"))
            else:
                out.append(f"{tid}: CDS {'removed' if ca else 'added'}")
        others = sorted({f.type for f in la[1:] + lb[1:]} - {"exon", "CDS"})
        for kind in others:
            if _parts(la, kind) != _parts(lb, kind):
                out.append(f"{tid}: {kind} changed")
    if not out and ser.semantic(a) != ser.semantic(b):
        out.append("feature lines changed")
    return out


def diff_states(a: dict[str, str], b: dict[str, str], load=None) -> list[Change]:
    """Units added, removed and changed from state ``a`` to ``b``. With ``load``, the
    states hold blob hashes and ``load(hash)`` gives the text."""
    load = load or (lambda x: x)
    out: list[Change] = []
    for key in sorted(set(a) | set(b)):
        ha, hb = a.get(key), b.get(key)
        if ha == hb:
            continue
        ta = load(ha) if ha is not None else None
        tb = load(hb) if hb is not None else None
        if key.startswith(ser.REVIEW):
            gene = key[len(ser.REVIEW):]
            if tb is None:
                what = "the manager's word was taken back"
            else:
                info = ser.review_parse(tb)
                what = f"{info.get('state', '?')} by {info.get('by') or '?'}" + \
                    (f": {info['note']}" if info.get("note") else "")
            out.append(Change(gene, "changed", ("", 0, 0, "."), [what]))
            continue
        if key.startswith(ser.TWO):
            # the second version of a gene, kept until its curators settle it
            gene = key[len(ser.TWO):]
            place = ser.unit_place((tb or ta or "").partition("\n")[2])
            if tb is None:
                what = "the two versions were settled"
            else:
                info, _kept = ser.two_parse(tb)
                what = (f"two versions: {info.get('shown') or '?'}'s is shown, "
                        f"{info.get('kept') or '?'}'s is kept"
                        + (f"; {info['ask']} asked a manager" if info.get("ask") else ""))
            out.append(Change(gene, "changed", place, [what]))
            continue
        if ta is not None and tb is not None and ser.semantic(ta) == ser.semantic(tb):
            continue                       # only stamps or line order
        place = ser.unit_place(tb if tb is not None else ta)
        if ta is None:
            out.append(Change(key, "added", place, describe(None, tb)
                              if structure(tb) is None else []))
        elif tb is None:
            out.append(Change(key, "removed", place))
        else:
            out.append(Change(key, "changed", place, describe(ta, tb)))
    return out
