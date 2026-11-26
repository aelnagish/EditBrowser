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
    old: str | None = field(default=None, repr=False, compare=False)   # unit texts,
    new: str | None = field(default=None, repr=False, compare=False)   # for plain()

    def where(self) -> str:
        seqid, start, end, _s = self.place
        return f"{seqid}:{start:,}-{end:,}" if seqid or start or end else ""

    def plain(self) -> list[str]:
        """What changed, in plain words for a biologist (qian 2026-11-26): no field
        names, no "(none) ->"."""
        if self.old is None and self.new is None:
            return list(self.details)
        if self.new is None:
            return ["Deleted"]
        return describe_plain(self.old, self.new)

    def __str__(self) -> str:
        seqid, start, end, _s = self.place
        # a manager's word or a kept version has no place of its own: no ":0-0"
        where = f"  {seqid}:{start:,}-{end:,}" if seqid or start or end else ""
        head = f"{self.kind:8} {self.unit}{where}"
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


def _plain(value, empty: str) -> str:
    """An attribute value as people read it (GFF3 percent escapes undone)."""
    from urllib.parse import unquote

    return empty if value is None else unquote(str(value))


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
            # GFF3 escapes "," ";" "=" as %2C etc.: show them plain (qian 2026-11-26)
            out.append(f"{who}: {k} {_plain(aa.get(k), '(none)')} -> "
                       f"{_plain(bb.get(k), '(none)')}")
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


_PART_WORDS = {"five_prime_UTR": "5' UTR", "three_prime_UTR": "3' UTR",
               "five_prime_utr": "5' UTR", "three_prime_utr": "3' UTR",
               "start_codon": "start codon", "stop_codon": "stop codon"}
_QUIET = {"ID", "Parent", "approved_at", "approved_by", "approved_with", "status",
          "edited_by"}
_ATTR_WORDS = {"Name": "Name", "Note": "Note", "curation_note": "Note",
               "product": "Product", "tag": "Tag"}


def _short_time(iso: str) -> str:
    """"26 Nov 12:15" in local time from an ISO time."""
    import datetime as _dt

    try:
        when = _dt.datetime.fromisoformat(str(iso).replace("Z", "+00:00"))
    except ValueError:
        return ""
    if when.tzinfo is None:
        when = when.replace(tzinfo=_dt.timezone.utc)
    when = when.astimezone()
    return f"{when.day} {when.strftime('%b %H:%M')}"


def _plain_attrs(a: ser.Feature | None, b: ser.Feature) -> list[str]:
    aa = {k: _plain(v, "") for k, v in (a.attrs if a else []) if k not in ser.STAMP_ATTRS}
    bb = {k: _plain(v, "") for k, v in b.attrs if k not in ser.STAMP_ATTRS}
    out = []
    if a is not None and a.strand != b.strand:
        out.append(f"Strand: {a.strand} → {b.strand}")
    if a is not None and a.type != b.type:
        out.append(f"Type: {a.type} → {b.type}")
    # the approval, always said (qian 2026-11-26)
    st_a, st_b = aa.get("status", ""), bb.get("status", "")
    by = bb.get("approved_by", "")
    when = _short_time(bb.get("approved_at", ""))
    if st_a != st_b or aa.get("approved_by") != by or aa.get("approved_at") != \
            bb.get("approved_at"):
        if st_b.lower() in ("approved", "finished", "confirmed"):
            out.append(f"{st_b}" + (f" by {by}" if by else "") + (f", {when}" if when else ""))
        elif st_b:
            out.append(f"Marked {st_b}")
        elif st_a:
            out.append(f"No longer {st_a.lower()}: it needs approving again")
        elif by:
            # approved, then changed in the same round: the approval went with it
            out.append(f"Approved by {by}" + (f", {when}" if when else "")
                       + ", then changed: it needs approving again")
    if bb.get("edited_by") and bb.get("edited_by") != aa.get("edited_by"):
        out.append(f"Changed after approval by {bb['edited_by']}")
    for k in sorted(set(aa) | set(bb)):
        if k in _QUIET or aa.get(k) == bb.get(k):
            continue
        word = _ATTR_WORDS.get(k, k.replace("_", " ").capitalize())
        x, y = aa.get(k), bb.get(k)
        out.append(f"{word} removed" if not y else f"{word}: {y}" if not x
                   else f"{word}: {x} → {y}")
    return out


def _plain_parts(word: str, a: list[tuple[int, int]], b: list[tuple[int, int]],
                 strand: str = "+") -> list[str]:
    """Exons by number in transcript order, 5' to 3' (qian 2026-11-26): "Exon 3 end
    moved: 7,213,682 → 7,214,146"; start and end as the transcript reads."""
    gone = [p for p in a if p not in b]
    new = [p for p in b if p not in a]
    minus = strand == "-"

    def num(p, parts) -> int:
        order = sorted(parts, reverse=minus)
        return order.index(p) + 1

    out = []
    for p in list(gone):
        q = next((q for q in new if q[0] <= p[1] and p[0] <= q[1]), None)
        if q is None:
            continue
        gone.remove(p)
        new.remove(q)
        k = num(q, b)
        if p[0] != q[0] and p[1] == q[1]:
            side = "end" if minus else "start"
            out.append(f"{word} {k} {side} moved: {p[0]:,} → {q[0]:,} (now {_span(q)})")
        elif p[1] != q[1] and p[0] == q[0]:
            side = "start" if minus else "end"
            out.append(f"{word} {k} {side} moved: {p[1]:,} → {q[1]:,} (now {_span(q)})")
        else:
            out.append(f"{word} {k} changed: {_span(p)} → {_span(q)}")
    out += [f"{word} {num(p, a)} removed: {_span(p)}" for p in gone]
    out += [f"{word} {num(p, b)} added: {_span(p)}" for p in new]
    return out


def describe_plain(a: str | None, b: str) -> list[str]:
    """What changed from unit text ``a`` to ``b``, in plain words: one short line
    each, transcripts named as the track names them."""
    sa, sb = structure(a), structure(b)
    if sb is None or (a is not None and sa is None):
        return ["Changed"]

    def name(lines) -> str:
        return _plain(lines[0].attr("Name"), "") or lines[0].id

    if sa is None:                          # a new gene
        out = []
        for tid, lines in sb.transcripts.items():
            n = len(_parts(lines, "exon"))
            out.append(f"New: {name(lines)}, {n} exon{'' if n == 1 else 's'}, "
                       f"{_span((lines[0].start, lines[0].end))}")
        return out or ["New gene"]
    out = _plain_attrs(sa.root, sb.root)
    many = len(set(sa.transcripts) | set(sb.transcripts)) > 1
    for tid in sorted(set(sa.transcripts) - set(sb.transcripts)):
        out.append(f"Transcript {name(sa.transcripts[tid])} removed")
    for tid in sorted(set(sb.transcripts) - set(sa.transcripts)):
        lines = sb.transcripts[tid]
        n = len(_parts(lines, "exon"))
        out.append(f"Transcript {name(lines)} added ({n} exon{'' if n == 1 else 's'}, "
                   f"{_span((lines[0].start, lines[0].end))})")
    for tid in sorted(set(sa.transcripts) & set(sb.transcripts)):
        la, lb = sa.transcripts[tid], sb.transcripts[tid]
        got = _plain_attrs(la[0], lb[0])
        got += _plain_parts("Exon", _parts(la, "exon"), _parts(lb, "exon"), lb[0].strand)
        ca, cb = _parts(la, "CDS"), _parts(lb, "CDS")
        if ca != cb:
            if ca and cb:
                got.append(f"CDS changed: {_span((ca[0][0], ca[-1][1]))} → "
                           f"{_span((cb[0][0], cb[-1][1]))}")
            else:
                got.append("CDS removed" if ca else
                           f"CDS added: {_span((cb[0][0], cb[-1][1]))}")
        others = [_PART_WORDS.get(k, k.replace("_", " "))
                  for k in sorted({f.type for f in la[1:] + lb[1:]} - {"exon", "CDS"})
                  if _parts(la, k) != _parts(lb, k)]
        others = list(dict.fromkeys(others))
        if others:
            got.append(" and ".join(others) + " changed")
        if many and got:
            out.append(f"{name(lb)}:")
            out += ["  " + x for x in got]
        else:
            out += got
    return out or ["Only how the lines are written changed"]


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
                what = "the manager's decision was taken back"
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
                              if structure(tb) is None else [], None, tb))
        elif tb is None:
            out.append(Change(key, "removed", place, [], ta, None))
        else:
            out.append(Change(key, "changed", place, describe(ta, tb), ta, tb))
    return out
