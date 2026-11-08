"""GFF3 text <-> units.

A *unit* is one top-level feature (a gene, a TE, a repeat region) with every feature
below it, as GFF3 lines. Units are what genome_vcs stores, compares and merges. Two
special units hold the rest of a file: ``#header`` (directives and comments before the
first feature) and ``#fasta`` (an embedded ##FASTA section).
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field

HEADER = "#header"
FASTA = "#fasta"
# who changed a feature last and when: kept, but not a change by itself
STAMP_ATTRS = ("last_curator", "last_edited")


@dataclass
class Feature:
    seqid: str
    source: str
    type: str
    start: int            # 1-based, as in the file
    end: int
    score: str
    strand: str
    phase: str
    attrs: list[tuple[str, str]] = field(default_factory=list)

    @property
    def id(self) -> str:
        return self.attr("ID")

    def attr(self, key: str) -> str:
        return next((v for k, v in self.attrs if k == key), "")

    @property
    def parents(self) -> list[str]:
        p = self.attr("Parent")
        return [x for x in p.split(",") if x] if p else []

    def line(self) -> str:
        a = ";".join(f"{k}={v}" for k, v in self.attrs) or "."
        return "\t".join((self.seqid, self.source, self.type, str(self.start),
                          str(self.end), self.score, self.strand, self.phase, a))

    def without_stamps(self) -> "Feature":
        return Feature(self.seqid, self.source, self.type, self.start, self.end, self.score,
                       self.strand, self.phase,
                       [(k, v) for k, v in self.attrs if k not in STAMP_ATTRS])


def parse_line(line: str) -> Feature | None:
    cols = line.rstrip("\r\n").split("\t")
    if len(cols) < 9:
        return None
    try:
        start, end = int(cols[3]), int(cols[4])
    except ValueError:
        return None
    attrs = []
    for part in cols[8].strip().split(";"):
        part = part.strip()
        if not part or part == ".":
            continue
        k, _, v = part.partition("=")
        attrs.append((k.strip(), v.strip()))
    return Feature(cols[0], cols[1], cols[2], start, end, cols[5], cols[6], cols[7], attrs)


def features(text: str) -> list[Feature]:
    return [f for ln in text.splitlines() if ln and not ln.startswith("#")
            for f in [parse_line(ln)] if f is not None]


def split_units(text: str) -> dict[str, str]:
    """GFF3 text -> {unit key: its lines}. A unit is keyed by its top feature's ID (or
    its place, when it has none); a feature belongs to the unit of its first parent."""
    header: list[str] = []
    body: list[tuple[str, Feature | None]] = []
    fasta: list[str] = []
    in_fasta = False
    for ln in text.splitlines():
        if in_fasta:
            fasta.append(ln)
        elif ln.startswith("##FASTA"):
            in_fasta = True
            fasta.append(ln)
        elif not ln.strip():
            continue
        elif ln.startswith("#"):
            if not body:
                header.append(ln)
            elif ln.strip() != "###":
                body.append((ln, None))        # a comment stays with the feature above
        else:
            body.append((ln, parse_line(ln)))
    root_of: dict[str, str] = {}
    units: dict[str, list[str]] = {}
    key_at: dict[int, str] = {}
    for i, (_ln, f) in enumerate(body):
        if f is not None and not f.parents:
            key = f.id or f"{f.seqid}:{f.type}:{f.start}-{f.end}:{f.strand}"
            base, n = key, 1
            while key in units:                   # the same ID twice: keep both
                n += 1
                key = f"{base}#{n}"
            units[key] = []
            key_at[i] = key
            if f.id:
                root_of.setdefault(f.id, key)
    # children: their unit is their first parent's (parents may come after them)
    for _round in range(20):
        changed = False
        for _ln, f in body:
            if f is None or not f.parents or (f.id and f.id in root_of):
                continue
            up = root_of.get(f.parents[0])
            if up is not None and f.id:
                root_of[f.id] = up
                changed = True
        if not changed:
            break
    last = None
    for i, (ln, f) in enumerate(body):
        if f is None:
            if last is not None:
                units[last].append(ln)
            continue
        if i in key_at:
            key = key_at[i]
        else:
            key = root_of.get(f.parents[0])
            if key is None:                       # its parent is not in the file
                key = f"orphan:{f.parents[0]}"
                units.setdefault(key, [])
        units[key].append(ln)
        last = key
    out = {k: "\n".join(v) + "\n" for k, v in units.items() if v}
    # always a header, starting with the version line: written back the same
    if not header or not header[0].startswith("##gff-version"):
        header.insert(0, "##gff-version 3")
    out[HEADER] = "\n".join(header) + "\n"
    if fasta:
        out[FASTA] = "\n".join(fasta) + "\n"
    return out


def _natural(s: str):
    return [int(p) if p.isdigit() else p.lower() for p in re.split(r"(\d+)", s)]


def unit_place(text: str) -> tuple[str, int, int, str]:
    """(seqid, start, end, strand) of a unit's top feature."""
    fs = features(text)
    if not fs:
        return ("", 0, 0, ".")
    top = next((f for f in fs if not f.parents), fs[0])
    return (top.seqid, min(f.start for f in fs), max(f.end for f in fs), top.strand)


def join_units(units: dict[str, str]) -> str:
    """Units -> GFF3 text: the header, the features by sequence and position, FASTA."""
    head = units.get(HEADER, "##gff-version 3\n")
    rest = [(k, v) for k, v in units.items() if k not in (HEADER, FASTA)]
    places = {k: unit_place(v) for k, v in rest}
    rest.sort(key=lambda kv: (_natural(places[kv[0]][0]), places[kv[0]][1], kv[0]))
    parts = [head] + [v if v.endswith("\n") else v + "\n" for _k, v in rest]
    if FASTA in units:
        parts.append(units[FASTA])
    return "".join(parts)


def semantic(text: str | None) -> str | None:
    """A unit as compared: stamps left out, lines in a fixed order."""
    if text is None:
        return None
    lines = []
    for ln in text.splitlines():
        f = parse_line(ln) if ln and not ln.startswith("#") else None
        lines.append(f.without_stamps().line() if f else ln.rstrip())
    return "\n".join(sorted(lines))


def digest(text: str) -> str:
    return hashlib.sha1(text.encode("utf-8")).hexdigest()
