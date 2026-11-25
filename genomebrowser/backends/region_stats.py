"""Numbers for one region of the genome: its bases, what the annotation covers in
it, and how methylated it is. No Qt here.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

from dataclasses import dataclass, field

MAX_SEQUENCE = 200_000_000        # bases counted at most for the composition


@dataclass
class Composition:
    length: int = 0
    a: int = 0
    c: int = 0
    g: int = 0
    t: int = 0
    n: int = 0                    # N and every other letter
    cpg: int = 0

    @property
    def known(self) -> int:
        return self.a + self.c + self.g + self.t

    @property
    def gc_percent(self) -> float | None:
        """G+C over the bases that are known (N left out); None with none known."""
        return 100.0 * (self.g + self.c) / self.known if self.known else None

    @property
    def n_percent(self) -> float | None:
        return 100.0 * self.n / self.length if self.length else None

    @property
    def cpg_obs_exp(self) -> float | None:
        """Observed CpG over the number expected from the C and G content."""
        if not self.c or not self.g or not self.known:
            return None
        return self.cpg * self.known / (self.c * self.g)


def composition(seq: str) -> Composition:
    """Base counts of ``seq`` (case does not matter)."""
    s = seq.upper()
    out = Composition(length=len(s), a=s.count("A"), c=s.count("C"), g=s.count("G"),
                      t=s.count("T") + s.count("U"), cpg=s.count("CG"))
    out.n = out.length - out.known
    return out


def merged_length(intervals: list[tuple[int, int]]) -> int:
    """Bases covered by at least one of the intervals (overlaps counted once)."""
    total = 0
    cur_s = cur_e = None
    for s, e in sorted(intervals):
        if e <= s:
            continue
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                total += cur_e - cur_s
            cur_s, cur_e = s, e
        elif e > cur_e:
            cur_e = e
    if cur_e is not None:
        total += cur_e - cur_s
    return total


@dataclass
class Cover:
    """What one annotation track covers in a region."""

    track: str
    features: int = 0
    covered: int = 0                               # bases under at least one feature
    by_kind: list[tuple[str, int, int]] = field(default_factory=list)   # kind, n, bases


def annotation_cover(track, ref_id: str, start: int, end: int, top: int = 12) -> Cover:
    """Features of ``track`` that overlap [start, end): how many, how many bases they
    cover (clipped to the region, overlaps counted once), and the same per feature
    type, the types covering most first (``top`` of them, the rest as "other")."""
    out = Cover(track=getattr(track, "name", ""))
    ix = track.index(ref_id) if hasattr(track, "index") else None
    if ix is None or end <= start:
        return out
    kinds: dict[str, list[tuple[int, int]]] = {}
    every: list[tuple[int, int]] = []
    for i in ix.query(start, end):
        it = ix.items[i]
        s, e = max(start, int(it.start)), min(end, int(it.end))
        if e <= s:
            continue
        out.features += 1
        every.append((s, e))
        kinds.setdefault(str(it.kind or "feature"), []).append((s, e))
    out.covered = merged_length(every)
    rows = sorted(((k, len(v), merged_length(v)) for k, v in kinds.items()),
                  key=lambda r: (-r[2], r[0]))
    if len(rows) > top:
        rest = rows[top:]
        rest_iv = [iv for k, _n, _b in rest for iv in kinds[k]]
        rows = rows[:top] + [("other", sum(r[1] for r in rest), merged_length(rest_iv))]
    out.by_kind = rows
    return out


def methylation_rows(track, ref_id: str, start: int, end: int) -> list[tuple[str, int, float]]:
    """(context, sites, percent methylated) of a methylation track's file in the
    region: reads modified over reads in all. Empty when the region is too wide to
    be read in full, or holds no call."""
    totals = track.region_totals(ref_id, start, end) if hasattr(track, "region_totals") else {}
    rows = []
    for ctx in ("CG", "CHG", "CHH", "other"):
        got = totals.get(ctx)
        if got and got[2] > 0:
            rows.append((ctx, int(got[0]), 100.0 * got[1] / got[2]))
    return rows


def as_tsv(rows: list[tuple[str, str]]) -> str:
    """The table as tab-separated text for the clipboard (a row with an empty value
    is a heading)."""
    return "".join(f"{a}\t{b}\n" for a, b in rows)
