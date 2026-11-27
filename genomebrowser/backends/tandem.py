"""The inside of a tandem repeat (a satellite array): its monomers, how alike they
are, and whether they come in groups (a higher-order repeat).

Given the bases of a region, ``analyse`` finds the repeat's period, where the array
lies in the region, cuts it into monomers (following small insertions and
deletions), builds their consensus, measures each monomer's identity to it, and
looks for a higher-order repeat: a number of monomers k such that a monomer is
more like the one k further on than like its neighbour.

No Qt here; numpy only. Developer: Abdullah Yusuf
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from genomebrowser.backends.dotplot import word_codes

MAX_REGION = 1_000_000            # bases analysed at most
MIN_PERIOD = 2
MAX_PERIOD = 20_000
MIN_COPIES = 3                    # fewer copies than this is not called a tandem repeat
MAX_MATRIX = 1500                 # monomers compared with each other for the HOR
MAX_LAG = 60


class TandemError(ValueError):
    """No tandem repeat could be described; the message says why."""


@dataclass
class TandemResult:
    period: int                                   # the commonest monomer length
    support: float                                # share of words repeated at that distance
    array_start: int                              # where the array lies in the region
    array_end: int
    bounds: list[int] = field(default_factory=list)       # monomer starts, and the last end
    identity: np.ndarray = field(default_factory=lambda: np.zeros(0))   # to the consensus
    consensus: str = ""
    lag_identity: np.ndarray = field(default_factory=lambda: np.zeros(0))  # index = lag
    hor: int | None = None                        # monomers per higher-order unit

    @property
    def copies(self) -> int:
        return max(0, len(self.bounds) - 1)

    def monomers(self) -> list[tuple[int, int]]:
        return list(zip(self.bounds[:-1], self.bounds[1:]))


def _bytes(seq: str) -> np.ndarray:
    return np.frombuffer(seq.upper().encode("ascii", "replace"), dtype=np.uint8)


def find_period(seq: str, min_period: int = MIN_PERIOD,
                max_period: int = MAX_PERIOD) -> tuple[int, float]:
    """(period, support): the commonest distance between a word and its next copy,
    and the share of the region's words that have a copy at that distance.

    Raises ``TandemError`` when nothing repeats often enough."""
    n = len(seq)
    if n < 2 * MIN_PERIOD * MIN_COPIES:
        raise TandemError("The region is too short to hold a tandem repeat.")
    best: tuple[int, float] | None = None
    for word in (12, 8, 5, 4):
        if n < word * 4:
            continue
        codes, pos = word_codes(seq, word)
        if len(codes) < 8:
            continue
        order = np.lexsort((pos, codes))
        c, p = codes[order], pos[order]
        same = c[1:] == c[:-1]
        dist = (p[1:] - p[:-1])[same]
        dist = dist[(dist >= max(min_period, 1)) & (dist <= max_period)]
        if not len(dist):
            continue
        counts = np.bincount(dist)
        period = int(np.argmax(counts))
        # a word shorter than the period has copies inside one monomer too, so the
        # true period can be a multiple of the commonest distance: prefer the
        # commonest distance that is at least the word's length
        if period < word:
            longer = counts.copy()
            longer[:word] = 0
            if longer.max() >= 0.5 * counts.max():
                period = int(np.argmax(longer))
        support = float(counts[period]) / max(1, len(codes))
        if support >= 0.15 and (best is None or support > best[1] * 1.5):
            best = (period, support)
        if best is not None and best[1] >= 0.3:
            break
    if best is None:
        raise TandemError("No tandem repeat was found in this region.")
    return base_period(seq, best[0]), best[1]


def shift_match(seq: str, shift: int) -> float:
    """Share of the bases that equal the base ``shift`` further on, in the half of
    the region where that share is highest (so the unique sequence beside an array
    does not dilute it)."""
    b = _bytes(seq)
    if shift <= 0 or len(b) <= shift + 8:
        return 0.0
    match = ((b[:-shift] == b[shift:]) & (b[:-shift] != ord("N"))).astype(np.float64)
    win = max(8, len(match) // 2)
    cs = np.concatenate(([0.0], np.cumsum(match)))
    return float(((cs[win:] - cs[:-win]) / win).max())


def base_period(seq: str, period: int) -> int:
    """The monomer under a higher-order unit: words of a dozen bases repeat best at
    the unit's length when its monomers differ by a tenth or more, so the commonest
    distance is then a multiple of the monomer. The monomer is the shortest
    whole fraction of it at which most bases still match."""
    best = period
    for k in range(2, 25):
        d = int(round(period / k))
        if d < max(MIN_PERIOD, 4):
            break
        for cand in (d, d - 1, d + 1):
            if cand >= MIN_PERIOD and shift_match(seq, cand) >= 0.55:
                best = cand
                break
    return best


def array_extent(seq: str, period: int) -> tuple[int, int]:
    """[start, end) of the longest stretch whose bases match the ones a period
    further on (the array; the unique sequence beside it is left out). A few bases
    more or less than a period count too, so insertions and deletions inside the
    monomers do not break the array into pieces."""
    b = _bytes(seq)
    n = len(b)
    if n <= period + 8:
        return 0, n
    win = max(8, min(period, 48))
    reach = min(3, max(0, period // 10))
    width = n - period - reach                    # places compared at every shift
    if width < win:
        return 0, n
    known = b[:width] != ord("N")
    frac = np.zeros(width - win + 1)
    exact = None
    for d in range(-reach, reach + 1):
        match = (b[:width] == b[period + d:period + d + width]) & known
        cs = np.concatenate(([0], np.cumsum(match, dtype=np.int64)))
        frac = np.maximum(frac, (cs[win:] - cs[:-win]) / win)
        if d == 0:
            exact = cs
    # chance alone gives about a third here (the best of a few shifts over a short
    # window); the monomers of a higher-order repeat match their neighbours by two
    # thirds or so
    good = frac >= 0.5
    if not good.any():
        return 0, n
    edges = np.flatnonzero(np.diff(np.concatenate(([0], good.view(np.int8), [0]))))
    starts, ends = edges[::2], edges[1::2]
    # runs separated by less than two periods are one array
    keep_s, keep_e = [int(starts[0])], [int(ends[0])]
    for s, e in zip(starts[1:].tolist(), ends[1:].tolist()):
        if s - keep_e[-1] <= 2 * period:
            keep_e[-1] = e
        else:
            keep_s.append(s)
            keep_e.append(e)
    k = int(np.argmax(np.array(keep_e) - np.array(keep_s)))
    start = keep_s[k]
    last = min(width, keep_e[k] + win - 1)        # the end of the last good window
    # a window is good with part of it still outside the array: move each end in
    # to where a dozen bases in a row repeat exactly
    fine = min(12, win)
    run = (exact[fine:] - exact[:-fine]) == fine
    inside = np.flatnonzero(run[start:max(start + 1, last - fine + 1)])
    if len(inside):
        start, last = start + int(inside[0]), start + int(inside[-1]) + fine
    end = min(n, last + period)                   # and the last copy itself
    return start, end


def split_monomers(seq: str, period: int, start: int = 0, end: int | None = None) -> list[int]:
    """Monomer boundaries in [start, end): each next boundary is looked for near one
    period after the last, where the bases best match the start of the first
    monomer, so an insertion or a deletion shifts one monomer and not the rest."""
    b = _bytes(seq)
    end = len(b) if end is None else min(len(b), end)
    if end - start < period:
        return [start, end] if end > start else [start]
    anchor_len = int(min(period, max(8, min(24, period))))
    anchor = b[start:start + anchor_len]
    slack = max(1, min(period // 8, 30))
    bounds = [start]
    pos = start
    while pos + period + anchor_len <= end + slack:
        expect = pos + period
        best_d, best_miss = 0, anchor_len + 1
        for d in sorted(range(-slack, slack + 1), key=abs):
            a = expect + d
            if a <= pos or a + anchor_len > end:
                continue
            miss = int(np.count_nonzero(b[a:a + anchor_len] != anchor))
            if miss < best_miss:
                best_d, best_miss = d, miss
        nxt = expect + (best_d if best_miss <= anchor_len // 3 else 0)
        if nxt >= end or nxt <= pos:
            break
        bounds.append(nxt)
        pos = nxt
        # the anchor follows the array as it drifts: the monomer just read
        if best_miss <= anchor_len // 3:
            anchor = b[pos:pos + anchor_len] if pos + anchor_len <= end else anchor
    if end - bounds[-1] >= max(1, period // 2) and end > bounds[-1]:
        bounds.append(end if end - bounds[-1] <= period + slack else bounds[-1] + period)
    return bounds


def edit_distance(a: str, b: str) -> int:
    """Levenshtein distance (substitutions, insertions, deletions)."""
    if a == b:
        return 0
    if not a or not b:
        return max(len(a), len(b))
    x, y = _bytes(a), _bytes(b)
    idx = np.arange(len(y) + 1)
    prev = idx.copy()
    for i in range(1, len(x) + 1):
        sub = prev[:-1] + (y != x[i - 1])
        dele = prev[1:] + 1
        cur = np.empty(len(y) + 1, dtype=np.int64)
        cur[0] = i
        cur[1:] = np.minimum(sub, dele)
        # insertions run along the row: cur[j] = min over k <= j of cur[k] + (j - k)
        cur = np.minimum.accumulate(cur - idx) + idx
        prev = cur
    return int(prev[-1])


def identity(a: str, b: str) -> float:
    """1 - edit distance / the longer length, as a fraction."""
    longest = max(len(a), len(b))
    return 1.0 if longest == 0 else 1.0 - edit_distance(a, b) / longest


def consensus_of(monomers: list[str], period: int) -> str:
    """The commonest base at each position, over the monomers of the commonest
    length (the others would shift the columns)."""
    same = [m for m in monomers if len(m) == period]
    if not same:
        same = [m[:period].ljust(period, "N") for m in monomers]
    arr = np.array([np.frombuffer(m.encode("ascii", "replace"), dtype=np.uint8)
                    for m in same])
    out = []
    for col in arr.T:
        vals, counts = np.unique(col[col != ord("N")], return_counts=True)
        out.append(chr(int(vals[int(np.argmax(counts))])) if len(vals) else "N")
    return "".join(out)


def lag_profile(monomers: list[str], period: int, max_lag: int = MAX_LAG) -> np.ndarray:
    """Mean identity between monomers ``lag`` apart, for lag 0..max_lag (NaN where
    too few pairs). Only monomers of the commonest length are compared, base by
    base."""
    keep = [i for i, m in enumerate(monomers) if len(m) == period][:MAX_MATRIX]
    out = np.full(max_lag + 1, np.nan)
    if len(keep) < 4:
        return out
    arr = np.array([np.frombuffer(monomers[i].encode("ascii", "replace"), dtype=np.uint8)
                    for i in keep])
    index = np.array(keep)
    out[0] = 1.0
    for lag in range(1, max_lag + 1):
        # pairs that are exactly ``lag`` monomers apart in the array
        j = np.searchsorted(index, index + lag)
        ok = (j < len(index))
        ok[ok] &= index[j[ok]] == index[ok] + lag
        if ok.sum() < 3:
            continue
        out[lag] = float((arr[ok] == arr[j[ok]]).mean())
    return out


def find_hor(profile: np.ndarray, copies: int) -> int | None:
    """The number of monomers in a higher-order unit: the smallest lag at which
    monomers are clearly more alike than neighbours are, None when there is none."""
    if len(profile) < 3 or np.isnan(profile[1]):
        return None
    limit = min(len(profile) - 1, max(2, copies // 3))
    lags = np.arange(2, limit + 1)
    vals = profile[2:limit + 1]
    if not len(vals) or np.all(np.isnan(vals)):
        return None
    top = float(np.nanmax(vals))
    gain = top - float(profile[1])
    # a real unit: clearly above the neighbours, and above the lags between
    if gain < 0.03 or gain < 0.25 * (1.0 - float(profile[1])):
        return None
    near = lags[np.nan_to_num(vals, nan=-1.0) >= top - 0.25 * gain]
    return int(near[0]) if len(near) else None


def analyse(seq: str, *, period: int | None = None) -> TandemResult:
    """Describe the tandem repeat of ``seq`` (see the module's text). Positions in
    the result are offsets in ``seq``. Raises ``TandemError`` when there is none."""
    seq = seq.upper()
    if len(seq) > MAX_REGION:
        raise TandemError(f"The region is {len(seq):,} bp; the longest analysed is "
                          f"{MAX_REGION:,} bp. Zoom in or select the array.")
    support = 1.0
    if period is None:
        period, support = find_period(seq)
    period = int(period)
    if period < MIN_PERIOD:
        raise TandemError("No tandem repeat was found in this region.")
    a, b = array_extent(seq, period)
    bounds = split_monomers(seq, period, a, b)
    if len(bounds) - 1 < MIN_COPIES:
        raise TandemError(f"A repeat of {period:,} bp is here, but fewer than "
                          f"{MIN_COPIES} copies of it are in this region.")
    monomers = [seq[s:e] for s, e in zip(bounds[:-1], bounds[1:])]
    lengths = np.array([len(m) for m in monomers])
    modal = int(np.bincount(lengths).argmax())
    cons = consensus_of(monomers, modal)
    ident = np.array([identity(m, cons) for m in monomers])
    profile = lag_profile(monomers, modal)
    return TandemResult(period=modal, support=support, array_start=bounds[0],
                        array_end=bounds[-1], bounds=bounds, identity=ident,
                        consensus=cons, lag_identity=profile,
                        hor=find_hor(profile, len(monomers)))


def monomers_as_bed(result: TandemResult, chrom: str, offset: int, name: str = "monomer") -> str:
    """BED6: one line per monomer, the score its identity to the consensus x 1000."""
    lines = []
    for k, ((s, e), ident) in enumerate(zip(result.monomers(), result.identity.tolist()), 1):
        lines.append(f"{chrom}\t{offset + s}\t{offset + e}\t{name}_{k}\t"
                     f"{max(0, round(1000 * ident))}\t+\n")
    return "".join(lines)
