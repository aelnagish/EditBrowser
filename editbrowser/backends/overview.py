"""The whole genome at a glance: which sequences to draw, how many bins each gets,
and how a track's values become shades. No Qt here.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

import numpy as np

MAX_SEQUENCES = 40            # sequences drawn at most
MIN_SHARE = 0.005             # a "main" sequence holds at least this share of the genome
MAX_BINS = 400                # bins of the longest sequence


def main_sequences(chroms: list[tuple[str, int]], *, everything: bool = False,
                   max_n: int = MAX_SEQUENCES,
                   min_share: float = MIN_SHARE) -> list[tuple[str, int]]:
    """The sequences worth a row each, in the order of the file: those holding at
    least ``min_share`` of the genome (an assembly's chromosomes, not its thousands
    of small scaffolds), ``max_n`` at most, the longest first when there are more.
    ``everything``: no share threshold (still ``max_n`` at most)."""
    known = [(n, int(length)) for n, length in chroms if int(length) > 0]
    if not known:
        return []
    total = sum(length for _n, length in known)
    keep = known if everything else [c for c in known if c[1] >= min_share * total]
    if not keep:
        keep = [max(known, key=lambda c: c[1])]
    if len(keep) > max_n:
        longest = set(sorted(keep, key=lambda c: -c[1])[:max_n])
        keep = [c for c in keep if c in longest][:max_n]
    return keep


def bins_for(length: int, longest: int, max_bins: int = MAX_BINS) -> int:
    """Bins of a sequence, in proportion to its length (the longest gets them all)."""
    if longest <= 0:
        return 1
    return int(max(1, round(max_bins * length / longest)))


def shades(rows: dict[str, list[float] | None]) -> dict[str, np.ndarray]:
    """Each sequence's values as 0..1, on one scale for the whole genome: 1 is the
    98th percentile of the bins that hold something (so one extreme bin does not
    wash out the rest), NaN stays NaN."""
    arrays = {k: np.asarray(v, dtype=np.float64) for k, v in rows.items() if v is not None}
    if not arrays:
        return {}
    every = np.concatenate([a[np.isfinite(a)] for a in arrays.values()]) \
        if arrays else np.zeros(0)
    positive = every[every > 0]
    top = float(np.percentile(positive, 98)) if len(positive) else 0.0
    if top <= 0:
        return {k: np.where(np.isfinite(a), 0.0, np.nan) for k, a in arrays.items()}
    return {k: np.clip(a / top, 0.0, 1.0) for k, a in arrays.items()}
