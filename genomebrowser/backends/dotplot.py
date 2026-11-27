"""Dot plot of two sequences (or of one against itself) as a picture of counts.

A dot at (x, y) says: the ``word`` bases starting at x in the first sequence are the
same as the ``word`` bases starting at y in the second (forward plot), or as their
reverse complement (reverse plot). A tandem repeat shows as a ladder of diagonals
beside the main one, an inverted repeat as a diagonal running the other way.

The picture has ``size`` x ``size`` cells whatever the sequences' lengths: each cell
counts the matching word pairs that fall in it. No Qt here; numpy only.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

import numpy as np

MAX_WORD = 31                 # a word is packed into 62 bits
MIN_WORD = 4
DENSE_FROM = 17               # words seen this often are counted by a matrix product
_BLOCK = 2048

_CODE = np.full(256, 255, dtype=np.uint8)
for _i, _ch in enumerate("ACGT"):
    _CODE[ord(_ch)] = _i
    _CODE[ord(_ch.lower())] = _i
_CODE[ord("U")] = _CODE[ord("u")] = 3


def word_codes(seq: str, word: int, reverse_complement: bool = False):
    """(codes, positions): the packed value of every ``word``-base word of ``seq``
    that holds A, C, G, T only, and where each starts.

    ``reverse_complement``: the value of each word's reverse complement instead (the
    position is still where the word starts on the forward strand)."""
    word = int(word)
    if not MIN_WORD <= word <= MAX_WORD:
        raise ValueError(f"The word size must be {MIN_WORD} to {MAX_WORD} bases.")
    base = _CODE[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]
    n = len(base) - word + 1
    if n <= 0:
        return np.zeros(0, dtype=np.uint64), np.zeros(0, dtype=np.int64)
    bad = (base == 255)
    # a word is usable when none of its bases is unknown
    cs = np.concatenate(([0], np.cumsum(bad, dtype=np.int64)))
    ok = (cs[word:] - cs[:-word]) == 0
    b = np.where(bad, 0, base).astype(np.uint64)
    codes = np.zeros(n, dtype=np.uint64)
    if reverse_complement:
        comp = np.uint64(3) - b
        for j in range(word):                 # the last base of the word comes first
            codes |= comp[j:j + n] << np.uint64(2 * j)
    else:
        for j in range(word):
            codes |= b[j:j + n] << np.uint64(2 * (word - 1 - j))
    pos = np.flatnonzero(ok)
    return codes[pos], pos.astype(np.int64)


def _cells(pos: np.ndarray, length: int, size: int) -> np.ndarray:
    return np.minimum((pos * size) // max(1, length), size - 1).astype(np.int64)


def _rows_by_cell(starts: np.ndarray, counts: np.ndarray, cells: np.ndarray,
                  size: int) -> np.ndarray:
    """One row per word: how many of its places fall in each cell."""
    total = int(counts.sum())
    row = np.repeat(np.arange(len(starts)), counts)
    first = np.repeat(np.cumsum(counts) - counts, counts)
    at = np.repeat(starts, counts) + (np.arange(total) - first)
    out = np.bincount(row * size + cells[at], minlength=len(starts) * size)
    return out.reshape(len(starts), size).astype(np.float32)


def _count_pairs(cx: np.ndarray, bx: np.ndarray, cy: np.ndarray, by: np.ndarray,
                 size: int) -> np.ndarray:
    """image[y, x] = number of (i, j) with code_x[i] == code_y[j], by cell."""
    img = np.zeros((size, size), dtype=np.float64)
    if not len(cx) or not len(cy):
        return img
    ox, oy = np.argsort(cx, kind="stable"), np.argsort(cy, kind="stable")
    cx, bx, cy, by = cx[ox], bx[ox], cy[oy], by[oy]
    ux, sx, nx = np.unique(cx, return_index=True, return_counts=True)
    uy, sy, ny = np.unique(cy, return_index=True, return_counts=True)
    _, ix, iy = np.intersect1d(ux, uy, assume_unique=True, return_indices=True)
    if not len(ix):
        return img
    sx, nx, sy, ny = sx[ix], nx[ix], sy[iy], ny[iy]
    flat = img.reshape(-1)
    few = (nx < DENSE_FROM) & (ny < DENSE_FROM)
    # words seen a few times: every pair is listed, the groups of one shape together
    shapes = np.unique(np.stack([nx[few], ny[few]], axis=1), axis=0) if few.any() else []
    for a, b in shapes:
        g = few & (nx == a) & (ny == b)
        xs = bx[sx[g][:, None] + np.arange(a)[None, :]]          # (groups, a)
        ys = by[sy[g][:, None] + np.arange(b)[None, :]]          # (groups, b)
        cell = (ys[:, :, None] * size + xs[:, None, :]).reshape(-1)
        flat += np.bincount(cell, minlength=size * size)
    # words seen many times (a satellite's monomer): cells x cells by a matrix product
    many = np.flatnonzero(~few)
    for k in range(0, len(many), _BLOCK):
        g = many[k:k + _BLOCK]
        mx = _rows_by_cell(sx[g], nx[g], bx, size)
        my = _rows_by_cell(sy[g], ny[g], by, size)
        img += (my.T @ mx)
    return img


def dot_counts(seq_x: str, seq_y: str | None = None, *, word: int = 12, size: int = 600,
               both_strands: bool = True) -> tuple[np.ndarray, np.ndarray | None]:
    """(forward, reverse) pictures of ``size`` x ``size`` counts, row = position in
    ``seq_y`` (top to bottom), column = position in ``seq_x``. ``seq_y`` None: the
    sequence against itself. ``reverse`` is None when one strand only is asked for."""
    size = max(2, int(size))
    same = seq_y is None
    seq_y = seq_x if same else seq_y
    cx, px = word_codes(seq_x, word)
    bx = _cells(px, len(seq_x) - word + 1, size)
    if same:
        cy, by = cx, bx
    else:
        cy, py = word_codes(seq_y, word)
        by = _cells(py, len(seq_y) - word + 1, size)
    fwd = _count_pairs(cx, bx, cy, by, size)
    rev = None
    if both_strands:
        cr, pr = word_codes(seq_y, word, reverse_complement=True)
        br = _cells(pr, len(seq_y) - word + 1, size)
        rev = _count_pairs(cx, bx, cr, br, size)
    return fwd, rev


def suggested_word(length: int) -> int:
    """A word size that keeps chance matches to about a thousand dots for a region
    of ``length`` bases (length squared word pairs, one in 4^word alike by chance),
    between 8 and 16."""
    if length <= 4:
        return 8
    k = round(2 * np.log(float(length)) / np.log(4.0) - 5)
    return int(min(16, max(8, k)))
