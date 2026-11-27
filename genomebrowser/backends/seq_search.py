"""Find a DNA motif, primer or monomer in a long sequence.

The query may hold IUPAC codes (R = A or G, N = any base…), is searched on both
strands, and may differ from the sequence at up to ``mismatches`` positions. No Qt
here. The sequence is read in pieces of a few megabases, so a 700 Mb scaffold never
needs a second copy in memory, ``progress(done, total)`` can be shown and
``cancel()`` stops the search between two pieces.

Positions are 0-based, half-open, on the forward strand of the sequence. A hit on
the reverse strand (strand "-") is where the reverse complement of the query lies.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

# base -> the set of bases it stands for, as bits (A=1, C=2, G=4, T=8)
IUPAC_BITS = {
    "A": 1, "C": 2, "G": 4, "T": 8, "U": 8,
    "R": 1 | 4, "Y": 2 | 8, "S": 2 | 4, "W": 1 | 8, "K": 4 | 8, "M": 1 | 2,
    "B": 2 | 4 | 8, "D": 1 | 4 | 8, "H": 1 | 2 | 8, "V": 1 | 2 | 4, "N": 15,
}
_COMPLEMENT = str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRSWMKVHDBN")
MIN_QUERY = 4                 # shorter queries match almost everywhere
MAX_QUERY = 2000
CHUNK = 1 << 22               # bases looked at per step (about 4 Mb)


class QueryError(ValueError):
    """The query cannot be searched; the message says why, in plain words."""


@dataclass(frozen=True)
class Hit:
    start: int
    end: int
    strand: str               # "+" or "-"
    mismatches: int


def clean_query(text: str) -> str:
    """The query as searched: upper case, U as T, blanks, digits and FASTA header
    lines dropped. Raises ``QueryError`` when it is not a DNA sequence."""
    lines = [ln for ln in str(text).splitlines() if not ln.lstrip().startswith(">")]
    q = "".join(ch for ch in "".join(lines).upper() if not (ch.isspace() or ch.isdigit()))
    q = q.replace("U", "T").replace("-", "")
    if not q:
        raise QueryError("Type the bases to look for.")
    bad = sorted({ch for ch in q if ch not in IUPAC_BITS})
    if bad:
        raise QueryError("Not a DNA base: " + " ".join(bad[:8]) + ". Use A, C, G, T and "
                         "the IUPAC codes (R, Y, S, W, K, M, B, D, H, V, N).")
    if len(q) < MIN_QUERY:
        raise QueryError(f"Type at least {MIN_QUERY} bases.")
    if len(q) > MAX_QUERY:
        raise QueryError(f"The query is {len(q):,} bases long; the longest searched is "
                         f"{MAX_QUERY:,}.")
    if all(ch == "N" for ch in q):
        raise QueryError("A query of N only matches everywhere.")
    return q


def reverse_complement(seq: str) -> str:
    return seq.upper().translate(_COMPLEMENT)[::-1]


def max_mismatches(query: str) -> int:
    """The most mismatches that still mean something for this query: a third of its
    definite bases (more, and random sequence matches too)."""
    definite = sum(1 for ch in query if ch != "N")
    return max(0, definite // 3)


# the sequence's own letters as bits: its N (and anything unknown) matches nothing,
# so a run of N is never a hit
_SEQ_LUT = np.zeros(256, dtype=np.uint8)
for _ch, _bits in IUPAC_BITS.items():
    if _ch != "N":
        _SEQ_LUT[ord(_ch)] = _bits
        _SEQ_LUT[ord(_ch.lower())] = _bits


def _query_bits(query: str) -> np.ndarray:
    return np.array([IUPAC_BITS[ch] for ch in query], dtype=np.uint8)


def _exact(seq: str, pattern: str, start: int, end: int, strand: str,
           limit: int) -> list[Hit]:
    out: list[Hit] = []
    m = len(pattern)
    i = seq.find(pattern, start, end)
    while i != -1 and len(out) < limit:
        out.append(Hit(i, i + m, strand, 0))
        i = seq.find(pattern, i + 1, end)
    return out


def find_all(seq: str, query: str, *, mismatches: int = 0, both_strands: bool = True,
             limit: int = 1000, start: int = 0, end: int | None = None,
             progress: Callable[[int, int], None] | None = None,
             cancel: Callable[[], bool] | None = None) -> tuple[list[Hit], bool]:
    """Every place ``query`` (already cleaned) lies in ``seq[start:end]``.

    Returns (hits in order of position, truncated). ``truncated`` is True when the
    search stopped at ``limit`` hits or was cancelled, so more may exist."""
    n = len(seq)
    start = max(0, int(start))
    end = n if end is None else min(n, int(end))
    m = len(query)
    if end - start < m:
        return [], False
    mismatches = max(0, min(int(mismatches), max_mismatches(query)))
    rc = reverse_complement(query)
    strands = [("+", query)]
    if both_strands and rc != query:
        strands.append(("-", rc))
    plain = all(ch in "ACGT" for ch in query)
    if plain and mismatches == 0:
        # the fast way: the interpreter's own substring search
        hits: list[Hit] = []
        for k, (strand, pattern) in enumerate(strands):
            if cancel is not None and cancel():
                return sorted(hits, key=lambda h: (h.start, h.strand)), True
            hits += _exact(seq, pattern, start, end, strand, limit + 1)
            if progress is not None:
                progress((k + 1) * (end - start), len(strands) * (end - start))
        hits.sort(key=lambda h: (h.start, h.strand))
        return hits[:limit], len(hits) > limit

    patterns = [(strand, _query_bits(pattern)) for strand, pattern in strands]
    hits = []
    pos = start
    total = end - start
    while pos < end:
        if cancel is not None and cancel():
            return hits, True
        stop = min(end, pos + CHUNK)
        # the last m-1 bases of a piece start hits that end in the next one
        piece = seq[pos:min(end, stop + m - 1)]
        bits = _SEQ_LUT[np.frombuffer(piece.encode("ascii", "replace"), dtype=np.uint8)]
        width = len(bits) - m + 1
        if width > 0:
            found: list[Hit] = []
            miss = np.empty(width, dtype=np.uint16)
            tmp = np.empty(width, dtype=np.uint8)
            for strand, qb in patterns:
                miss[:] = 0
                for j in range(m):
                    if qb[j] == 15:                  # N in the query: always a match
                        continue
                    np.bitwise_and(bits[j:j + width], qb[j], out=tmp)
                    miss += (tmp == 0)
                at = np.flatnonzero(miss <= mismatches)
                # only hits that start in this piece (not in its overlap)
                at = at[at < stop - pos]
                found += [Hit(pos + int(i), pos + int(i) + m, strand, int(miss[i]))
                          for i in at[:limit + 1].tolist()]
            found.sort(key=lambda h: (h.start, h.strand))
            hits += found
            if len(hits) > limit:
                return hits[:limit], True
        pos = stop
        if progress is not None:
            progress(pos - start, total)
    return hits, False


def hits_as_bed(hits: list[Hit], chrom: str, query: str, name: str = "") -> str:
    """BED6 text: the score is 1000 for an exact hit, less for each mismatch."""
    m = max(1, len(query))
    label = (name or query[:24]).replace("\t", " ").replace(" ", "_") or "hit"
    lines = []
    for h in hits:
        score = max(0, round(1000 * (m - h.mismatches) / m))
        lines.append(f"{chrom}\t{h.start}\t{h.end}\t{label}\t{score}\t{h.strand}\n")
    return "".join(lines)
