"""Reading Map to Reference results (``*.rvmap``) written by RepeatViewer.

GenomeBrowser only reads these files: the mapping itself runs in RepeatViewer. The file
format keeps its ``repeatviewer-map`` tag, so existing results open unchanged."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

MAX_FEATURE_COLUMNS = 200

RVMAP_SUFFIX = ".rvmap"

RVMAP_FORMAT = "repeatviewer-map"

RVMAP_VERSION = 1

STATUS_INTACT = "intact"

STATUS_CHANGED = "changed"

STATUS_PARTIAL = "partial"

STATUS_LOST = "lost"

STATUS_NOT_COVERED = "not covered"

_IUPAC = {
    frozenset("A"): "A", frozenset("C"): "C", frozenset("G"): "G", frozenset("T"): "T",
    frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("CG"): "S", frozenset("AT"): "W",
    frozenset("GT"): "K", frozenset("AC"): "M", frozenset("CGT"): "B", frozenset("AGT"): "D",
    frozenset("ACT"): "H", frozenset("ACG"): "V", frozenset("ACGT"): "N",
}

BASES = "ACGTN-"          # count columns: A C G T other gap

ENGINE_NAMES = {"minimap2": "minimap2", "hisat2": "HISAT2"}

_BASE_INDEX = np.full(256, 4, dtype=np.int8)

for _i, _b in enumerate("ACGT"):
    _BASE_INDEX[ord(_b)] = _i
    _BASE_INDEX[ord(_b.lower())] = _i
_BASE_INDEX[ord("U")] = 3
_BASE_INDEX[ord("u")] = 3
_BASE_INDEX[ord("-")] = 5


class MapReferenceError(RuntimeError):
    """Mapping cannot run; the message is shown to the user as is."""


def row_indices(row: str) -> np.ndarray:
    """Column index in BASES (A C G T other gap) for every character of ``row``."""
    return _BASE_INDEX[np.frombuffer(row.encode("ascii", "replace"), dtype=np.uint8)]


_CODE_BITS = {"A": 1, "C": 2, "G": 4, "T": 8}


def _code_table() -> list[str]:
    table = []
    for bits in range(64):
        if bits & 16:                                   # N among the chosen: unknown
            table.append("N")
            continue
        bases = frozenset(b for b, v in _CODE_BITS.items() if bits & v)
        if not bases:
            table.append("" if bits & 32 else "N")      # only the gap: position deleted
        else:
            table.append(_IUPAC[bases])
    return table


_CODES = _code_table()


def consensus_calls(counts: np.ndarray, threshold: float = 0.0) -> list[str]:
    """Consensus character per reference position ('' = deleted, None-like '?' =
    no coverage).

    ``threshold`` 0: the most common state (ties give an IUPAC code). Otherwise
    the fewest states that together reach ``threshold`` of the depth, as an
    IUPAC code (Geneious style). A gap wins only on its own."""
    depth = counts.sum(axis=1)
    if threshold <= 0:
        top = counts.max(axis=1, keepdims=True)
        chosen = (counts == top) & (counts > 0)
    else:
        order = np.argsort(-counts, axis=1, kind="stable")
        ranked = np.take_along_axis(counts, order, axis=1)
        cum = np.cumsum(ranked, axis=1)
        need = (cum < (threshold * depth)[:, None] - 1e-9).sum(axis=1) + 1
        rank = np.argsort(order, axis=1)
        chosen = (rank < need[:, None]) & (counts > 0)
    weights = np.array([1, 2, 4, 8, 16, 32])
    bits = (chosen * weights).sum(axis=1)
    calls = [_CODES[b] for b in bits.tolist()]
    for i in np.flatnonzero(depth == 0).tolist():
        calls[i] = "?"
    return calls


def methylation_context(reference: str, pos: int) -> str:
    """'CG', 'CHG' or '' for the cytosine context at ``pos`` (either strand)."""
    ref = reference
    b = ref[pos] if 0 <= pos < len(ref) else ""
    if b == "C":
        if ref[pos + 1:pos + 2] == "G":
            return "CG"
        if ref[pos + 2:pos + 3] == "G":
            return "CHG"
    elif b == "G":
        if pos >= 1 and ref[pos - 1] == "C":
            return "CG"
        if pos >= 2 and ref[pos - 2] == "C":
            return "CHG"
    return ""


def rle(values: np.ndarray) -> list[list[int]]:
    """[[value, run], …] for integer arrays (coverage in the .rvmap file)."""
    v = np.asarray(values)
    if v.size == 0:
        return []
    change = np.flatnonzero(np.diff(v)) + 1
    starts = np.concatenate(([0], change))
    runs = np.diff(np.concatenate((starts, [v.size])))
    return [[int(v[s]), int(r)] for s, r in zip(starts.tolist(), runs.tolist())]


def unrle(pairs: list) -> np.ndarray:
    if not pairs:
        return np.zeros(0, dtype=np.int64)
    vals = np.array([p[0] for p in pairs], dtype=np.float64)
    runs = np.array([p[1] for p in pairs], dtype=np.int64)
    return np.repeat(vals, runs)


def is_rvmap_file(path: Path) -> bool:
    return Path(path).suffix.lower() == RVMAP_SUFFIX


def load_rvmap(path: Path) -> dict:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("format") != RVMAP_FORMAT:
        raise MapReferenceError(f"{Path(path).name} is not a RepeatViewer mapping result.")
    return data

