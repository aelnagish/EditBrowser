"""Base modifications on a read, from the MM and ML tags of a modBAM (Dorado,
Guppy, Remora…): which bases of the read are called, and how likely each is
modified.

``MM`` lists, for each kind of modification, how many of the read's unmodified
bases to skip before the next call: ``C+m?,5,12,0;`` says the 6th C, then the 13th
after it, then the very next one. It counts along the read **as it was
sequenced**, while a read mapped to the reverse strand is stored reverse
complemented: there the count runs from the stored sequence's far end, over the
complement base. ``ML`` holds one probability (0-255) per call, in the order of
MM; an entry that names two modifications (``C+mh``) has two values per call.

No Qt and no pysam here: the tags and the stored sequence are all that is needed,
so the compiled reader's records and pysam's work alike.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

_COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A", "N": "N"}
MOD_COLORS = {"m": "#c0392b", "h": "#8e44ad", "a": "#d98200", "f": "#1b9e9e",
              "c": "#3a9a5c"}
OTHER_COLOR = "#555b64"
UNMODIFIED_COLOR = "#2e6fb7"


@dataclass(frozen=True)
class ModCalls:
    """The calls of one modification on one read."""

    base: str                 # the unmodified base, as sequenced (C for 5mC)
    strand: str               # "+" or "-" (the strand the modification is on)
    code: str                 # "m", "h", "a"… or a ChEBI number
    explicit: bool            # True: bases not listed were not looked at ("?")
    qpos: np.ndarray          # index in the stored sequence, ascending
    prob: np.ndarray          # 0-255, same order


def parse(mm: str, ml, seq: str, is_reverse: bool) -> list[ModCalls]:
    """The modification calls of a read. ``seq`` is the sequence as stored in the
    BAM (reverse complemented when ``is_reverse``). A tag that does not fit the
    sequence gives no calls for that entry rather than wrong ones."""
    if not mm or not seq:
        return []
    ml = np.asarray(ml if ml is not None else [], dtype=np.int64)
    stored = np.frombuffer(seq.upper().encode("ascii", "replace"), dtype=np.uint8)
    n = len(stored)
    out: list[ModCalls] = []
    at = 0                                         # next unread value of ML
    for entry in mm.strip().split(";"):
        entry = entry.strip()
        if not entry:
            continue
        head, _, rest = entry.partition(",")
        if len(head) < 3 or head[1] not in "+-":
            continue
        base, strand, codes = head[0].upper(), head[1], head[2:]
        explicit = codes.endswith("?")
        codes = codes.rstrip("?.")
        names = [codes] if codes.isdigit() else list(codes)
        if not names:
            continue
        try:
            skips = np.array([int(x) for x in rest.split(",") if x != ""], dtype=np.int64)
        except ValueError:
            continue
        k = len(skips)
        probs = ml[at:at + k * len(names)]
        at += k * len(names)
        if k == 0:
            continue
        # where the base lies along the read as sequenced
        if is_reverse:
            want = _COMP.get(base, "N")
            where = np.arange(n - 1, -1, -1) if want == "N" else \
                np.flatnonzero(stored == ord(want))[::-1]
        else:
            where = np.arange(n) if base == "N" else np.flatnonzero(stored == ord(base))
        nth = np.cumsum(skips + 1) - 1             # the call is on this occurrence
        if (skips < 0).any() or nth[-1] >= len(where):
            continue                               # the tag does not fit this sequence
        qpos = where[nth]
        order = np.argsort(qpos, kind="stable")
        for j, name in enumerate(names):
            p = probs[j::len(names)] if len(probs) == k * len(names) else \
                np.full(k, 255, dtype=np.int64)    # no ML: called, no probability
            out.append(ModCalls(base, strand, name, explicit, qpos[order].astype(np.int64),
                                np.asarray(p)[order].astype(np.int64)))
    return out


def to_reference(qpos: np.ndarray, blocks) -> tuple[np.ndarray, np.ndarray]:
    """(reference positions, kept) of read positions, through the read's aligned
    blocks (reference start, reference end, read offset). ``kept`` is the mask of
    the positions that lie in a block: bases in an insertion or a clipped end have
    no place on the reference."""
    ref = np.full(len(qpos), -1, dtype=np.int64)
    for rs, re_, q0 in blocks:
        inside = (qpos >= q0) & (qpos < q0 + (re_ - rs))
        ref[inside] = rs + (qpos[inside] - q0)
    kept = ref >= 0
    return ref[kept], kept


def read_tags(seg) -> tuple[str, object]:
    """(MM, ML) of a record (pysam's or the compiled reader's); ("", None) without
    them. The older tag names Mm / Ml are read too."""
    for mm_name, ml_name in (("MM", "ML"), ("Mm", "Ml")):
        try:
            if seg.has_tag(mm_name):
                mm = seg.get_tag(mm_name)
                ml = seg.get_tag(ml_name) if seg.has_tag(ml_name) else None
                return str(mm), ml
        except (KeyError, ValueError, AttributeError):
            continue
    return "", None


def hard_clipped(cigartuples) -> bool:
    """True when the stored sequence lacks bases of the read (hard clips): MM counts
    along the whole read, so its calls cannot be placed."""
    return any(op == 5 for op, _n in (cigartuples or ()))


def read_marks(seg, blocks) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str]] | None:
    """A read's calls on the reference: (positions, index into the list of codes,
    probability 0-255, codes), in order of position. None when the read has no
    usable MM tag."""
    mm, ml = read_tags(seg)
    if not mm or hard_clipped(getattr(seg, "cigartuples", None)):
        return None
    calls = parse(mm, ml, seg.query_sequence or "", bool(seg.is_reverse))
    if not calls:
        return None
    codes: list[str] = []
    pos_all, code_all, prob_all = [], [], []
    for c in calls:
        ref, kept = to_reference(c.qpos, blocks)
        if not len(ref):
            continue
        if c.code not in codes:
            codes.append(c.code)
        pos_all.append(ref)
        code_all.append(np.full(len(ref), codes.index(c.code), dtype=np.int64))
        prob_all.append(c.prob[kept])
    if not pos_all:
        return None
    pos = np.concatenate(pos_all)
    order = np.argsort(pos, kind="stable")
    return pos[order], np.concatenate(code_all)[order], np.concatenate(prob_all)[order], codes
