"""MM / ML tags: checked against htslib (through pysam) on made-up reads."""

import random

import numpy as np
import pytest

from genomebrowser.backends import modbases as mb

pysam = pytest.importorskip("pysam")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _revcomp(s):
    return "".join(COMP[c] for c in reversed(s))


def _make_read(rng, reverse, two_codes=False, explicit=True, with_a=True):
    """A read with MM/ML written from calls chosen on the read as sequenced."""
    original = "".join(rng.choice("ACGT") for _ in range(rng.randint(60, 400)))
    entries, ml, truth = [], [], {}
    plans = [("C", "mh" if two_codes else "m")]
    if with_a:
        plans.append(("A", "a"))
    for base, codes in plans:
        occ = [i for i, b in enumerate(original) if b == base]
        if len(occ) < 3:
            continue
        chosen = sorted(rng.sample(range(len(occ)), rng.randint(1, min(25, len(occ)))))
        skips, prev = [], -1
        for k in chosen:
            skips.append(k - prev - 1)
            prev = k
        flag = "?" if explicit else ""
        entries.append(f"{base}+{codes}{flag}," + ",".join(map(str, skips)))
        for k in chosen:
            for code in codes:
                p = rng.randint(0, 255)
                ml.append(p)
                truth.setdefault((base, code), []).append((occ[k], p))
    stored = _revcomp(original) if reverse else original
    seg = pysam.AlignedSegment()
    seg.query_name = "r"
    seg.query_sequence = stored
    seg.flag = 16 if reverse else 0
    seg.reference_id = 0
    seg.reference_start = 100
    seg.cigartuples = [(0, len(stored))]
    seg.set_tag("MM", ";".join(entries) + ";", "Z")
    seg.set_tag("ML", ml)
    n = len(original)
    # the calls in the stored sequence's coordinates
    want = {key: sorted(((n - 1 - i) if reverse else i, p) for i, p in v)
            for key, v in truth.items()}
    return seg, stored, want


@pytest.mark.parametrize("seed", range(8))
def test_parse_matches_what_was_written_and_htslib(seed):
    rng = random.Random(seed)
    for _ in range(25):
        reverse = rng.random() < 0.5
        seg, stored, want = _make_read(rng, reverse, two_codes=rng.random() < 0.4,
                                       explicit=rng.random() < 0.7)
        mm, ml = mb.read_tags(seg)
        got = {(c.base, c.code): list(zip(c.qpos.tolist(), c.prob.tolist()))
               for c in mb.parse(mm, ml, stored, reverse)}
        assert got == want
        # htslib's own reading of the same tags
        theirs = {}
        for (base, _strand, code), calls in seg.modified_bases.items():
            theirs[(base, code if isinstance(code, str) else str(code))] = sorted(calls)
        assert got == theirs
        for c in mb.parse(mm, ml, stored, reverse):
            # every call sits on the base it names (its complement when reversed)
            letters = {stored[i] for i in c.qpos.tolist()}
            assert letters == {COMP[c.base] if reverse else c.base}


def test_tags_that_do_not_fit_give_no_calls_not_wrong_ones():
    seq = "ACGTCCGA"                       # three C
    assert mb.parse("C+m?,0,0,0,0;", [1, 2, 3, 4], seq, False) == []      # a fourth C
    assert mb.parse("", [], seq, False) == [] and mb.parse("C+m,0;", [9], "", False) == []
    assert mb.parse("garbage", [], seq, False) == []
    assert mb.parse("C+m,x,1;", [1, 2], seq, False) == []
    ok = mb.parse("C+m,1;", [200], seq, False)
    assert ok[0].qpos.tolist() == [4] and ok[0].prob.tolist() == [200] and not ok[0].explicit
    # no ML at all: the calls stand, with no probability to shade them by
    bare = mb.parse("C+m?,0,1;", None, seq, False)
    assert bare[0].qpos.tolist() == [1, 5] and bare[0].prob.tolist() == [255, 255]
    assert bare[0].explicit
    # a ChEBI number as the code, and N as "any base"
    num = mb.parse("N+17802,2;", [77], seq, False)
    assert num[0].code == "17802" and num[0].qpos.tolist() == [2]


def test_read_positions_to_the_reference_through_the_blocks():
    # 10 soft-clipped bases, 20 aligned at 1000, an insertion of 5, 15 aligned after a
    # deletion of 7
    blocks = [(1000, 1020, 10), (1027, 1042, 35)]
    q = np.array([0, 9, 10, 29, 30, 34, 35, 49, 50])
    ref, kept = mb.to_reference(q, blocks)
    assert kept.tolist() == [False, False, True, True, False, False, True, True, False]
    assert ref.tolist() == [1000, 1019, 1027, 1041]


def test_marks_of_a_read_on_the_reference_and_hard_clips():
    rng = random.Random(3)
    seg, stored, want = _make_read(rng, True, two_codes=True)
    blocks = [(100, 100 + len(stored), 0)]
    pos, code, prob, codes = mb.read_marks(seg, blocks)
    assert (np.diff(pos) >= 0).all() and set(codes) >= {"m", "h"}
    m = codes.index("m")
    assert sorted(zip((pos[code == m] - 100).tolist(), prob[code == m].tolist())) == \
        want[("C", "m")]
    seg.cigartuples = [(5, 12), (0, len(stored))]            # hard clipped
    assert mb.hard_clipped(seg.cigartuples) and mb.read_marks(seg, blocks) is None
    plain = pysam.AlignedSegment()
    plain.query_sequence = "ACGT"
    plain.cigartuples = [(0, 4)]
    assert mb.read_marks(plain, [(0, 4, 0)]) is None
