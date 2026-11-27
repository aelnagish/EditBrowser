"""Dot plot counts: checked against the definition, word by word."""

import random

import numpy as np
import pytest

from genomebrowser.backends import dotplot as dp
from genomebrowser.backends.seq_search import reverse_complement


def _slow(a, b, word, size, rev=False):
    na, nb = len(a) - word + 1, len(b) - word + 1
    img = np.zeros((size, size))
    for y in range(nb):
        wy = b[y:y + word]
        if set(wy) - set("ACGT"):
            continue
        if rev:
            wy = reverse_complement(wy)
        for x in range(na):
            if a[x:x + word] == wy:
                img[min(y * size // nb, size - 1), min(x * size // na, size - 1)] += 1
    return img


@pytest.mark.parametrize("seed", range(5))
def test_counts_match_the_definition(seed, monkeypatch):
    rng = random.Random(seed)
    monkeypatch.setattr(dp, "DENSE_FROM", rng.choice([3, 5, 17]))   # both ways of counting
    unit = "".join(rng.choice("ACGT") for _ in range(rng.randint(7, 15)))
    a = ("".join(rng.choice("ACGT") for _ in range(120)) + unit * rng.randint(4, 12)
         + "NNNN" + reverse_complement(unit) * 3
         + "".join(rng.choice("ACGT") for _ in range(80)))
    b = "".join(rng.choice("ACGT") for _ in range(60)) + unit * 5 + a[30:90]
    for word in (4, 6, 9):
        for size in (len(a) - word + 1, 37):
            fwd, rev = dp.dot_counts(a, word=word, size=size)
            assert np.array_equal(fwd, _slow(a, a, word, size))
            assert np.array_equal(rev, _slow(a, a, word, size, rev=True))
        fwd, rev = dp.dot_counts(a, b, word=word, size=41)
        assert np.array_equal(fwd, _slow(a, b, word, 41))
        assert np.array_equal(rev, _slow(a, b, word, 41, rev=True))


def test_self_plot_has_the_main_diagonal_and_is_symmetric():
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(4000))
    fwd, rev = dp.dot_counts(seq, word=12, size=200)
    assert (np.diag(fwd) > 0).all() and np.array_equal(fwd, fwd.T)
    assert rev is not None and rev.sum() <= 40           # only words that are their own reverse complement
    fwd, rev = dp.dot_counts(seq, word=12, size=200, both_strands=False)
    assert rev is None


def test_a_tandem_array_is_a_ladder_and_an_inverted_repeat_runs_the_other_way():
    rng = random.Random(7)
    def rnd(n):
        return "".join(rng.choice("ACGT") for _ in range(n))
    unit = rnd(100)
    seq = rnd(1000) + unit * 10 + rnd(1000)             # array at 1000..2000, of 3000
    size = 300                                          # 10 bases a cell
    fwd, _ = dp.dot_counts(seq, word=12, size=size)
    # one monomer to the side of the diagonal, inside the array: a parallel line
    off = [fwd[y, y + 10] for y in range(105, 185)]
    assert min(off) > 0
    assert fwd[50, 60] == 0 and fwd[250, 260] == 0      # none outside the array
    arm = rnd(300)
    seq = rnd(500) + arm + rnd(400) + reverse_complement(arm) + rnd(500)
    fwd, rev = dp.dot_counts(seq, word=12, size=200)    # 10 bases a cell
    # the arm at 500..800 pairs with its copy at 1200..1500, read backwards
    assert rev[149, 50] > 0 and rev[121, 78] > 0 and rev[50, 149] > 0
    assert fwd[149, 50] == 0


def test_unknown_bases_and_short_input():
    assert dp.dot_counts("ACG", word=8, size=10)[0].sum() == 0
    fwd, _ = dp.dot_counts("N" * 200, word=8, size=20)
    assert fwd.sum() == 0
    with pytest.raises(ValueError):
        dp.dot_counts("ACGT" * 20, word=40)
    codes, pos = dp.word_codes("ACGTNACGT", 4)
    assert pos.tolist() == [0, 5] and codes[0] == codes[1]


def test_suggested_word_grows_with_the_region():
    assert dp.suggested_word(0) == 8 and dp.suggested_word(2_000) == 8
    assert dp.suggested_word(100_000) == 12
    assert dp.suggested_word(1_000_000) == 15 and dp.suggested_word(10**9) == 16
