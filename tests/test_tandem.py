"""Tandem repeats: period, array, monomers, identity, higher-order units."""

import random

import numpy as np
import pytest

from genomebrowser.backends import tandem as td


def _rnd(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mut(rng, s, rate, indel=0.0):
    out = []
    for c in s:
        r = rng.random()
        if r < indel / 2:
            continue                                    # deletion
        if r < indel:
            out.append(c + rng.choice("ACGT"))          # insertion
        elif r < indel + rate:
            out.append(rng.choice([x for x in "ACGT" if x != c]))
        else:
            out.append(c)
    return "".join(out)


def _slow_edit(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def test_edit_distance_matches_the_textbook_one():
    rng = random.Random(1)
    assert td.edit_distance("", "") == 0 and td.edit_distance("ACG", "") == 3
    assert td.edit_distance("ACGT", "ACGT") == 0 and td.edit_distance("ACGT", "AGT") == 1
    for _ in range(200):
        a = _rnd(rng, rng.randint(0, 40))
        b = _mut(rng, a, 0.1, 0.1) if rng.random() < 0.7 else _rnd(rng, rng.randint(0, 40))
        assert td.edit_distance(a, b) == _slow_edit(a, b), (a, b)
    assert td.identity("ACGTACGTAC", "ACGTACGTAC") == 1.0
    assert abs(td.identity("ACGTACGTAC", "ACGTTCGTAC") - 0.9) < 1e-9
    assert td.identity("", "") == 1.0


@pytest.mark.parametrize("period,copies,div", [(170, 60, 0.03), (31, 200, 0.02),
                                               (7, 300, 0.0), (1203, 12, 0.05)])
def test_period_array_and_monomers_of_a_plain_satellite(period, copies, div):
    rng = random.Random(period)
    unit = _rnd(rng, period)
    left, right = _rnd(rng, 900), _rnd(rng, 1100)
    mons = [_mut(rng, unit, div) for _ in range(copies)]
    seq = left + "".join(mons) + right
    r = td.analyse(seq)
    assert r.period == period
    assert abs(r.array_start - len(left)) <= period and \
        abs(r.array_end - (len(left) + period * copies)) <= period
    assert abs(r.copies - copies) <= 2
    lens = [e - s for s, e in r.monomers()]
    assert lens.count(period) >= 0.9 * len(lens)
    # the consensus is the unit, up to where the array was cut
    doubled = unit + unit
    rot = doubled.find(r.consensus[:12])
    assert rot >= 0 and td.identity(r.consensus, doubled[rot:rot + period]) > 0.97
    assert abs(float(np.mean(r.identity)) - (1 - div)) < 0.03
    assert r.hor is None


def test_indels_shift_one_monomer_not_the_rest():
    rng = random.Random(5)
    unit = _rnd(rng, 120)
    mons = [_mut(rng, unit, 0.02, 0.01) for _ in range(80)]
    seq = _rnd(rng, 500) + "".join(mons) + _rnd(rng, 500)
    r = td.analyse(seq)
    assert r.period == 120 and abs(r.copies - 80) <= 2
    # every monomer still starts at the same place of the unit: identity stays high
    assert float(np.min(r.identity[1:-1])) > 0.85 and float(np.mean(r.identity)) > 0.93


def test_a_higher_order_repeat_is_found_with_its_monomer():
    rng = random.Random(8)
    base = _rnd(rng, 150)
    kinds = [_mut(rng, base, 0.18) for _ in range(4)]       # four monomer types
    seq = _rnd(rng, 700)
    for _ in range(40):                                      # the unit of four, forty times
        seq += "".join(_mut(rng, k, 0.01) for k in kinds)
    seq += _rnd(rng, 700)
    r = td.analyse(seq)
    assert r.period == 150 and abs(r.copies - 160) <= 3
    assert r.hor == 4
    assert r.lag_identity[4] > r.lag_identity[1] + 0.1 and r.lag_identity[8] > 0.95
    # one type only: no higher-order unit
    plain = _rnd(rng, 300) + "".join(_mut(rng, base, 0.05) for _ in range(100)) + _rnd(rng, 300)
    assert td.analyse(plain).hor is None


def test_no_repeat_too_long_and_too_few_copies_say_so():
    rng = random.Random(2)
    with pytest.raises(td.TandemError) as e:
        td.analyse(_rnd(rng, 5000))
    assert "No tandem repeat" in str(e.value)
    with pytest.raises(td.TandemError) as e:
        td.analyse("ACGT")
    assert "too short" in str(e.value)
    with pytest.raises(td.TandemError) as e:
        td.analyse("A" * (td.MAX_REGION + 1))
    assert "longest analysed" in str(e.value)
    unit = _rnd(rng, 400)
    with pytest.raises(td.TandemError) as e:
        td.analyse(_rnd(rng, 3000) + unit * 2 + _rnd(rng, 3000), period=400)
    assert "fewer than" in str(e.value)


def test_monomers_as_bed():
    rng = random.Random(3)
    unit = _rnd(rng, 50)
    r = td.analyse(_rnd(rng, 200) + unit * 20 + _rnd(rng, 200))
    lines = td.monomers_as_bed(r, "chr9", 1000).splitlines()
    first = lines[0].split("\t")
    assert len(lines) == r.copies and first[0] == "chr9" and first[3] == "monomer_1"
    assert int(first[1]) == 1000 + r.bounds[0] and int(first[2]) - int(first[1]) == 50
    assert first[4] == "1000"


def test_a_diverged_stretch_stays_in_the_array_and_shows_as_lower_identity():
    rng = random.Random(8)
    base = _rnd(rng, 150)
    kinds = [_mut(rng, base, 0.18) for _ in range(4)]
    seq = _rnd(rng, 700)
    for _ in range(40):
        seq += "".join(_mut(rng, k, 0.01) for k in kinds)
    seq += _rnd(rng, 700)
    seq = seq[:12000] + _mut(random.Random(4), seq[12000:14000], 0.12) + seq[14000:]
    r = td.analyse(seq)
    assert r.period == 150 and r.hor == 4 and abs(r.copies - 160) <= 4
    assert float(r.identity[77:87].mean()) < float(r.identity[:60].mean()) - 0.05


def test_random_sequence_is_never_called_a_repeat():
    for seed in range(25):
        with pytest.raises(td.TandemError):
            td.analyse(_rnd(random.Random(seed), 12000))
