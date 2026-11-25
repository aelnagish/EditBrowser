"""Sequence search: checked against a slow, obviously right search."""

import random

import pytest

from genomebrowser.backends import seq_search as ss


def _slow(seq, query, mismatches, both=True, start=0, end=None):
    end = len(seq) if end is None else end
    m = len(query)
    out = []
    pats = [("+", query)]
    rc = ss.reverse_complement(query)
    if both and rc != query:
        pats.append(("-", rc))
    for i in range(start, end - m + 1):
        for strand, pat in pats:
            miss = 0
            for j, q in enumerate(pat):
                s = seq[i + j]
                sb = 0 if s == "N" else ss.IUPAC_BITS.get(s, 0)
                if not (sb & ss.IUPAC_BITS[q]):
                    miss += 1
            if miss <= mismatches:
                out.append(ss.Hit(i, i + m, strand, miss))
    return sorted(out, key=lambda h: (h.start, h.strand))


def test_clean_query_accepts_fasta_blanks_numbers_and_rna():
    assert ss.clean_query(">primer 1\nacg tu\n 12 ryn\n") == "ACGTTRYN"
    for bad, word in (("", "Type the bases"), ("ACGJ", "Not a DNA base"),
                      ("ACG", "at least"), ("NNNNNN", "N only")):
        with pytest.raises(ss.QueryError) as e:
            ss.clean_query(bad)
        assert word in str(e.value)
    with pytest.raises(ss.QueryError):
        ss.clean_query("A" * (ss.MAX_QUERY + 1))


def test_reverse_complement_with_iupac():
    assert ss.reverse_complement("AACG") == "CGTT"
    assert ss.reverse_complement("ARYN") == "NRYT"
    assert ss.reverse_complement(ss.reverse_complement("ACGTRYSWKMBDHVN")) == \
        "ACGTRYSWKMBDHVN"


def test_exact_hits_on_both_strands_and_overlapping():
    seq = "TTACGTACGTAAGGCCAATTCC"
    hits, cut = ss.find_all(seq, "ACGT")
    # ACGT is its own reverse complement: one strand only, overlaps kept
    assert [(h.start, h.strand) for h in hits] == [(2, "+"), (6, "+")] and not cut
    hits, _ = ss.find_all(seq, "GGCC")                 # palindrome
    assert [(h.start, h.end, h.strand) for h in hits] == [(12, 16, "+")]
    hits, _ = ss.find_all(seq, "GGAA")                 # only its reverse complement is there
    assert [(h.start, h.strand) for h in hits] == [(18, "-")]
    assert seq[18:22] == ss.reverse_complement("GGAA")
    hits, _ = ss.find_all("AAAAAA", "AAAA")
    assert [h.start for h in hits] == [0, 1, 2]


@pytest.mark.parametrize("seed", range(6))
def test_matches_the_slow_search(seed, monkeypatch):
    rng = random.Random(seed)
    monkeypatch.setattr(ss, "CHUNK", 257)              # many pieces, hits across the joins
    seq = "".join(rng.choice("ACGT") for _ in range(3000))
    seq = seq[:700] + "N" * 40 + seq[740:1500] + "R" + seq[1501:]
    for _ in range(12):
        m = rng.randint(4, 14)
        i = rng.randrange(0, len(seq) - m)
        query = list(seq[i:i + m].replace("N", "A").replace("R", "A"))
        for _k in range(rng.randint(0, 2)):            # a few IUPAC codes in the query
            query[rng.randrange(m)] = rng.choice("RYSWKMBDHVN")
        query = "".join(query)
        if all(c == "N" for c in query):
            continue
        k = rng.randint(0, 3)
        k = min(k, ss.max_mismatches(query))
        got, cut = ss.find_all(seq, query, mismatches=k, limit=10**6)
        assert not cut
        assert got == _slow(seq, query, k), (query, k)
        got, _ = ss.find_all(seq, query, mismatches=k, both_strands=False, limit=10**6,
                             start=300, end=2500)
        assert got == _slow(seq, query, k, both=False, start=300, end=2500)


def test_a_run_of_n_in_the_sequence_is_never_a_hit():
    seq = "ACGT" + "N" * 50 + "ACGT"
    hits, _ = ss.find_all(seq, "NNACGT", mismatches=1)
    assert all(not set(seq[h.start:h.end]) <= {"N"} for h in hits)
    hits, _ = ss.find_all(seq, "RRRRRR", mismatches=2)
    assert hits == []


def test_mismatches_are_capped_to_what_means_something():
    assert ss.max_mismatches("ACGTAC") == 2 and ss.max_mismatches("ACNNNN") == 0
    seq = "".join(random.Random(1).choice("ACGT") for _ in range(2000))
    hits, _ = ss.find_all(seq, "ACGTAC", mismatches=99, limit=10**6)
    assert hits == _slow(seq, "ACGTAC", 2)


def test_limit_and_cancel_report_truncation():
    seq = "ACGT" * 500
    hits, cut = ss.find_all(seq, "ACGT", limit=7)
    assert len(hits) == 7 and cut and [h.start for h in hits] == list(range(0, 28, 4))
    hits, cut = ss.find_all(seq, "ACGY", limit=7)       # the numpy way
    assert len(hits) == 7 and cut and hits[0].start == 0
    hits, cut = ss.find_all(seq, "ACGY", cancel=lambda: True)
    assert hits == [] and cut


def test_progress_reaches_the_end(monkeypatch):
    monkeypatch.setattr(ss, "CHUNK", 100)
    seen = []
    ss.find_all("ACGT" * 100, "ACGN", progress=lambda d, t: seen.append((d, t)))
    assert seen[-1] == (400, 400) and len(seen) == 4


def test_bed_text():
    hits = [ss.Hit(10, 16, "+", 0), ss.Hit(30, 36, "-", 2)]
    assert ss.hits_as_bed(hits, "chr1", "ACGTAC", "my primer") == (
        "chr1\t10\t16\tmy_primer\t1000\t+\nchr1\t30\t36\tmy_primer\t667\t-\n")
