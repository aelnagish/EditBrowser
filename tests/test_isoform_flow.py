"""The StringTie-style isoform assembly (backends/isoform_flow.py)."""

import random
from types import SimpleNamespace

import numpy as np

from genomebrowser.backends import isoform_flow as fl


def _simulate(isoforms, length=3000, read_len=150, seed=0, pre=0.0):
    """Reads drawn evenly along each isoform: (depth per base, junction counts,
    spliced read chains)."""
    rnd = random.Random(seed)
    cov = np.zeros(length)
    junctions: dict = {}
    chains = []
    for exons, n in isoforms:
        size = sum(b - a for a, b in exons)
        for _ in range(n):
            p = rnd.randrange(0, size - read_len)
            blocks, rem = [], read_len
            for a, b in exons:
                if p >= b - a:
                    p -= b - a
                    continue
                take = min(b - a - p, rem)
                blocks.append((a + p, a + p + take))
                rem -= take
                p = 0
                if not rem:
                    break
            for a, b in blocks:
                cov[a:b] += 1
            js = [(x[1], y[0]) for x, y in zip(blocks, blocks[1:])]
            for j in js:
                junctions[j] = junctions.get(j, 0) + 1
            if js:
                chains.append(fl.read_chain(blocks[0][0], blocks[-1][1], js))
    cov += pre
    return cov, junctions, chains


GENE = SimpleNamespace(start=0, end=3000)
E1, E2, E3, E4 = (0, 500), (700, 1200), (1500, 2000), (2300, 3000)


def test_two_isoforms_get_their_reads_once():
    full = ([E1, E2, E3, E4], 8000)
    skip = ([E1, E3, E4], 2400)
    cov, junctions, chains = _simulate([full, skip])
    found = fl.flow_isoforms(GENE, junctions, cov, 0, chains)
    assert [x["introns"] for x in found] == [((500, 700), (1200, 1500), (2000, 2300)),
                                             ((500, 1500), (2000, 2300))]
    assert abs(sum(x["share"] for x in found) - 1) < 1e-9
    assert found[0]["reads"] > 2 * found[1]["reads"]


def test_a_little_intron_depth_is_no_isoform_but_a_real_retention_is():
    full = ([E1, E2, E3, E4], 8000)
    cov, junctions, chains = _simulate([full], pre=12)            # pre-mRNA
    found = fl.flow_isoforms(GENE, junctions, cov, 0, chains)
    assert len(found) == 1
    kept = ([(0, 1200), E3, E4], 3000)                             # intron 1 kept
    cov, junctions, chains = _simulate([full, kept])
    found = fl.flow_isoforms(GENE, junctions, cov, 0, chains)
    assert ((1200, 1500), (2000, 2300)) in [x["introns"] for x in found]


def test_long_reads_keep_linked_junctions_together():
    e1, e2, e3, e4, e5 = (0, 400), (600, 900), (1100, 1300), (1500, 1900), (2100, 3000)
    p = ([e1, e2, e3, e5], 2000)
    q = ([e1, e3, e4, e5], 2000)
    cov, junctions, chains = _simulate([p, q], read_len=1500)
    want = {((400, 600), (900, 1100), (1300, 2100)), ((400, 1100), (1300, 1500), (1900, 2100))}
    assert {x["introns"] for x in fl.flow_isoforms(GENE, junctions, cov, 0, chains)} == want
    # without the links the graph alone joins them wrongly
    assert {x["introns"] for x in fl.flow_isoforms(GENE, junctions, cov, 0, ())} != want


def test_leftover_reads_through_a_spliced_intron_are_no_isoform():
    """Uneven junction counts leave reads over after the main isoform; stitched
    through an intron that nearly every read splices (22 spliced, 1 not) they are
    no isoform: their reads go back to the main one. An intron with real unspliced
    depth (well above the gene's other introns) is kept."""
    cov = np.full(3000, 20.0)
    for a, b in ((400, 500), (1000, 1100), (1500, 1600)):
        cov[a:b] = 1.0                                   # introns: 1 unspliced read
    kept = {(400, 500): 10.0, (1000, 1100): 22.0, (1500, 1600): 16.0}
    depth_at = lambda x: float(cov[x]) if 0 <= x < len(cov) else 0.0
    seg_cap = lambda a, b: float(np.percentile(cov[a:b], 5))
    seg_mean = lambda a, b: float(cov[a:b].mean())
    main = {"exons": [(0, 400), (500, 1000), (1100, 1500), (1600, 3000)],
            "introns": ((400, 500), (1000, 1100), (1500, 1600)), "reads": 10.0}
    stray = {"exons": [(0, 400), (500, 1500), (1600, 3000)],
             "introns": ((400, 500), (1500, 1600)), "reads": 6.0}
    got = fl._distinct([dict(main), dict(stray)], kept, depth_at, seg_cap, seg_mean, 3)
    assert [x["introns"] for x in got] == [main["introns"]]
    assert got[0]["reads"] == 16.0
    cov[1000:1100] = 12.0                                # now really kept by reads
    got = fl._distinct([dict(main), dict(stray)], kept, depth_at, seg_cap, seg_mean, 3)
    assert [x["introns"] for x in got] == [main["introns"], stray["introns"]]


def test_an_isoform_sharing_weaker_junctions_is_still_found():
    """BLGH_05063: a short intron (45 bp) spliced out of an exon by many reads, in
    an isoform that shares the gene's other, weaker junctions with the annotated
    one. The greedy pass uses those junctions up for the heavier isoform; the
    pass through each strong junction and the fit of all counts still find both,
    the annotated one kept as a guide."""
    a = [(0, 100), (160, 600), (660, 1500), (1560, 3000)]
    b = [(0, 100), (160, 350), (395, 600), (660, 1500), (1560, 3000)]
    r1 = [(0, 600), (660, 1500), (1560, 3000)]          # intron 1 half unspliced
    r3 = [(0, 100), (160, 600), (660, 3000)]            # … and intron 3
    chain_a = tuple((x[1], y[0]) for x, y in zip(a, a[1:]))
    chain_b = tuple((x[1], y[0]) for x, y in zip(b, b[1:]))
    for seed in range(5):
        cov = np.zeros(3000)
        junctions: dict = {}
        chains: list = []
        for k, (ex, n) in enumerate([(a, 140), (b, 260), (r1, 90), (r3, 90)]):
            c, j, ch = _simulate([(ex, n)], length=3000, seed=seed * 10 + k)
            cov += c
            chains += ch
            for key, v in j.items():
                junctions[key] = junctions.get(key, 0) + v
        found = fl.flow_isoforms(SimpleNamespace(start=0, end=3000), junctions, cov,
                                 0, chains, annotated=[chain_a])
        got = {x["introns"]: x for x in found}
        assert chain_b in got and chain_a in got, (seed, list(got))
        assert got[chain_b]["reads"] >= 5


def test_blgh_05063_counts_from_the_real_reads():
    """The junction counts and unspliced depths of BLGH_05063 in qian's BAMs: the
    45 bp intron spliced out of exon 2 (19 reads, 23 unspliced) is an isoform,
    though the gene's introns 1 and 3 keep about half their reads unspliced."""
    o = 508843
    raw = {(508912, 508957): 19, (509105, 509150): 19, (509209, 509260): 35,
           (509312, 509475): 2, (509312, 509572): 1, (509396, 509446): 1,
           (509528, 509572): 12, (509528, 509578): 4, (509710, 509764): 5,
           (509710, 509772): 1, (509766, 509818): 1, (509985, 510045): 2}
    junctions = {(a - o, b - o): n for (a, b), n in raw.items()}
    length = 510868 - o
    cov = np.full(length, 33.0)
    for (a, b), d in {(508912, 508957): 12.9, (509105, 509150): 23.3,
                      (509209, 509260): 1.0, (509528, 509572): 12.6,
                      (509710, 509764): 22.9}.items():
        cov[a - o:b - o] = d
    cov[:30] = np.linspace(3, 33, 30)
    cov[-600:] = np.linspace(33, 2, 600)
    annotated = ((69, 114), (366, 417), (685, 729))
    found = fl.flow_isoforms(SimpleNamespace(start=0, end=length), junctions, cov, 0,
                             (), annotated=[annotated])
    assert any((262, 307) in x["introns"] and (69, 114) in x["introns"] for x in found)
    assert abs(sum(x["share"] for x in found) - 1) < 1e-6


def test_an_intron_of_its_own_counts_where_the_depth_is_uneven():
    """BLGH_02158 (qian 2026-11-29): 69 reads splice a 66 bp intron inside the last
    exon, where the depth is about 200, while the introns far away carry 32-76 reads.
    One fit over the whole gene gave that isoform 0 reads; it keeps its 69."""
    full = ([E1, E2, E3, E4], 800)
    cov, junctions, chains = _simulate([full], seed=2)
    # most reads at the far end, and 60 of them splice (2600, 2666) there
    rnd = random.Random(5)
    for _ in range(700):
        p = rnd.randrange(2300, 2850)
        cov[p:p + 150] += 1
    for _ in range(60):
        p = rnd.randrange(2500, 2600)
        cov[p:2600] += 1
        cov[2666:2666 + 150 - (2600 - p)] += 1
        js = [(2600, 2666)]
        junctions[(2600, 2666)] = junctions.get((2600, 2666), 0) + 1
        chains.append(fl.read_chain(p, 2666 + 150 - (2600 - p), js))
    annotated = [((500, 700), (1200, 1500), (2000, 2300))]
    found = fl.flow_isoforms(GENE, junctions, cov, 0, chains, annotated=annotated)
    new = [x for x in found if (2600, 2666) in x["introns"]]
    assert new and new[0]["reads"] >= 60
