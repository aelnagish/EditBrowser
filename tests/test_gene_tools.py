"""Outside programs: GFF shifting and BLAT output."""

from __future__ import annotations

from genomeflow.backends import gene_tools as tools


def test_parse_psl_closes_small_gaps_and_sorts():
    def row(n, strand, sizes, starts):
        return "\t".join([str(n), *"0000000", strand, "q", "100", "0", "100", "t", "1000",
                          "0", "0", str(len(sizes.split(","))), sizes, "0,", starts])

    hits = tools.parse_psl(row(50, "+", "10,10,10", "0,12,100") + "\n"
                           + row(90, "-", "30", "500") + "\n")
    assert hits[0] == (90, "-", [(500, 530)])
    assert hits[1][2] == [(0, 22), (100, 110)]
