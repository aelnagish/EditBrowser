"""Browsing stays smooth with an online genome or track once its genes are edited or
its features are denoted as TEs (qian 2026-12-15): nothing reads every sequence of an
online track, the gene checks never wait for the web and pause while the view
moves, and GENCODE bigGenePred genes do not share their transcript's ID."""

from __future__ import annotations

import time

import pytest

from tests.test_gene_editor import browser  # noqa: F401 - fixture

from editbrowser.backends import bigbed
from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import te_classes as tc
from editbrowser.backends import web_genome as wg
from editbrowser.widgets import gene_review

_FIELDS = ["chrom", "chromStart", "chromEnd", "name", "score", "strand", "thickStart",
           "thickEnd", "reserved", "blockCount", "blockSizes", "chromStarts", "name2",
           "cdsStartStat", "cdsEndStat", "exonFrames", "type", "geneName", "geneName2",
           "geneType"]


def _row(tx, start, end, gene_name, gene_name2, name2=None):
    return ["chr17", str(start), str(end), tx, "0", "+", str(start), str(start), "0", "1",
            f"{end - start},", "0,", name2 or tx, "none", "none", "-1,", "", gene_name,
            gene_name2, ""]


def test_knowngene_isoforms_share_a_gene_whose_id_is_not_a_transcript():
    # UCSC knownGene: name2 is the transcript again, geneName the symbol,
    # geneName2 a protein accession
    rows = [_row("ENST01.1", 100, 900, "SLC47A1", "J3KRZ3"),
            _row("ENST02.1", 150, 800, "SLC47A1", "Q86VL8"),
            _row("ENST03.1", 5000, 6000, "", "")]
    out = bigbed.genepred_features(rows, _FIELDS, {})
    genes = [f for f in out if f.feature_type == "gene"]
    assert [(g.attributes["ID"], g.attributes["Name"]) for g in genes] == [
        ("SLC47A1", "SLC47A1"), ("ENST03.1_gene", "ENST03.1")]
    ids = [f.attributes["ID"] for f in out if "ID" in f.attributes]
    assert len(ids) == len(set(ids)) == 5


def test_mane_gene_is_named_by_its_symbol_with_the_ensembl_gene_id():
    rows = [_row("ENST09.4", 100, 900, "ENSG00000268320.4", "SCGB1C2")]
    genes = [f for f in bigbed.genepred_features(rows, _FIELDS, {})
             if f.feature_type == "gene"]
    assert [(g.attributes["ID"], g.attributes["Name"]) for g in genes] == [
        ("ENSG00000268320.4", "SCGB1C2")]


def test_te_key_counts_only_the_sequences_already_read():
    read = []

    def load(name):
        read.append(name)
        return gt.ChromIndex([gt.TrackItem(0, 10, strand="+", name="Gypsy", kind="LTR/Gypsy")])

    class T:
        format = "annotation"

    t = T()
    t._chroms = bigbed.LazyChroms(["a", "b", "c"], load)
    assert tc.te_kind_counts(t) == {} and read == []
    t._chroms["b"]                      # the sequence in view is read
    counts = tc.te_kind_counts(t)
    assert read == ["b"] and sum(counts.values()) == 1


def test_gene_checks_never_ask_the_web_for_bases(qapp, browser):  # noqa: F811
    review = browser.genes.review
    review.finish_now()
    m = browser.canvas.model
    asked = []
    ref = str(m.reference)
    m.reference = wg.PartRef("N" * len(ref), known=(), want=lambda a, b: asked.append((a, b)))
    t = browser.genes.track()
    g = next(iter(t.doc.genes.values()))
    review.check_gene(t, g, None, [])
    assert asked == []
    assert g.id in review._no_bases.get(g.seqid, set())
    # the bases come: that gene is checked again, with them
    m.reference = wg.PartRef(ref, known=range(0, len(ref) // wg.PART_BLOCK + 1))
    review._todo = []
    review.bases_came([(0, len(ref))])
    assert g.id in review._todo and not review._no_bases[g.seqid]


def test_gene_checks_wait_while_the_view_moves(qapp, browser):  # noqa: F811
    review = browser.genes.review
    review._todo = list(browser.genes.track().doc.genes)
    review._watch_view()
    browser.canvas.viewChanged.emit()
    left = len(review._todo)
    review._tick()
    assert len(review._todo) == left          # paused: the user is browsing
    review._moved = time.perf_counter() - gene_review.QUIET_S - 0.1
    review._tick()
    assert len(review._todo) < left
