"""Genes › Show ▾ › Worst problems first: the With problem list and › in that order."""
from __future__ import annotations

from PySide6.QtCore import QSettings

from tests.test_gene_editor import _track, browser  # noqa: F401 - the fixture
from genomebrowser.widgets import gene_review


def test_worst_problems_first_orders_the_list_and_the_stepping(qapp, browser):  # noqa: F811
    QSettings().remove(gene_review.WORST_FIRST_KEY)
    t = _track(browser)
    # t1: an mRNA without a CDS (one problem); t2 a CDS that neither starts nor stops
    browser.genes.run(lambda: t.doc.set_cds("t2", 3000, 3300), t)
    g = browser.genes
    g.review.schedule()
    g.review.finish_now()
    along = [f.tid for f in g.review.ordered()]
    assert along.index("t1") < along.index("t2")            # along the genome
    sev = {f.tid: gene_review.severity(f) for f in g.review.ordered()}
    assert sev["t2"] > sev["t1"]
    lst = g.panel.list
    lst.set_mode("check")
    lst.set_worst_first(True)
    assert gene_review.worst_first()
    worst = [f.tid for f in g.review.ordered()]
    assert worst.index("t2") < worst.index("t1")
    # › goes on in the list's order: t2's gene first, then t1's
    t.select("t2")
    assert g.step_queue(1, "check")
    assert t.primary()[1].id == "t1"
    assert not g.step_queue(1, "check")                       # no more
    lst.set_worst_first(False)
    assert not gene_review.worst_first()
    QSettings().remove(gene_review.WORST_FIRST_KEY)
