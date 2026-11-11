"""Click details card and hover card share the figure-1 rounded white style."""

from PySide6.QtCore import QPoint, QPointF
from PySide6.QtWidgets import QLabel

from genomeflow.widgets.track_item_popup import HoverCard
from tests.test_genome_tracks_view import _open_bam, _snp_bam


def test_hover_card_uses_key_value_layout(qapp):
    tip = HoverCard(
        [("Read", "read-name"),
         ("Position", "chr1:100–250 (-)"),
         ("MAPQ", "60"),
         ("Identity", "100.0%")],
        track_name="sample.bam",
        footer="Click for details")
    tip.show_at(QPoint(40, 40))
    qapp.processEvents()
    assert tip.objectName() == "trackHoverCard"
    assert tip.findChild(QLabel, "title").text() == "read-name"
    assert tip.findChild(QLabel, "sub").text()
    assert tip.findChild(QLabel, "footer").text() == "Click for details"
    tip.close()


def test_track_hover_card_for_label(qapp, tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2500 + "\n")
    _session, panel = _open_bam(qapp, fa, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    c.viewport().grab()
    top, _h = c._extra_spans[0]
    label = c.track_hover_card(QPointF(c.label_w / 2, top + 8))
    assert label is not None
    assert label["rows"][0] == ("Track", c.tracks[0].name)
    assert label["rows"][1][0] == "Path"
    c._show_track_hover(c.viewport().mapToGlobal(QPoint(80, 80)), label)
    qapp.processEvents()
    assert c._hover_card is not None
    assert c._hover_card.parent() is c.viewport()
    assert c._hover_card.findChild(QLabel, "title").text() == c.tracks[0].name
    # scroll / pan must dismiss the card (it must not stay pinned over the view)
    c._on_hscroll(c.horizontalScrollBar().value() + 1)
    assert c._hover_card is None
    panel.close()
