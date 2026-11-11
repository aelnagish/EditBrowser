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


def test_hover_flags_wrap_with_line_cap(qapp):
    """Long Flags wrap onto a few lines; the rest is cut with … (no overlap onto Mate)."""
    from PySide6.QtGui import QFont

    from genomeflow.widgets.track_item_popup import (
        HOVER_VALUE_MAX_LINES,
        HoverCard,
        limit_hover_value,
    )

    flags = ("163 (paired, proper pair, mate reverse, second in pair, "
             "secondary, QC fail, duplicate, supplementary)")
    limited = limit_hover_value(flags, max_width=200, font=QFont())
    assert limited.count("\n") + 1 <= HOVER_VALUE_MAX_LINES
    assert limited.endswith("…")
    assert "supplementary" not in limited  # truncated before the last bits

    tip = HoverCard(
        [("Read", "r1"),
         ("Position", "scaffold_9:1–150 (+)"),
         ("Flags", flags),
         ("Mate", "scaffold_9:100 (-)")],
        footer="Click for details")
    tip.show_at(QPoint(40, 40))
    qapp.processEvents()
    vals = tip.findChildren(QLabel, "hoverValue")
    flag_lab = next(v for v in vals if "163" in v.text())
    mate_lab = next(v for v in vals if "Mate" not in v.text() and "scaffold_9:100" in v.text())
    assert "\n" in flag_lab.text() or "…" in flag_lab.text()
    assert flag_lab.height() >= int(flag_lab.fontMetrics().lineSpacing() * 1.5)
    # Flags box ends above Mate — no paint-through.
    assert flag_lab.geometry().bottom() <= mate_lab.geometry().top()
    tip.close()


def test_track_menu_copy_file_path(qapp, tmp_path):
    import platform

    from PySide6.QtWidgets import QApplication, QMenu

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2500 + "\n")
    _session, panel = _open_bam(qapp, fa, _snp_bam(tmp_path))
    menu = QMenu()
    panel._fill_track_menu(menu, 0)
    labels = [a.text() for a in menu.actions()]
    assert "Copy file path" in labels
    assert "Open the file" not in labels
    reveal = ("Reveal in Finder" if platform.system() == "Darwin"
              else "Show in Explorer" if platform.system() == "Windows"
              else "Show in File Manager")
    assert reveal in labels
    act = next(a for a in menu.actions() if a.text() == "Copy file path")
    act.trigger()
    assert QApplication.clipboard().text() == str(panel.canvas.tracks[0].path)
    panel.close()


def test_plain_hover_wraps_full_path(qapp):
    long_path = "/Users/me/Documents/" + ("very_long_folder/" * 6) + "mapped.bam"
    tip = HoverCard(lines=["mapped.bam", long_path])
    tip.show_at(QPoint(20, 20))
    qapp.processEvents()
    plains = tip.findChildren(QLabel, "plain")
    assert len(plains) == 2
    # soft breaks may be inserted for wrapping; the path content is still complete
    assert plains[1].text().replace("\u200b", "") == long_path
    assert "…" not in plains[1].text() and "..." not in plains[1].text()
    assert tip.height() > 40          # wrapped onto more than one line
    tip.close()


def test_compact_hover_card_sizes_to_short_hint(qapp):
    tip = HoverCard(lines=["Import from BED file…", "Export as BED file…"],
                    compact=True)
    tip.show_at(QPoint(20, 20))
    qapp.processEvents()
    assert tip.objectName() == "trackHoverCard"
    assert tip.width() < 420
    tip.close()


def test_compact_bookmark_tip_width_follows_locus_not_name(qapp):
    """Width is the longest line capped at figure-2 locus; chrom/position stay one line."""
    from PySide6.QtWidgets import QLabel

    from genomeflow.widgets.track_item_popup import HOVER_LOCUS_SAMPLE, HoverCard

    tip = HoverCard(lines=["bgh", "scaffold_6", "1,358,014-1,359,823"], compact=True)
    tip.show_at(QPoint(20, 20))
    qapp.processEvents()
    plains = tip.findChildren(QLabel, "plain")
    assert [p.text() for p in plains] == ["bgh", "scaffold_6", "1,358,014-1,359,823"]
    # Not squeezed to the short name — position fits on one line.
    assert plains[2].height() <= plains[2].fontMetrics().lineSpacing() + 6
    fig2 = tip.fontMetrics().horizontalAdvance(HOVER_LOCUS_SAMPLE) + 40
    assert tip.width() <= fig2 + 8
    assert plains[0].width() == plains[2].width()
    tip.close()


def test_hover_tip_binder_replaces_qt_tooltip(qapp, monkeypatch):
    from PySide6.QtCore import QEvent
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QLabel, QToolButton, QWidget

    from genomeflow.widgets.track_item_popup import HOVER_HINT_DELAY_MS, HoverTipBinder

    host = QWidget()
    host.resize(400, 200)
    host.show()
    btn = QToolButton(host)
    btn.setText("⋯")
    btn.move(20, 20)
    btn.show()
    binder = HoverTipBinder(host, delay_ms=HOVER_HINT_DELAY_MS)
    binder.bind(btn, "Import from BED file…", "Export as BED file…")
    assert btn.toolTip() == ""
    monkeypatch.setattr(QApplication, "widgetAt", staticmethod(lambda _p: btn))
    QApplication.sendEvent(btn, QEvent(QEvent.Type.Enter))
    QTest.qWait(HOVER_HINT_DELAY_MS + 80)
    tip = binder._tip
    assert tip is not None and tip.objectName() == "trackHoverCard"
    plains = [p.text().replace("\u200b", "") for p in tip.findChildren(QLabel, "plain")]
    assert plains == ["Import from BED file…", "Export as BED file…"]
    binder.hide()
    host.close()


def test_track_hover_card_for_label(qapp, tmp_path):
    from PySide6.QtTest import QTest

    from genomeflow.widgets.genome_navigator import TRACK_HOVER_DELAY_MS

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2500 + "\n")
    _session, panel = _open_bam(qapp, fa, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    c.viewport().grab()
    top, _h = c._extra_spans[0]
    label = c.track_hover_card(QPointF(c.label_w / 2, top + 8))
    assert label is not None
    assert label["lines"][0] == c.tracks[0].name
    assert str(c.tracks[0].path) in label["lines"][1]
    assert label.get("rows") == []
    # name+path tip dwells like the rail Tracks list (not instant)
    pos = c.viewport().mapToGlobal(QPoint(80, 80))
    c._request_track_hover(pos, label)
    assert c._hover_card is None
    QTest.qWait(TRACK_HOVER_DELAY_MS + 100)
    assert c._hover_card is not None
    assert c._hover_card.parent() is c.viewport()
    plains = c._hover_card.findChildren(QLabel, "plain")
    assert plains and plains[0].text() == c.tracks[0].name
    # scroll / pan must dismiss the card (it must not stay pinned over the view)
    c._on_hscroll(c.horizontalScrollBar().value() + 1)
    assert c._hover_card is None
    panel.close()
