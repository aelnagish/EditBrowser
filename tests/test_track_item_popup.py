"""Click details card and hover card share the figure-1 rounded white style."""

from PySide6.QtCore import QPoint, QPointF
from PySide6.QtWidgets import QLabel

from genomebrowser.backends import genome_tracks as gt
from genomebrowser.widgets.track_item_popup import HoverCard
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

    from genomebrowser.widgets.track_item_popup import (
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
        [("Read", "A00153:717:HKJKHDSXY:4:1205:20003:23140"),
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
    # Flags box ends above Mate — no paint-through (also when the read name wraps).
    assert flag_lab.geometry().bottom() <= mate_lab.geometry().top()
    title = tip.findChild(QLabel, "title")
    assert title is not None and title.height() >= title.fontMetrics().height()
    tip.close()


def test_junction_hover_shrinks_and_left_aligns(qapp):
    """Junction tip: "Strand:" / "Reads:" right-aligned; width fits content, capped at HOVER_JUNCTION_W."""
    from PySide6.QtCore import Qt

    from genomebrowser.widgets.track_item_popup import HOVER_JUNCTION_W, HoverCard

    tip = HoverCard(
        [("Position", "3,170,339–3,170,392 (54 bp)"),
         ("Strand", "+"),
         ("Reads", "8 involved\n2 support (25.0%)\n6 not support")],
        footer="Click for details")
    tip.show_at(QPoint(40, 40))
    qapp.processEvents()
    assert tip.width() < HOVER_JUNCTION_W
    assert tip.width() <= HOVER_JUNCTION_W
    keys = [l for l in tip.findChildren(QLabel)
            if l.property("class") == "key"]
    assert [k.text() for k in keys] == ["Strand:", "Reads:"]
    for k in keys:
        assert k.alignment() & Qt.AlignmentFlag.AlignRight
    # one row per line, the numbers right-aligned in their own column
    nums = tip.findChildren(QLabel, "hoverCount")
    assert [n.text() for n in nums] == ["8", "2", "6"]
    assert all(n.alignment() & Qt.AlignmentFlag.AlignRight for n in nums)
    assert nums[0].geometry().right() == nums[2].geometry().right()
    texts = [t.text() for t in tip.findChildren(QLabel, "hoverCountText")]
    assert texts == ["involved", "support (25.0%)", "not support"]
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


def test_compact_long_hint_wraps_instead_of_clipping(qapp):
    """Display/rail help longer than the locus sample wraps; full text stays visible."""
    from PySide6.QtWidgets import QLabel

    from genomebrowser.widgets.track_item_popup import HOVER_DETAIL_W, HoverCard

    text = ("Deletions and splice junctions longer than this are highlighted: a "
            "deletion as a dark line with its length, a splice as a thin blue line. "
            "On/off is on the track menu.")
    tip = HoverCard(lines=[text], compact=True)
    tip.show_at(QPoint(20, 20))
    qapp.processEvents()
    plains = tip.findChildren(QLabel, "plain")
    assert plains and plains[0].wordWrap()
    assert text in plains[0].text()
    assert tip.width() <= HOVER_DETAIL_W + 40
    assert plains[0].height() > plains[0].fontMetrics().lineSpacing() + 6
    tip.close()


def test_compact_bookmark_tip_width_follows_locus_not_name(qapp):
    """Width is the longest line capped at figure-2 locus; chrom/position stay one line."""
    from PySide6.QtWidgets import QLabel

    from genomebrowser.widgets.track_item_popup import HOVER_LOCUS_SAMPLE, HoverCard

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

    from genomebrowser.widgets.track_item_popup import HOVER_HINT_DELAY_MS, HoverTipBinder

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
    # after a long run (many windows of earlier tests) the timer can fire later
    for _ in range(100):
        if binder._tip is not None:
            break
        QTest.qWait(20)
    tip = binder._tip
    assert tip is not None and tip.objectName() == "trackHoverCard"
    plains = [p.text().replace("\u200b", "") for p in tip.findChildren(QLabel, "plain")]
    assert plains == ["Import from BED file…", "Export as BED file…"]
    binder.hide()
    host.close()


def test_elided_subtitle_uses_track_hover_card(qapp):
    """A cut-off position · file name opens a track-style card, not a system tooltip."""
    from PySide6.QtCore import QEvent

    from genomebrowser.backends.genome_tracks import TrackItem
    from genomebrowser.widgets.track_item_popup import TrackItemPopup

    bam = "X204SC20113153_18_strand_unique_max_intron_1000_filte_mapped4.bam"
    it = TrackItem(1042995, 1043145, strand="-", name="read1", kind="alignment")
    pop = TrackItemPopup(it, track_name=bam, chrom="scaffold_10")
    pop.show()
    qapp.processEvents()
    assert pop.sub.toolTip() == ""
    assert "…" in pop.sub.text()
    pop.eventFilter(pop.sub, QEvent(QEvent.Type.Enter))
    qapp.processEvents()
    tip = pop._sub_tip
    assert tip is not None and tip.isWindow()
    assert tip.objectName() == "trackHoverCard"
    assert any("scaffold_10:" in ln for ln in tip.lines)
    assert bam in tip.lines
    assert "·" not in tip.lines[0]
    pop.eventFilter(pop.sub, QEvent(QEvent.Type.Leave))
    assert pop._sub_tip is None
    pop.close()


def test_coverage_hover_shows_at_once(qapp, tmp_path):
    """The depth window appears as soon as the pointer is on the coverage strip."""
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2500 + "\n")
    bam = _snp_bam(tmp_path)
    gt.build_bam_coverage(bam, bin_size=10)       # "Show coverage" shows this bigWig
    _session, panel = _open_bam(qapp, fa, bam)
    c = panel.canvas
    c.show_range(100, 220)
    c.viewport().grab()
    top, _h = c._extra_spans[0]
    local = QPointF(c.x_of(150), top + 4)
    card = c.track_hover_card(local)
    assert card is not None and card.get("compact")
    assert len(card["lines"]) >= 2
    assert card["lines"][0].startswith("Depth: ")
    assert card["lines"][1].startswith("Position: ")
    c._request_track_hover(c.viewport().mapToGlobal(local.toPoint()), card)
    assert c._hover_card is not None
    assert c._hover_card.lines[0].startswith("Depth: ")
    assert c._hover_card.lines[1].startswith("Position: ")
    # the colons line up: "Depth:" is indented to end where "Position:" ends
    from PySide6.QtWidgets import QLabel
    d, p_ = c._hover_card.findChildren(QLabel, "plain")[:2]
    fm = d.fontMetrics()
    assert (d.contentsMargins().left() + fm.horizontalAdvance("Depth:")
            == p_.contentsMargins().left() + fm.horizontalAdvance("Position:"))
    panel.close()


def test_coverage_hover_depth_follows_the_pointer(qapp, tmp_path):
    """Moving along the strip refreshes Depth, not only Position."""
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2500 + "\n")
    bam = _snp_bam(tmp_path)
    gt.build_bam_coverage(bam, bin_size=10)       # "Show coverage" shows this bigWig
    _session, panel = _open_bam(qapp, fa, bam)
    c = panel.canvas
    c.show_range(100, 400)
    c.viewport().grab()
    top, _h = c._extra_spans[0]
    a = QPointF(c.x_of(120), top + 4)
    b = QPointF(c.x_of(280), top + 4)
    card_a = c.track_hover_card(a)
    card_b = c.track_hover_card(b)
    assert card_a and card_b and card_a["compact"] and card_b["compact"]
    assert card_a["lines"] != card_b["lines"]
    c._request_track_hover(c.viewport().mapToGlobal(a.toPoint()), card_a)
    tip = c._hover_card
    assert tip is not None
    assert tip.lines == card_a["lines"]
    c._request_track_hover(c.viewport().mapToGlobal(b.toPoint()), card_b)
    assert c._hover_card is tip
    assert tip.lines == card_b["lines"]
    plains = tip.findChildren(QLabel, "plain")
    assert [p.text() for p in plains] == card_b["lines"]
    panel.close()


def test_track_hover_card_for_label(qapp, tmp_path):
    from PySide6.QtTest import QTest

    from genomebrowser.widgets.genome_navigator import TRACK_HOVER_DELAY_MS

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
    # floating tool window: not a viewport child (that repaint flashed the tracks)
    assert c._hover_card.isWindow()
    assert c._hover_card.parent() is not c.viewport()
    plains = c._hover_card.findChildren(QLabel, "plain")
    assert plains and plains[0].text() == c.tracks[0].name
    # scroll / pan must dismiss the card (it must not stay pinned over the view)
    c._on_hscroll(c.horizontalScrollBar().value() + 1)
    assert c._hover_card is None
    panel.close()


def test_every_tooltip_shows_as_the_hover_card(qapp):
    """An ordinary tooltip opens the rounded hover card, not the system box."""
    from PySide6.QtCore import QEvent, QPoint
    from PySide6.QtGui import QHelpEvent
    from PySide6.QtWidgets import QApplication, QPushButton, QWidget

    from genomebrowser.widgets.track_item_popup import HoverCard, install_tooltip_cards

    cards = install_tooltip_cards(qapp)
    w = QWidget(); w.resize(300, 200); w.show()
    b = QPushButton("x", w); b.setToolTip("Show or hide the navigator (genome and bookmarks)"); b.show()
    ev = QHelpEvent(QEvent.Type.ToolTip, QPoint(2, 2), b.mapToGlobal(QPoint(2, 2)))
    assert QApplication.sendEvent(b, ev) or True
    assert cards._tip is not None and cards._tip.lines == ["Show or hide the navigator (genome and bookmarks)"]
    assert isinstance(cards._tip, HoverCard)
    QApplication.sendEvent(b, QEvent(QEvent.Type.Leave))
    assert cards._tip is None
    w.close()


def test_no_track_hover_card_over_another_window(qapp, tmp_path):
    """qian 2026-11-20: a read's card must not open over the Help colour window (or any
    other window), and closes when another window becomes the active one."""
    from PySide6.QtWidgets import QWidget

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2500 + "\n")
    bam = _snp_bam(tmp_path)
    gt.build_bam_coverage(bam, bin_size=10)
    _session, panel = _open_bam(qapp, fa, bam)
    c = panel.canvas
    c.show_range(100, 220)
    c.viewport().grab()
    top, _h = c._extra_spans[0]
    local = QPointF(c.x_of(150), top + 4)
    card = c.track_hover_card(local)
    pos = c.viewport().mapToGlobal(local.toPoint())
    c._request_track_hover(pos, card)
    assert c._hover_card is not None
    other = QWidget()
    other.setGeometry(c.window().geometry())     # a window right over the browser
    other.show()
    other.activateWindow()
    qapp.processEvents()
    assert c._hover_card is None                 # closed when the other window came up
    c._request_track_hover(pos, card)
    assert c._hover_card is None                 # and none opens over it
    other.close()
    panel.close()
