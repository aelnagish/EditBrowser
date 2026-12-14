"""The dot plot window and the region helpers behind the Tools menu."""

import random
import time

import pytest

pytest.importorskip("PySide6")

from PySide6.QtCore import QPointF  # noqa: E402

from editbrowser.backends import genome_tracks as gt  # noqa: E402
from editbrowser.widgets import analysis_tools as at  # noqa: E402
from editbrowser.widgets import contig_view as cv  # noqa: E402
from editbrowser.widgets import dotplot_view as dv  # noqa: E402

_rng = random.Random(11)
UNIT = "".join(_rng.choice("ACGT") for _ in range(100))
SEQ = ("".join(_rng.choice("ACGT") for _ in range(1000)) + UNIT * 10
       + "".join(_rng.choice("ACGT") for _ in range(1000)))


@pytest.fixture
def panel(qapp, tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(SEQ[i:i + 60] for i in range(0, len(SEQ), 60)) + "\n")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [])
    p = cv.ContigViewPanel(session)
    p.resize(1300, 600)
    p.show()
    qapp.processEvents()
    yield p
    p.close()


def test_region_is_the_selection_else_the_view(qapp, panel):
    c = panel.canvas
    c.fit()
    qapp.processEvents()
    name, a, b = at.view_region(panel)
    assert name == "chr1" and a == 0 and b == len(SEQ)
    c.set_region_selection(900, 2100)
    assert at.view_region(panel) == ("chr1", 900, 2100)
    assert at.region_sequence(panel, 900, 2100) == SEQ[900:2100]
    c.set_region_selection(None)
    # without the sequence in memory the bases come from the FASTA
    c.model.reference = ""
    assert at.region_sequence(panel, 995, 1105) == SEQ[995:1105]
    assert at.region_sequence(panel, 5, 5) == ""


def test_dialog_plots_and_a_click_goes_there(qapp, panel):
    went = []
    dlg = dv.DotPlotDialog(lambda: ("chr1", 0, len(SEQ), SEQ), went.append)
    dlg.show()
    dlg.plot_view()
    qapp.processEvents()
    assert dlg.canvas.image is not None and dlg.where.text().startswith("chr1:1-3,000")
    assert dlg.word.value() == 8
    r = dlg.canvas.plot_rect()
    # the middle of the picture is the middle of the region
    x, y = dlg.canvas.bp_at(QPointF(r.center().x(), r.center().y()))
    assert abs(x - 1500) <= 5 and abs(y - 1500) <= 5
    assert dlg.canvas.bp_at(QPointF(2, 2)) is None
    # a parallel of the array is inked, a place outside is not
    img = dlg.canvas.image
    cell = lambda bp: int(bp * img.width() / len(SEQ))          # noqa: E731
    assert img.pixelColor(cell(1500), cell(1400)).alpha() > 0    # one monomer off
    assert img.pixelColor(cell(400), cell(2600)).alpha() == 0
    dlg.canvas.clicked.emit(1234, 99)
    assert went == [1234]
    dlg.canvas.hovered.emit(1499, 1399)
    assert "100 bp apart" in dlg.status.text()
    dlg.both.setChecked(False)
    dlg.word.setValue(12)
    assert dlg.canvas.image is not None
    dlg.close()


def test_a_region_too_long_or_missing_says_so(qapp):
    dlg = dv.DotPlotDialog(lambda: ("chr1", 0, dv.MAX_REGION + 1, ""), lambda bp: None)
    dlg.plot_view()
    assert dlg.canvas.image is None and "largest plotted" in dlg.canvas.message
    dlg2 = dv.DotPlotDialog(lambda: None, lambda bp: None)
    dlg2.plot_view()
    assert "No sequence" in dlg2.canvas.message
    dlg3 = dv.DotPlotDialog(lambda: ("chr1", 0, 500, ""), lambda bp: None)
    dlg3.plot_view()
    assert "could not be read" in dlg3.canvas.message
    for d in (dlg, dlg2, dlg3):
        d.close()


def test_tools_menu_opens_the_plot_of_the_view(qapp, tmp_path):
    from editbrowser.app import WindowManager

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(SEQ[i:i + 60] for i in range(0, len(SEQ), 60)) + "\n")
    m = WindowManager()
    assert m.open_reference(fa)
    win = m.windows[0]
    for _ in range(10):
        qapp.processEvents()
        time.sleep(0.01)
    names = [a.text() for a in win.tools_menu.actions()]
    assert "Dot plot of the view…" in names
    win.panel.canvas.fit()
    win.panel.canvas.set_region_selection(1000, 2000)
    at.open_dot_plot(win)
    dlg = win._dot_plot
    assert dlg.region == ("chr1", 1000, 2000) and dlg.canvas.image is not None
    dlg.canvas.clicked.emit(1500, 1500)
    s, e = win.panel.canvas.visible_span()
    assert s <= 1500 <= e and win.panel.canvas.mark_bp == 1500
    at.open_dot_plot(win)                       # the same window again
    assert win._dot_plot is dlg
    dlg.close()
    win.close()


def test_box_zoom_then_back_and_forward_and_the_top_bar_button(qapp, tmp_path):
    """A box zooms the genome view (a marked region gives way so the plot follows);
    Back (or a right-click) and Forward step through those views (qian 2026-12-14,
    no Zoom out). The top bar's Dot plot button opens the plot of that view."""
    from editbrowser.app import WindowManager

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(SEQ[i:i + 60] for i in range(0, len(SEQ), 60)) + "\n")
    m = WindowManager()
    assert m.open_reference(fa)
    win = m.windows[0]
    for _ in range(10):
        qapp.processEvents()
        time.sleep(0.01)
    c = win.panel.canvas
    c.fit()
    c.set_region_selection(1000, 2000)
    btn = win.panel._dot_btn
    assert btn.accessibleName() == "Dot plot of the view" and btn.text() == ""
    btn.click()
    dlg = win._dot_plot
    assert dlg.region == ("chr1", 1000, 2000) and dlg.canvas.image is not None
    assert dlg.back_btn.isVisibleTo(dlg) and dlg.fwd_btn.isVisibleTo(dlg)
    assert not dlg.back_btn.isEnabled() and not dlg.fwd_btn.isEnabled()
    dlg.canvas.boxed.emit(1200, 1500, 1200, 1500)
    assert c.region_sel is None and dlg.back_btn.isEnabled()
    dlg._follow_view()
    zoomed = dlg.region
    s, e = c.visible_span()
    assert s <= 1200 and e >= 1500 and zoomed[1:] == (s, e)
    dlg.canvas.back.emit()                       # right-click: Back to the selection
    s2, e2 = c.visible_span()
    assert s2 <= 1000 and e2 >= 2000 and e2 - s2 > e - s
    assert not dlg.back_btn.isEnabled() and dlg.fwd_btn.isEnabled()
    dlg._follow_view()
    dlg.fwd_btn.click()                          # Forward: the zoomed view again
    s3, e3 = c.visible_span()
    assert s3 <= s and e3 >= e and e3 - s3 < e2 - s2
    assert dlg.back_btn.isEnabled() and not dlg.fwd_btn.isEnabled()
    dlg.close()
    win.close()
