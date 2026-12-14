"""The tandem repeat window."""

import random

import pytest

pytest.importorskip("PySide6")

from editbrowser.backends import tandem as td  # noqa: E402
from editbrowser.widgets import tandem_view as tv  # noqa: E402
from tests.test_tandem import _mut, _rnd  # noqa: E402


def _array(seed=8):
    rng = random.Random(seed)
    base = _rnd(rng, 150)
    kinds = [_mut(rng, base, 0.18) for _ in range(4)]
    seq = _rnd(rng, 700)
    for _ in range(40):
        seq += "".join(_mut(rng, k, 0.01) for k in kinds)
    return seq + _rnd(rng, 700)


def test_dialog_describes_the_array_and_goes_to_a_monomer(qapp, tmp_path, monkeypatch):
    from PySide6.QtGui import QGuiApplication
    from PySide6.QtWidgets import QFileDialog

    seq = _array()
    went = []
    dlg = tv.TandemDialog(lambda: ("chr3", 5000, 5000 + len(seq), seq),
                          lambda a, b: went.append((a, b)))
    dlg.show()
    dlg.analyse_view()
    qapp.processEvents()
    r = dlg.result
    assert r is not None and r.period == 150 and r.hor == 4
    text = dlg.summary.text()
    assert "Monomer 150 bp" in text and "higher-order repeat of 4 monomers (600 bp)" in text
    assert dlg.where.text().startswith("chr3:5,001-")
    assert "\u00b7" not in text + dlg.where.text()       # no "·" in UI text (qian)
    assert dlg.results.isVisibleTo(dlg) and dlg.copy.isVisibleTo(dlg)
    assert dlg.consensus.toPlainText() == r.consensus and len(r.consensus) == 150
    assert not dlg.grab().toImage().isNull()
    # a place on the strip is a monomer; a click selects it in the genome view
    a = dlg.strip._area()
    i = dlg.strip.index_at(a.left() + a.width() * 0.5)
    assert i is not None and abs(i - r.copies // 2) <= 1
    assert dlg.strip.index_at(a.left() - 5) is None
    dlg.strip.clicked.emit(10)
    s, e = r.monomers()[10]
    assert went == [(5000 + s, 5000 + e)]
    dlg.strip.hovered.emit(10)
    assert dlg.status.text().startswith("Monomer 11 of") and "% identity" in dlg.status.text()
    dlg.copy.click()
    assert QGuiApplication.clipboard().text() == r.consensus
    out = tmp_path / "m.bed"
    monkeypatch.setattr(QFileDialog, "getSaveFileName",
                        staticmethod(lambda *a_, **k: (str(out), "")))
    dlg.save.click()
    lines = out.read_text().splitlines()
    assert len(lines) == r.copies and lines[0].split("\t")[1] == str(5000 + r.bounds[0])
    dlg.close()


def test_dialog_says_why_when_there_is_nothing(qapp):
    rng = random.Random(1)
    for source, word in ((lambda: None, "No sequence"),
                         (lambda: ("c", 0, 4000, _rnd(rng, 4000)), "No tandem repeat"),
                         (lambda: ("c", 0, td.MAX_REGION + 5, ""), "longest analysed"),
                         (lambda: ("c", 0, 900, ""), "could not be read")):
        dlg = tv.TandemDialog(source, lambda a, b: None)
        dlg.analyse_view()
        assert word in dlg.summary.text() and dlg.result is None
        assert not dlg.copy.isEnabled() and not dlg.save.isEnabled()
        # nothing found: no empty charts or boxes, only the one line
        assert not dlg.results.isVisibleTo(dlg) and not dlg.copy.isVisibleTo(dlg)
        dlg.grab()
        dlg.close()


def test_colour_runs_from_red_to_blue():
    assert tv.identity_color(1.0, 0.8).name() == tv.HIGH_COLOR.name()
    assert tv.identity_color(0.8, 0.8).name() == tv.LOW_COLOR.name()
    assert tv.identity_color(1.0, 1.0).name() == tv.LOW_COLOR.name()   # all alike: one colour


def test_tools_menu_opens_it_on_the_selection(qapp, tmp_path):
    from editbrowser.app import WindowManager
    from editbrowser.widgets import analysis_tools as at

    seq = _array()
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    m = WindowManager()
    assert m.open_reference(fa)
    win = m.windows[0]
    qapp.processEvents()
    assert "Tandem repeat in the view…" in [a.text() for a in win.tools_menu.actions()]
    win.panel.canvas.fit()
    at.open_tandem(win)
    dlg = win._tandem
    assert dlg.result is not None and dlg.result.period == 150
    dlg.strip.clicked.emit(3)
    s, e = dlg.result.monomers()[3]
    assert win.panel.canvas.region_sel == (s, e)
    dlg.close()
    win.close()
