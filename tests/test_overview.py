"""Genome overview: which sequences, how many bins, the shades, and the window."""

import time

import numpy as np
import pytest

from genomebrowser.backends import overview as ov


def test_main_sequences_leave_out_the_small_scaffolds():
    chroms = [("chr1", 1000), ("s1", 3), ("chr2", 800), ("s2", 4), ("chr3", 600), ("empty", 0)]
    assert ov.main_sequences(chroms) == [("chr1", 1000), ("chr2", 800), ("chr3", 600)]
    assert ov.main_sequences(chroms, everything=True) == chroms[:-1]
    assert ov.main_sequences([]) == [] and ov.main_sequences([("x", 0)]) == []
    # many sequences of one size: the limit holds, file order kept
    many = [(f"c{i}", 100 + i) for i in range(100)]
    got = ov.main_sequences(many, max_n=10)
    assert got == many[-10:]
    # nothing reaches the share: the longest is still drawn
    tiny = [(f"s{i}", 10) for i in range(1000)] + [("big", 11)]
    assert ov.main_sequences(tiny, min_share=0.5) == [("big", 11)]


def test_bins_follow_the_length():
    assert ov.bins_for(1000, 1000) == ov.MAX_BINS and ov.bins_for(500, 1000) == ov.MAX_BINS // 2
    assert ov.bins_for(1, 10**9) == 1 and ov.bins_for(5, 0) == 1


def test_shades_share_one_scale_and_keep_gaps():
    rows = {"a": [0.0, 5.0, 10.0, float("nan")], "b": [20.0, 0.0], "c": None}
    got = ov.shades(rows)
    assert set(got) == {"a", "b"}
    top = np.percentile([5.0, 10.0, 20.0], 98)
    assert np.allclose(got["a"][:3], [0.0, 5.0 / top, 10.0 / top]) and np.isnan(got["a"][3])
    assert got["b"][0] == 1.0 and got["b"][1] == 0.0
    flat = ov.shades({"a": [0.0, 0.0, float("nan")]})
    assert flat["a"][0] == 0.0 and np.isnan(flat["a"][2])
    assert ov.shades({"a": None}) == {}


def test_window_draws_shades_and_goes_to_a_click(qapp, tmp_path):
    pytest.importorskip("PySide6")
    from PySide6.QtCore import QPointF, Qt

    from genomebrowser.app import WindowManager
    from genomebrowser.widgets import analysis_tools as at

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2500 + "\n>chr2\n" + "ACGT" * 1250 + "\n"
                  + "".join(f">s{i}\nACGTACGT\n" for i in range(30)))
    (tmp_path / "a.gff3").write_text(
        "".join(f"chr1\t.\trepeat\t{7001 + 10 * i}\t{7009 + 10 * i}\t.\t+\t.\tID=r{i}\n"
                for i in range(100))
        + "chr2\t.\trepeat\t101\t200\t.\t+\t.\tID=x\n")
    m = WindowManager()
    assert m.open_reference(fa)
    win = m.windows[0]
    win.panel._load_tracks([tmp_path / "a.gff3"])
    for _ in range(300):
        if win.panel.canvas.tracks:
            break
        qapp.processEvents()
        time.sleep(0.01)
    assert "Genome overview…" in [a.text() for a in win.tools_menu.actions()]
    at.open_overview(win)
    dlg = win._overview
    qapp.processEvents()
    c = dlg.canvas
    assert [n for n, _l in c.sequences] == ["chr1", "chr2"]       # the 30 small ones left out
    assert "2 of 32 sequences" in dlg.legend.text() and "a.gff3" in dlg.legend.text()
    assert len(c.strips) == 1
    name, _color, values = c.strips[0]
    assert name == "a.gff3" and len(values["chr1"]) == ov.MAX_BINS
    assert len(values["chr2"]) == ov.MAX_BINS // 2
    # the repeats sit at 70 % of chr1: that is where the strip is dark
    dark = np.flatnonzero(values["chr1"] > 0.5)
    assert len(dark) and 0.68 < dark.mean() / ov.MAX_BINS < 0.80
    assert not dlg.grab().toImage().isNull()
    # bars are to scale, a click on chr2 goes there
    assert abs(c._bar(1).width() / c._bar(0).width() - 0.5) < 0.02
    bar = c._bar(1)
    at_ = c.place_at(QPointF(bar.left() + bar.width() * 0.5, bar.center().y()))
    assert at_[0] == "chr2" and abs(at_[1] - 2500) <= 30
    assert c.place_at(QPointF(5, bar.center().y())) is None
    c.clicked.emit("chr2", 2500)
    qapp.processEvents()
    assert win.panel.canvas.model.ref_id == "chr2"
    s, e = win.panel.canvas.visible_span()
    assert s <= 2500 <= e and c.view[0] == "chr2"
    # small sequences on demand, unticking the track clears the strips
    dlg.all_seqs.setChecked(True)
    assert len(c.sequences) == 32
    dlg.track_list.item(0).setCheckState(Qt.CheckState.Unchecked)
    assert c.strips == [] and "Tick a track" in dlg.legend.text()
    dlg.close()
    win.close()
