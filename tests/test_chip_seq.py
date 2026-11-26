"""ChIP-seq / ATAC / CUT&RUN: peak files as tracks, shared autoscale and a control
overlay on signal tracks."""

from __future__ import annotations

import gzip

import numpy as np
import pytest
from PySide6.QtCore import QPointF

from genomebrowser.backends import genome_tracks as gt
from genomebrowser.backends import peaks as pk
from genomebrowser.widgets import contig_view as cv
from genomebrowser.widgets import signal_extras as sx
from tests.test_genome_tracks_view import _wait_tracks

NARROW = ("chr1\t100\t400\tpeak_1\t50\t.\t5.5\t12.3\t9.1\t150\n"
          "chr1\t1000\t1300\tpeak_2\t900\t.\t40.0\t80.0\t75.5\t100\n"
          "chr1\t2000\t2100\t.\t10\t.\t2.0\t3.0\t-1\t-1\n")


# ---------------------------------------------------------------- reading


@pytest.mark.parametrize("name,expected", [
    ("a_peaks.narrowPeak", True), ("a.broadPeak.gz", True), ("x.gappedPeak", True),
    ("a_summits.bed", True), ("s.peaks.stringent.bed", True), ("genes.bed", False),
    ("a.bedgraph", False), ("peaks.bw", False)])
def test_peak_files_are_known_by_name(tmp_path, name, expected):
    assert pk.is_peak_file(tmp_path / name) is expected
    p = tmp_path / name
    if expected:
        p.write_text("chr1\t1\t5\n")
        assert gt.track_kind_for(p) == "peaks"


def test_narrowpeak_reads_values_summits_and_hover_rows(tmp_path):
    from genomebrowser.backends import alignment_style as style

    f = tmp_path / "s_peaks.narrowPeak"
    f.write_text("track name=x\n" + NARROW)
    t = gt.open_track(f)
    assert isinstance(t, pk.PeakTrack) and t.kind == gt.KIND_ANNOTATION
    items = [it for it, _r in t.fetch("chr1", 0, 5000)]
    assert [it.name for it in items] == ["peak_1", "peak_2", ""]
    a, b, c = items
    assert a.kind == "peak" and a.score == 50
    assert a.info["_summit"] == 250 and a.info["Summit"] == "251"
    assert "_summit" not in c.info and "q-value (-log10)" not in c.info
    rows = dict(style.details(a, chrom="chr1"))
    assert rows["Signal"] == "5.50" and rows["p-value (-log10)"] == "12.30"
    assert rows["q-value (-log10)"] == "9.10" and rows["Score"] == "50"
    # shaded by signal (the file has it): the strongest full, the weakest lighter
    assert t.shade_by() == "signal"
    assert b.info["_shade"] == 1.0 and c.info["_shade"] == 0.0
    assert 0 < a.info["_shade"] < 1


def test_broad_gapped_and_summit_beds(tmp_path):
    broad = tmp_path / "b.broadPeak.gz"
    with gzip.open(broad, "wt") as fh:
        fh.write("chr1\t10\t500\tbp1\t300\t+\t3.0\t4.0\t5.0\n")
    t = gt.open_track(broad)
    it = t.fetch("chr1", 0, 1000)[0][0]
    assert it.strand == "+" and it.info["Signal"] == "3" and "_summit" not in it.info
    gapped = tmp_path / "g.gappedPeak"
    gapped.write_text("chr1\t100\t1000\tgp1\t500\t.\t100\t1000\t0\t2\t100,200,\t0,700,"
                      "\t6.0\t7.0\t8.0\n")
    it = gt.open_track(gapped).fetch("chr1", 0, 2000)[0][0]
    assert [(s, e) for s, e, _q in it.blocks] == [(100, 200), (800, 1000)]
    assert it.info["q-value (-log10)"] == "8"
    summits = tmp_path / "s_summits.bed"
    summits.write_text("chr1\t250\t251\tpeak_1\t9.1\n")
    it = gt.open_track(summits).fetch("chr1", 0, 2000)[0][0]
    assert it.info["_summit"] == 250


def test_shade_setting_and_constant_scores(tmp_path):
    f = tmp_path / "e.narrowPeak"
    # ENCODE style: score 1000 everywhere, no signal: nothing to shade by
    f.write_text("chr1\t1\t50\t.\t1000\t.\t-1\t-1\t-1\t-1\n"
                 "chr1\t60\t90\t.\t1000\t.\t-1\t-1\t-1\t-1\n")
    t = gt.open_track(f)
    assert t.shade_by() == "score"
    assert all(it.info["_shade"] == 1.0 for it, _r in t.fetch("chr1", 0, 100))
    f2 = tmp_path / "m_peaks.narrowPeak"
    f2.write_text(NARROW)
    t2 = gt.open_track(f2, settings={"shade_by": "none"})
    assert all(it.info["_shade"] == 1.0 for it, _r in t2.fetch("chr1", 0, 5000))


def test_broken_peak_file_gives_a_track_error(tmp_path):
    f = tmp_path / "x.narrowPeak"
    f.write_text("not a peak\n")
    with pytest.raises(gt.TrackError):
        gt.open_track(f)


# ---------------------------------------------------------------- drawing


def test_shaded_colour_runs_from_light_to_full():
    from PySide6.QtGui import QColor

    from genomebrowser.backends.genome_tracks import TrackItem

    base, col = QColor("#ffffff"), QColor("#000000")
    weak = sx.shaded(col, TrackItem(0, 1, info={"_shade": 0.0}), base)
    strong = sx.shaded(col, TrackItem(0, 1, info={"_shade": 1.0}), base)
    assert weak.red() == 191 and strong == col


def test_peak_colour_follows_the_colour_scheme():
    from genomebrowser.ui import palette

    old = palette.current()
    try:
        palette.apply(palette.CLASSIC)
        classic = sx.peak_color().name()
        palette.apply(palette.COLORBLIND)
        assert sx.peak_color().name() != classic
        assert sx.peak_color().name() == "#0072b2"
    finally:
        palette.apply(old)


@pytest.fixture
def chip(tmp_path):
    seq = "ACGT" * 2500
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    (tmp_path / "s_peaks.narrowPeak").write_text(NARROW)
    (tmp_path / "chip.bedgraph").write_text("chr1\t100\t400\t10\nchr1\t400\t800\t2\n")
    (tmp_path / "input.bedgraph").write_text("chr1\t0\t1000\t4\nchr1\t1000\t2000\t30\n")
    return fa


def _panel(qapp, fa, settings=None):
    d = fa.parent
    tracks = [{"path": str(d / "s_peaks.narrowPeak")},
              {"path": str(d / "chip.bedgraph"), **({"settings": settings} if settings else {})},
              {"path": str(d / "input.bedgraph")}]
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, tracks)
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 700)
    panel.show()
    _wait_tracks(qapp, panel, 3)
    return panel, session


def test_peak_track_draws_shaded_peaks_with_summits(qapp, chip):
    panel, session = _panel(qapp, chip)
    c = panel.canvas
    t = c.tracks[0]
    assert isinstance(t, pk.PeakTrack)
    c.show_range(0, 1500)
    img = c.viewport().grab().toImage()
    top, h = c._extra_spans[0]
    v = c.verticalScrollBar().value()

    def colour_at(bp, dy):
        return img.pixelColor(int(c.x_of(bp)), int(top + dy - v))

    # strong peak (1,000-1,300) darker than the weak one (100-400), both peak blue
    y = next(dy for dy in range(2, 30) if colour_at(1050, dy).blue() > colour_at(1050, dy).red() + 30)
    strong, weak = colour_at(1050, y), colour_at(130, y)
    assert strong.lightness() < weak.lightness()
    # the summit mark (bright) at 1,100
    assert colour_at(1100.5, y).lightness() > strong.lightness() + 60
    # hover card: the peak's values
    tip = c.track_tooltip(QPointF(c.x_of(1050), top + y - v))
    assert tip and "Signal\t40" in tip and "q-value (-log10)\t75.50" in tip
    from PySide6.QtWidgets import QMenu

    menu = QMenu()
    panel._fill_track_menu(menu, 0)
    labels = [a.text() for a in menu.actions()]
    assert "Shade peaks by" in labels
    sx.set_shade(panel, 0, "q")
    assert t.settings["shade_by"] == "q" and t.shade_by() == "q"
    assert gt.read_session(session)["tracks"][0]["settings"]["shade_by"] == "q"


def test_shared_autoscale_and_control_overlay(qapp, chip):
    from PySide6.QtWidgets import QMenu

    panel, session = _panel(qapp, chip)
    c = panel.canvas
    chip_t, inp = c.tracks[1], c.tracks[2]
    c.show_range(0, 1000)
    c.viewport().grab()
    assert c._signal_range[id(chip_t)][1] < 30          # own autoscale: about 10
    # menu: the range choices and the overlay are there
    menu = QMenu()
    panel._fill_track_menu(menu, 1)
    rng = next(a.menu() for a in menu.actions() if a.text() == "Data range")
    texts = [a.text() for a in rng.actions()]
    assert texts[:2] == ["Autoscale to the view", "Autoscale with all signal tracks"]
    assert "Autoscale together with" in texts and "Set range…" in texts
    assert "Overlay a control" in [a.text() for a in menu.actions()]
    # together with input: both scaled to the input's 30 when it is in view
    c.show_range(0, 2000)
    sx.join_scale(panel, 1, 2)
    assert chip_t.settings["scale_group"] == inp.settings["scale_group"]
    c.viewport().grab()
    assert c._signal_range[id(chip_t)] == c._signal_range[id(inp)]
    assert c._signal_range[id(chip_t)][1] >= 30
    saved = gt.read_session(session)["tracks"]
    assert saved[1]["settings"]["scale_group"] == saved[2]["settings"]["scale_group"]
    # back to its own scale
    sx.set_autoscale(panel, 1, None)
    assert "scale_group" not in chip_t.settings
    sx.set_autoscale(panel, 1, sx.ALL)
    assert chip_t.settings["scale_group"] == inp.settings["scale_group"] == sx.ALL
    sx.set_autoscale(panel, 1, None)
    sx.set_autoscale(panel, 2, None)
    # overlay: the input as a line over the ChIP bars, in the range and the hover
    sx.set_overlay(panel, 1, str(inp.path))
    c.show_range(0, 2000)
    img = c.viewport().grab().toImage()
    assert c._signal_range[id(chip_t)][1] >= 30
    top, h = c._extra_spans[1]
    v = c.verticalScrollBar().value()
    x = int(c.x_of(1500))
    col = sx.overlay_color()
    found = any(abs(img.pixelColor(x, yy).red() - col.red()) < 40
                and abs(img.pixelColor(x, yy).green() - col.green()) < 40
                and abs(img.pixelColor(x, yy).blue() - col.blue()) < 40
                for yy in range(int(top - v), int(top + h - v)))
    assert found, "control line not drawn"
    tip = c.track_tooltip(QPointF(c.x_of(250) + 1, top + h - 5 - v))
    assert tip and "input.bedgraph: 4" in tip
    sx.set_overlay(panel, 1, None)
    assert "overlay" not in chip_t.settings


def test_fixed_range_clears_the_shared_scale(qapp, chip):
    panel, _s = _panel(qapp, chip, settings={"scale_group": "g1"})
    c = panel.canvas
    t = c.tracks[1]
    assert t.settings["scale_group"] == "g1"
    panel._set_signal_range(1, (0, 50))
    c.show_range(0, 1000)
    c.viewport().grab()
    assert c._signal_range[id(t)] == (0.0, 50.0)
    panel._set_signal_range(1, None)
    assert "scale_group" not in t.settings


def test_scale_values_without_partners_are_the_track_values():
    class V:
        model = None
        tracks = []

    vals = np.array([1.0, 2.0])
    assert sx.scale_values(V(), object(), vals, 0, 2, 2) is vals
