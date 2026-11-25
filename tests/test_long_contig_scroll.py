"""Sideways scrolling on contigs wider than a 32-bit scrollbar can hold."""
from __future__ import annotations

from genomebrowser.backends import genome_tracks as gt
from genomebrowser.widgets import contig_view as cv
from tests.test_genome_tracks_view import _wait_tracks, genome  # noqa: F401


def _panel(qapp, genome):  # noqa: F811
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    return panel


def test_scaled_scrollbar_keeps_the_view(qapp, genome, monkeypatch):  # noqa: F811
    # a small limit makes the 10 kb test contig behave like a chromosome of
    # hundreds of Mb at base zoom (content wider than 2**31 px)
    monkeypatch.setattr(cv, "H_UNIT_LIMIT", 1 << 12)
    panel = _panel(qapp, genome)
    c = panel.canvas
    c.show_range(5000, 5050)
    qapp.processEvents()
    assert c._hunit > 1
    h = c.horizontalScrollBar()
    assert h.maximum() * c._hunit <= int(c.model.length * c.ppb) + 20
    s, e = c.visible_span()
    assert abs((s + e) / 2 - 5025) < 5
    # zoom about the pointer keeps the base under it within one scrollbar unit
    x = c.label_w + c._data_w() / 2
    bp = c.bp_at(x)
    c.zoom(0.5, x)
    assert abs(c.bp_at(x) - bp) <= c._hunit / c.ppb + 1
    # pixel offset survives a change of unit
    px = c._hpx()
    c.zoom(2.0, x)
    c.zoom(0.5, x)
    assert abs(c._hpx() - px) <= 2 * c._hunit + 2
    # scrolling to the far end and back
    c._set_hpx(10 ** 12)
    assert h.value() == h.maximum()
    assert c.visible_span()[1] >= c.model.length - 2
    c._set_hpx(0)
    assert c.visible_span()[0] == 0
    # fitting again goes back to one pixel per unit
    c.fit()
    assert c._hunit == 1


def test_real_overflow_is_gone(qapp, genome):  # noqa: F811
    panel = _panel(qapp, genome)
    c = panel.canvas
    # pretend the contig is 400 Mb (content ~7e9 px at MAX_PPB)
    c.model.length = 400_000_000
    c.ppb = cv.MAX_PPB
    c._update_scrollbars()            # raised OverflowError before
    assert c._hunit > 1
    c._set_hpx(int(250_000_000 * c.ppb))
    assert abs(c.bp_at(c.label_w) - 250_000_000) <= c._hunit / c.ppb + 1
