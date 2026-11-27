"""Methylation files in the genome view: a track per context, drawn 0 to 100 %."""

import time

import numpy as np
import pytest

pytest.importorskip("PySide6")

from genomebrowser.backends import genome_tracks as gt  # noqa: E402
from genomebrowser.widgets import contig_view as cv  # noqa: E402
from tests.test_methylation import CALLS, SEQ, _bedmethyl, _cx_report, _expected  # noqa: E402


def _panel(qapp, tmp_path, tracks):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "\n".join(SEQ[i:i + 70] for i in range(0, len(SEQ), 70)) + "\n")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, tracks)
    p = cv.ContigViewPanel(session)
    p.resize(1300, 700)
    p.show()
    qapp.processEvents()
    return p


def _wait(qapp, panel, n):
    for _ in range(400):
        if len(panel.canvas.tracks) >= n:
            break
        qapp.processEvents()
        time.sleep(0.01)
    qapp.processEvents()


def test_adding_a_file_gives_a_track_per_context_and_they_paint(qapp, tmp_path):
    panel = _panel(qapp, tmp_path, [])
    bed = _bedmethyl(tmp_path / "pileup.bed")
    panel._load_tracks([bed])
    _wait(qapp, panel, 3)
    tracks = panel.canvas.tracks
    assert [t.name for t in tracks] == ["pileup.bed · CG 5mC", "pileup.bed · CHG 5mC",
                                        "pileup.bed · CHH 5mC"]
    assert all(t.kind == gt.KIND_SIGNAL and t.zero_is_data for t in tracks)
    c = panel.canvas
    c.fit()
    qapp.processEvents()
    img = panel.grab().toImage()
    assert not img.isNull()
    # the drawn range is the fixed 0 to 100 %
    assert all(c._signal_range[id(t)] == (0.0, 100.0) for t in tracks)
    # the three colours are on screen
    seen = set()
    for y in range(0, img.height(), 2):
        for x in range(int(c.label_w) + 4, img.width() - 300, 3):
            seen.add(img.pixelColor(x, y).name())
    for t in tracks:
        assert t.settings["color"] in seen, t.name
    panel.close()


def test_a_session_brings_back_each_context(qapp, tmp_path):
    cx = _cx_report(tmp_path / "s.CX_report.txt")
    panel = _panel(qapp, tmp_path, [
        {"path": str(cx), "settings": {"context": "CHH", "mod": "m"}},
        {"path": str(cx), "settings": {"context": "CG", "mod": "m"}}])
    _wait(qapp, panel, 2)
    tracks = panel.canvas.tracks
    assert [t.context for t in tracks] == ["CHH", "CG"]            # no extra tracks
    got = tracks[1].signal("chr1", 0, len(SEQ), 30)
    want = _expected(0, len(SEQ), 30, "CG")
    assert np.allclose(got[~np.isnan(got)], want[~np.isnan(want)], atol=1e-3)
    assert len(CALLS) > 1000
    panel.close()
