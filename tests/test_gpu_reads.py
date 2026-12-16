"""Reads drawn on the GPU (Display > Draw reads on the GPU): the switch, the CPU
fallback where no GPU can be used, and the read instances the GPU is given.

The GPU picture itself needs a real window system: run
``EDITBROWSER_GPU_PICTURE=1 xvfb-run -a python -m pytest tests/test_gpu_reads.py``
to compare it with the CPU picture as well."""

from __future__ import annotations

import os
import subprocess
import sys
import textwrap

import numpy as np
import pytest

from editbrowser.backends import genome_tracks as gt
from editbrowser.ui import gpu_canvas as gc
from editbrowser.widgets import gpu_reads
from tests.test_genome_tracks_view import _open_bam, _snp_bam, _wait_reads, genome  # noqa: F401


def test_switch_is_saved_and_offscreen_keeps_the_cpu_view(qapp, genome, tmp_path,
                                                          monkeypatch):
    from PySide6.QtCore import QSettings

    monkeypatch.delenv("EDITBROWSER_GPU", raising=False)
    monkeypatch.setattr(gc, "default_on", lambda: False)
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    box = panel.layout_panel.gpu_reads
    assert not box.isChecked() and not gc.wanted()
    box.setChecked(True)
    assert QSettings().value(gc.SETTING) in (True, "true")
    assert gc.wanted()
    # no GPU window here: the view stays as it was and still draws reads
    assert not c.gpu_active()
    c.show_range(90, 230)
    _wait_reads(qapp, c)
    assert not c.grab().isNull()
    box.setChecked(False)
    assert not gc.wanted()


def test_on_by_default_on_macos_until_switched_off(qapp, monkeypatch):
    from PySide6.QtCore import QSettings

    monkeypatch.delenv("EDITBROWSER_GPU", raising=False)
    monkeypatch.delenv("EDITBROWSER_GPU_NATIVE", raising=False)
    QSettings().remove(gc.SETTING)
    monkeypatch.setattr(sys, "platform", "darwin")
    assert gc.wanted() and gc.native_wanted()
    QSettings().setValue(gc.SETTING, False)
    assert not gc.wanted()
    QSettings().remove(gc.SETTING)
    monkeypatch.setattr(sys, "platform", "linux")
    assert not gc.wanted()
    monkeypatch.setenv("EDITBROWSER_GPU_NATIVE", "0")
    monkeypatch.setattr(sys, "platform", "darwin")
    assert not gc.native_wanted()


def test_env_wins_over_the_setting(qapp, monkeypatch):
    from PySide6.QtCore import QSettings

    QSettings().setValue(gc.SETTING, True)
    monkeypatch.setenv("EDITBROWSER_GPU", "0")
    assert not gc.wanted()
    monkeypatch.setenv("EDITBROWSER_GPU", "1")
    assert gc.wanted()
    assert not gc.enabled()            # offscreen: never tried


def test_chunk_instances_hold_every_read_and_mismatch(qapp, genome, tmp_path):
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(90, 230)
    _wait_reads(qapp, c)
    t = c.tracks[0]
    ref = c.model.ref_id
    base = gpu_reads._track_key(c, t, ref)
    ch = gpu_reads._build(c, t, 0, base)
    d = ch.data
    assert d.shape[1] == gc.FIELDS and d.dtype == np.float32
    bars = d[d[:, 6] != gc.SHAPE_ABSOLUTE]
    # 16 reads of 60 bp from 100..130: every one has a bar starting at its start
    starts = {int(round(x)) for x in bars[:, 0]}
    assert {100 + 2 * i for i in range(16)} <= starts
    assert bars[:, 0].min() >= 100 and (bars[:, 0] + bars[:, 1]).max() <= 190 + 1
    from types import SimpleNamespace

    c._gpu_vp = SimpleNamespace(chunks=gc.ChunkCache())   # only its byte count is used
    try:
        gpu_reads._build_marks(c, t, ch, 0)
    finally:
        c._gpu_vp = None
    m = ch.mism
    at150 = m[np.round(m[:, 0]).astype(int) == 150]
    assert len(at150) == 8               # the odd reads carry the other base at 150


@pytest.mark.skipif(os.environ.get("EDITBROWSER_GPU_PICTURE") != "1",
                    reason="needs a window system with OpenGL/Metal (xvfb-run)")
def test_gpu_picture_matches_the_cpu_picture(genome, tmp_path):
    bam = _snp_bam(tmp_path)
    script = tmp_path / "shot.py"
    script.write_text(textwrap.dedent(f"""
        import sys, time
        from PySide6.QtWidgets import QApplication
        from PySide6.QtCore import QSettings, QElapsedTimer
        app = QApplication([])
        QSettings.setDefaultFormat(QSettings.Format.IniFormat)
        QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope,
                          {str(tmp_path / ("s_" + "x"))!r} + sys.argv[2])
        from pathlib import Path
        from editbrowser.backends import genome_tracks as gt
        from editbrowser.widgets import contig_view as cv
        s = Path({str(tmp_path)!r}) / ("v" + sys.argv[2] + ".rvgb")
        gt.write_session(s, Path({str(genome)!r}), [{{"path": {str(bam)!r}}}])
        p = cv.ContigViewPanel(s); p.resize(1000, 700); p.show()
        def settle(ms):
            t = QElapsedTimer(); t.start()
            while t.elapsed() < ms:
                app.processEvents(); time.sleep(0.002)
        settle(2000)
        c = p.canvas
        c.show_range(90, 230); settle(2500)
        c.viewport().update(); settle(800)
        print("GPU", c.gpu_active())
        vp = c.viewport()
        if hasattr(vp, "win"):
            # the native GPU window: only the screen holds the whole picture
            g = vp.mapToGlobal(vp.rect().topLeft())
            app.primaryScreen().grabWindow(0, g.x(), g.y(), vp.width(),
                                           vp.height()).toImage().save(sys.argv[1])
        else:
            vp.grab().toImage().save(sys.argv[1])
    """))
    out = {}
    for flag in ("0", "1"):
        png = tmp_path / f"p{flag}.png"
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        env = dict(os.environ, EDITBROWSER_GPU=flag, QT_QPA_PLATFORM="xcb",
                   PYTHONPATH=os.pathsep.join(
                       [root] + [p for p in [os.environ.get("PYTHONPATH")] if p]))
        r = subprocess.run([sys.executable, str(script), str(png), flag], env=env,
                           capture_output=True, text=True, timeout=120)
        assert f"GPU {flag == '1'}" in r.stdout, r.stdout + r.stderr
        out[flag] = png
    from PySide6.QtGui import QImage

    a, b = QImage(str(out["0"])), QImage(str(out["1"]))
    assert a.size() == b.size()
    fa = np.frombuffer(a.convertToFormat(QImage.Format.Format_RGB32).constBits(),
                       np.uint8).astype(int)
    fb = np.frombuffer(b.convertToFormat(QImage.Format.Format_RGB32).constBits(),
                       np.uint8).astype(int)
    differ = (np.abs(fa - fb).reshape(-1, 4)[:, :3].sum(1) > 30).mean()
    assert differ < 0.001
