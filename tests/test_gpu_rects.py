"""GPU rectangle batches fall back cleanly when the process has no GPU."""

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QPainter, QPixmap

from genomebrowser.ui import gpu_rects


def test_offscreen_paint_falls_back_to_the_caller(qapp):
    assert gpu_rects.warmup() is False
    pm = QPixmap(32, 32)
    pm.fill(Qt.GlobalColor.transparent)
    painter = QPainter(pm)
    items = [(1, 1, 4, 4, 1, 0, 0, 1)] * (gpu_rects.MIN_RECTS + 10)
    assert gpu_rects.paint_colored_rects(painter, items) is False
    assert gpu_rects.paint_solid_rects(painter, [(1, 1, 4, 4)] * gpu_rects.MIN_RECTS,
                                       QColor("#ff0000")) is False
    painter.end()


def test_painter_bounds_follow_tile_translate(qapp):
    """BAM tiles paint with translate(-x, -top); bounds must be that world rect,
    not device pixels (that mix stretched reads into vertical streaks)."""
    dpr = 2.0
    tw, height, x, top = 200, 400, 100, 50
    pm = QPixmap(int(tw * dpr), int(height * dpr))
    pm.setDevicePixelRatio(dpr)
    painter = QPainter(pm)
    painter.translate(-x, -top)
    bounds, got_dpr = gpu_rects._painter_bounds(painter)
    painter.end()
    assert abs(got_dpr - dpr) < 1e-6
    assert bounds is not None
    assert abs(bounds.left() - x) < 1e-3
    assert abs(bounds.top() - top) < 1e-3
    assert abs(bounds.width() - tw) < 1e-3
    assert abs(bounds.height() - height) < 1e-3
