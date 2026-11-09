"""GPU rectangle batches fall back cleanly when the process has no GPU."""

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QPainter, QPixmap

from genomeflow.ui import gpu_rects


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
