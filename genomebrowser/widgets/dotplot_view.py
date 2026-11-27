"""The dot plot window: a region of the genome against itself.

Forward matches are drawn in the text colour, reverse-complement matches in red.
A click moves the genome view to that base; the window stays open, so the next
region is one press of "Plot the view" away.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QImage, QPainter, QPen
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDialog,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from genomebrowser.backends import dotplot as dp

MAX_REGION = 2_000_000        # bases plotted at most (a longer region: zoom in first)
REVERSE_COLOR = "#d1495b"
PLOT_CELLS = 700              # cells along each side of the picture


def counts_image(fwd: np.ndarray, rev: np.ndarray | None, ink: QColor,
                 rev_ink: QColor) -> QImage:
    """The two count pictures as one transparent image: darker where more words
    match (on a log scale, so a single match still shows)."""
    h, w = fwd.shape
    rgba = np.zeros((h, w, 4), dtype=np.uint8)

    def lay(counts: np.ndarray, color: QColor) -> None:
        top = float(counts.max()) if counts.size else 0.0
        if top <= 0:
            return
        level = np.log1p(counts) / np.log1p(top)
        alpha = np.where(counts > 0, 90 + 165 * level, 0).astype(np.uint8)
        on = alpha > rgba[..., 3]
        rgba[on, 0], rgba[on, 1], rgba[on, 2] = color.red(), color.green(), color.blue()
        rgba[on, 3] = alpha[on]

    lay(fwd, ink)
    if rev is not None:
        lay(rev, rev_ink)
    img = QImage(rgba.tobytes(), w, h, 4 * w, QImage.Format.Format_RGBA8888)
    return img.copy()                     # own its bytes


class DotPlotCanvas(QWidget):
    """The picture with its two axes. ``clicked(x_bp, y_bp)``, ``hovered(x_bp, y_bp)``."""

    clicked = Signal(int, int)
    hovered = Signal(int, int)
    MARGIN_L, MARGIN_T, MARGIN_R, MARGIN_B = 78, 12, 14, 30

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumSize(360, 320)
        self.setMouseTracking(True)
        self.start = 0
        self.end = 0
        self.image: QImage | None = None
        self.message = "Nothing plotted yet."

    def set_counts(self, fwd: np.ndarray, rev: np.ndarray | None, start: int,
                   end: int) -> None:
        pal = self.palette()
        self.image = counts_image(fwd, rev, pal.color(pal.ColorRole.WindowText),
                                  QColor(REVERSE_COLOR))
        self.start, self.end = int(start), int(end)
        self.message = ""
        self.update()

    def set_message(self, text: str) -> None:
        self.image = None
        self.message = text
        self.update()

    def plot_rect(self) -> QRectF:
        side = min(self.width() - self.MARGIN_L - self.MARGIN_R,
                   self.height() - self.MARGIN_T - self.MARGIN_B)
        return QRectF(self.MARGIN_L, self.MARGIN_T, max(10, side), max(10, side))

    def bp_at(self, pos: QPointF) -> tuple[int, int] | None:
        """The bases (x, y) under a point of the widget, None outside the picture."""
        r = self.plot_rect()
        if self.image is None or not r.contains(pos) or self.end <= self.start:
            return None
        span = self.end - self.start
        x = self.start + int((pos.x() - r.left()) / r.width() * span)
        y = self.start + int((pos.y() - r.top()) / r.height() * span)
        return (min(self.end - 1, max(self.start, x)), min(self.end - 1, max(self.start, y)))

    @staticmethod
    def _ticks(a: int, b: int, n: int = 5) -> list[int]:
        span = max(1, b - a)
        raw = span / n
        mag = 10 ** int(np.floor(np.log10(raw))) if raw >= 1 else 1
        step = next((m * mag for m in (1, 2, 5, 10) if m * mag >= raw), 10 * mag)
        first = ((a + step - 1) // step) * step
        return list(range(int(first), b + 1, int(step)))

    def paintEvent(self, _event) -> None:          # noqa: N802 (Qt name)
        p = QPainter(self)
        pal = self.palette()
        text = pal.color(pal.ColorRole.WindowText)
        mid = pal.color(pal.ColorRole.Mid)
        r = self.plot_rect()
        p.fillRect(r, pal.color(pal.ColorRole.Base))
        if self.image is None:
            p.setPen(text)
            p.drawText(r, Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap,
                       self.message)
        else:
            p.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, False)
            p.drawImage(r, self.image)
            p.setPen(QPen(mid, 1))
            fm = p.fontMetrics()
            span = max(1, self.end - self.start)
            for t in self._ticks(self.start, self.end):
                f = (t - self.start) / span
                x = r.left() + f * r.width()
                y = r.top() + f * r.height()
                p.setPen(QPen(mid, 1))
                p.drawLine(QPointF(x, r.bottom()), QPointF(x, r.bottom() + 4))
                p.drawLine(QPointF(r.left() - 4, y), QPointF(r.left(), y))
                p.setPen(text)
                label = f"{t:,}"
                wlab = fm.horizontalAdvance(label)
                if x - wlab / 2 >= r.left() - 30 and x + wlab / 2 <= self.width():
                    p.drawText(QPointF(x - wlab / 2, r.bottom() + 6 + fm.ascent()), label)
                p.drawText(QPointF(r.left() - 8 - wlab, y + fm.ascent() / 2 - 1), label)
        p.setPen(QPen(mid, 1))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawRect(r)
        p.end()

    def mouseMoveEvent(self, event) -> None:       # noqa: N802 (Qt name)
        at = self.bp_at(event.position())
        if at is not None:
            self.hovered.emit(*at)

    def mousePressEvent(self, event) -> None:      # noqa: N802 (Qt name)
        if event.button() == Qt.MouseButton.LeftButton:
            at = self.bp_at(event.position())
            if at is not None:
                self.clicked.emit(*at)


class DotPlotDialog(QDialog):
    """Tools > Dot plot of the view. ``source()`` gives (name, start, end, sequence)
    of the region to plot (the selection, or what the genome view shows); ``go(bp)``
    moves the genome view."""

    def __init__(self, source, go, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Dot plot")
        self.setModal(False)
        self._source = source
        self._go = go
        self.region: tuple[str, int, int] | None = None
        self._seq = ""
        box = QVBoxLayout(self)
        row = QHBoxLayout()
        self.refresh = QPushButton("Plot the view", self)
        self.refresh.setToolTip("Plot the selected region, or the part of the sequence "
                                "the genome view shows now")
        self.refresh.clicked.connect(self.plot_view)
        row.addWidget(self.refresh)
        row.addSpacing(10)
        row.addWidget(QLabel("Word", self))
        self.word = QSpinBox(self)
        self.word.setRange(dp.MIN_WORD, dp.MAX_WORD)
        self.word.setSuffix(" bp")
        self.word.setToolTip("Bases that must be alike for a dot. Longer: fewer chance "
                             "dots, but diverged repeats fade.")
        self.word.valueChanged.connect(lambda _v: self._replot())
        row.addWidget(self.word)
        self.both = QCheckBox("Reverse strand too", self)
        self.both.setChecked(True)
        self.both.toggled.connect(lambda _on: self._replot())
        row.addWidget(self.both)
        row.addStretch(1)
        box.addLayout(row)
        self.where = QLabel("", self)
        box.addWidget(self.where)
        self.canvas = DotPlotCanvas(self)
        box.addWidget(self.canvas, 1)
        self.status = QLabel("Click a dot to go there. Forward matches are dark, "
                             "reverse-complement matches red.", self)
        self.status.setWordWrap(True)
        box.addWidget(self.status)
        self.canvas.hovered.connect(self._on_hover)
        self.canvas.clicked.connect(self._on_click)
        self.resize(640, 700)

    def plot_view(self) -> None:
        got = self._source()
        if got is None:
            self.canvas.set_message("No sequence is open.")
            self.where.setText("")
            return
        name, start, end, seq = got
        self.region = (name, start, end)
        self.where.setText(f"{name}:{start + 1:,}-{end:,}  ·  {end - start:,} bp")
        if end - start > MAX_REGION:
            self._seq = ""
            self.canvas.set_message(
                f"This region is {end - start:,} bp. The largest plotted is "
                f"{MAX_REGION:,} bp: zoom in or select a part, then press Plot the view.")
            return
        if not seq:
            self._seq = ""
            self.canvas.set_message("The bases of this region could not be read.")
            return
        self._seq = seq
        self.word.blockSignals(True)
        self.word.setValue(dp.suggested_word(len(seq)))
        self.word.blockSignals(False)
        self._replot()

    def _replot(self) -> None:
        if not self._seq or self.region is None:
            return
        _name, start, end = self.region
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            fwd, rev = dp.dot_counts(self._seq, word=self.word.value(), size=PLOT_CELLS,
                                     both_strands=self.both.isChecked())
        finally:
            QApplication.restoreOverrideCursor()
        if len(self._seq) < self.word.value():
            self.canvas.set_message("The region is shorter than the word.")
            return
        self.canvas.set_counts(fwd, rev, start, end)

    def _on_hover(self, x: int, y: int) -> None:
        self.status.setText(f"across {x + 1:,}  ·  down {y + 1:,}  ·  "
                            f"{abs(x - y):,} bp apart")

    def _on_click(self, x: int, _y: int) -> None:
        self._go(x)
