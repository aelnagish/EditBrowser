"""Tools > Genome overview: every main sequence as a bar, drawn to scale, with a
strip under it for each chosen track (features per bin, signal, methylation). A
click goes to that place.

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
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QScrollArea,
    QVBoxLayout,
    QWidget,
)

from genomebrowser.backends import overview as ov

TRACK_COLORS = ("#2e6fb7", "#d1495b", "#3a9a5c", "#c98a1b", "#7d5ba6", "#1b9e9e")
MAX_TRACKS = 6


def _fmt_len(n: int) -> str:
    if n >= 1_000_000:
        return f"{n / 1e6:.1f} Mb"
    if n >= 1_000:
        return f"{n / 1e3:.1f} kb"
    return f"{n} bp"


class OverviewCanvas(QWidget):
    """The bars and strips. ``clicked(sequence, bp)``, ``hovered(text)``."""

    clicked = Signal(str, int)
    hovered = Signal(str)
    LABEL_W, BAR_H, STRIP_H, GAP = 150, 12, 9, 12

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMouseTracking(True)
        self.sequences: list[tuple[str, int]] = []
        self.strips: list[tuple[str, QColor, dict[str, np.ndarray]]] = []   # name, colour, shades
        self.view: tuple[str, int, int] | None = None

    def set_data(self, sequences, strips, view) -> None:
        self.sequences, self.strips, self.view = list(sequences), list(strips), view
        self.setMinimumHeight(self._row_h() * max(1, len(self.sequences)) + 16)
        self.update()

    def _row_h(self) -> int:
        return self.BAR_H + self.STRIP_H * len(self.strips) + self.GAP

    def _longest(self) -> int:
        return max([length for _n, length in self.sequences] or [1])

    def _bar(self, row: int) -> QRectF:
        _name, length = self.sequences[row]
        full = max(20, self.width() - self.LABEL_W - 16)
        return QRectF(self.LABEL_W, 8 + row * self._row_h(),
                      max(2.0, full * length / self._longest()), self.BAR_H)

    def place_at(self, pos: QPointF) -> tuple[str, int] | None:
        row = int((pos.y() - 8) // self._row_h()) if self._row_h() else -1
        if not 0 <= row < len(self.sequences):
            return None
        bar = self._bar(row)
        if not bar.left() <= pos.x() <= bar.right():
            return None
        name, length = self.sequences[row]
        bp = int((pos.x() - bar.left()) / bar.width() * length)
        return name, min(length - 1, max(0, bp))

    def paintEvent(self, _event) -> None:          # noqa: N802 (Qt name)
        p = QPainter(self)
        pal = self.palette()
        text, mid = pal.color(pal.ColorRole.WindowText), pal.color(pal.ColorRole.Mid)
        fm = p.fontMetrics()
        for row, (name, length) in enumerate(self.sequences):
            bar = self._bar(row)
            p.setPen(text)
            label = fm.elidedText(name, Qt.TextElideMode.ElideMiddle, self.LABEL_W - 70)
            p.drawText(QPointF(4, bar.top() + fm.ascent() - 1), label)
            p.setPen(mid)
            size = _fmt_len(length)
            p.drawText(QPointF(self.LABEL_W - 8 - fm.horizontalAdvance(size),
                               bar.top() + fm.ascent() - 1), size)
            p.setPen(QPen(mid, 1))
            p.setBrush(pal.color(pal.ColorRole.Base))
            p.drawRoundedRect(bar, 4, 4)
            if self.view is not None and self.view[0] == name:
                x0 = bar.left() + self.view[1] / length * bar.width()
                x1 = bar.left() + self.view[2] / length * bar.width()
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(QColor(209, 73, 91, 190))
                p.drawRect(QRectF(x0, bar.top() - 2, max(2.0, x1 - x0), bar.height() + 4))
            for k, (_tname, color, values) in enumerate(self.strips):
                arr = values.get(name)
                if arr is None or not len(arr):
                    continue
                rgba = np.zeros((1, len(arr), 4), dtype=np.uint8)
                rgba[0, :, 0], rgba[0, :, 1], rgba[0, :, 2] = (color.red(), color.green(),
                                                             color.blue())
                rgba[0, :, 3] = np.where(np.isfinite(arr), 25 + 230 * np.nan_to_num(arr), 0)
                img = QImage(rgba.tobytes(), len(arr), 1, 4 * len(arr),
                             QImage.Format.Format_RGBA8888).copy()
                p.drawImage(QRectF(bar.left(), bar.bottom() + 1 + k * self.STRIP_H,
                                   bar.width(), self.STRIP_H - 1), img)
        p.end()

    def mouseMoveEvent(self, event) -> None:       # noqa: N802 (Qt name)
        at = self.place_at(event.position())
        self.hovered.emit(f"{at[0]}:{at[1] + 1:,}" if at else "")

    def mousePressEvent(self, event) -> None:      # noqa: N802 (Qt name)
        at = self.place_at(event.position())
        if at is not None and event.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit(*at)


class OverviewDialog(QDialog):
    """``chroms()`` -> [(name, length)], ``tracks()`` -> [(key, name, colour or None)],
    ``density(key, name, length, bins)`` -> values or None, ``view()`` -> (name,
    start, end) of the genome view, ``go(name, bp)`` moves it."""

    def __init__(self, chroms, tracks, density, view, go, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Genome overview")
        self.setModal(False)
        self._chroms, self._tracks, self._density = chroms, tracks, density
        self._view, self._go = view, go
        box = QHBoxLayout(self)
        left = QVBoxLayout()
        left.addWidget(QLabel(f"Shade by (up to {MAX_TRACKS})", self))
        self.track_list = QListWidget(self)
        self.track_list.setMaximumWidth(250)
        self.track_list.itemChanged.connect(lambda _it: self._changed())
        left.addWidget(self.track_list, 1)
        self.all_seqs = QCheckBox("Small sequences too", self)
        self.all_seqs.setToolTip("Also draw sequences that hold less than half a percent "
                                 f"of the genome ({ov.MAX_SEQUENCES} rows at most)")
        self.all_seqs.toggled.connect(lambda _on: self.refresh())
        left.addWidget(self.all_seqs)
        self.update_btn = QPushButton("Update", self)
        self.update_btn.clicked.connect(self.reload)
        left.addWidget(self.update_btn)
        box.addLayout(left)
        right = QVBoxLayout()
        self.legend = QLabel("", self)
        self.legend.setWordWrap(True)
        self.legend.setTextFormat(Qt.TextFormat.RichText)
        right.addWidget(self.legend)
        self.canvas = OverviewCanvas(self)
        scroll = QScrollArea(self)
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.canvas)
        right.addWidget(scroll, 1)
        self.status = QLabel("Click a place to go there.", self)
        right.addWidget(self.status)
        box.addLayout(right, 1)
        self.canvas.hovered.connect(lambda t: self.status.setText(t or "Click a place "
                                                                  "to go there."))
        self.canvas.clicked.connect(lambda name, bp: self._go(name, bp))
        self._filling = False
        self.resize(980, 560)

    def reload(self) -> None:
        """The tracks may have changed: list them again (the ticked ones stay
        ticked; nothing ticked yet: the first two)."""
        ticked = {self.track_list.item(i).data(Qt.ItemDataRole.UserRole)
                  for i in range(self.track_list.count())
                  if self.track_list.item(i).checkState() == Qt.CheckState.Checked}
        first = self.track_list.count() == 0
        self._filling = True
        self.track_list.clear()
        for k, (key, name, _color) in enumerate(self._tracks()):
            it = QListWidgetItem(name)
            it.setData(Qt.ItemDataRole.UserRole, key)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            on = (k < 2) if first else key in ticked
            it.setCheckState(Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
            self.track_list.addItem(it)
        self._filling = False
        self.refresh()

    def _changed(self) -> None:
        if not self._filling:
            self.refresh()

    def chosen(self) -> list[tuple[object, str, QColor]]:
        info = {key: (name, color) for key, name, color in self._tracks()}
        out = []
        for i in range(self.track_list.count()):
            it = self.track_list.item(i)
            key = it.data(Qt.ItemDataRole.UserRole)
            if it.checkState() == Qt.CheckState.Checked and key in info:
                name, color = info[key]
                out.append((key, name, QColor(color or TRACK_COLORS[len(out) % len(TRACK_COLORS)])))
        return out[:MAX_TRACKS]

    def refresh(self) -> None:
        seqs = ov.main_sequences(self._chroms(), everything=self.all_seqs.isChecked())
        longest = max([length for _n, length in seqs] or [1])
        strips = []
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            for key, name, color in self.chosen():
                rows = {n: self._density(key, n, length, ov.bins_for(length, longest))
                        for n, length in seqs}
                strips.append((name, color, ov.shades(rows)))
        finally:
            QApplication.restoreOverrideCursor()
        self.canvas.set_data(seqs, strips, self._view())
        total = len([c for c in self._chroms() if c[1] > 0])
        note = f"{len(seqs)} of {total:,} sequences" if len(seqs) < total else \
            f"{len(seqs)} sequences"
        swatches = "  ".join(f'<span style="color:{c.name()}">■</span> {n}'
                             for n, c, _v in strips)
        self.legend.setText(f"{note}, to scale. {swatches}" if strips else
                            f"{note}, to scale. Tick a track to shade the bars by it.")
