"""Tools > Tandem repeat in the view: the monomers of a satellite array, each
monomer's identity to the consensus, and the higher-order repeat if there is one.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QGuiApplication, QPainter, QPen
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from genomebrowser.backends import tandem as td

LOW_COLOR, HIGH_COLOR = QColor("#d1495b"), QColor("#2e6fb7")


def identity_color(value: float, low: float) -> QColor:
    """Red at the lowest identity of the array, blue at 100 %."""
    f = 0.0 if low >= 1.0 else max(0.0, min(1.0, (value - low) / (1.0 - low)))
    return QColor(round(LOW_COLOR.red() + f * (HIGH_COLOR.red() - LOW_COLOR.red())),
                  round(LOW_COLOR.green() + f * (HIGH_COLOR.green() - LOW_COLOR.green())),
                  round(LOW_COLOR.blue() + f * (HIGH_COLOR.blue() - LOW_COLOR.blue())))


class IdentityStrip(QWidget):
    """One bar per monomer along the array: its height and colour are the monomer's
    identity to the consensus. ``clicked(index)``, ``hovered(index)``."""

    clicked = Signal(int)
    hovered = Signal(int)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(90)
        self.setMouseTracking(True)
        self.result: td.TandemResult | None = None

    def set_result(self, result: td.TandemResult | None) -> None:
        self.result = result
        self.update()

    def _area(self) -> QRectF:
        return QRectF(44, 8, max(10, self.width() - 54), max(10, self.height() - 26))

    def _floor(self) -> float:
        r = self.result
        low = float(np.min(r.identity)) if r is not None and len(r.identity) else 0.0
        return min(low, 0.9)                      # the axis starts at 90 % or lower

    def index_at(self, x: float) -> int | None:
        r = self.result
        if r is None or r.copies == 0:
            return None
        a = self._area()
        span = max(1, r.array_end - r.array_start)
        bp = r.array_start + (x - a.left()) / a.width() * span
        if bp < r.array_start or bp >= r.array_end:
            return None
        return int(min(r.copies - 1, max(0, np.searchsorted(r.bounds, bp, side="right") - 1)))

    def paintEvent(self, _event) -> None:          # noqa: N802 (Qt name)
        p = QPainter(self)
        pal = self.palette()
        a = self._area()
        p.fillRect(a, pal.color(pal.ColorRole.Base))
        r = self.result
        text = pal.color(pal.ColorRole.WindowText)
        if r is not None and r.copies:
            low = self._floor()
            span = max(1, r.array_end - r.array_start)
            p.setPen(Qt.PenStyle.NoPen)
            for (s, e), ident in zip(r.monomers(), r.identity.tolist()):
                x0 = a.left() + (s - r.array_start) / span * a.width()
                x1 = a.left() + (e - r.array_start) / span * a.width()
                h = a.height() * max(0.03, (ident - low) / max(1e-9, 1.0 - low))
                p.setBrush(identity_color(ident, float(np.min(r.identity))))
                p.drawRect(QRectF(x0, a.bottom() - h, max(1.0, x1 - x0 - 0.5), h))
            p.setPen(text)
            fm = p.fontMetrics()
            p.drawText(QPointF(2, a.top() + fm.ascent()), "100 %")
            p.drawText(QPointF(2, a.bottom()), f"{100 * low:.0f} %")
        p.setPen(QPen(pal.color(pal.ColorRole.Mid), 1))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawRect(a)
        p.end()

    def mouseMoveEvent(self, event) -> None:       # noqa: N802 (Qt name)
        i = self.index_at(event.position().x())
        if i is not None:
            self.hovered.emit(i)

    def mousePressEvent(self, event) -> None:      # noqa: N802 (Qt name)
        i = self.index_at(event.position().x())
        if i is not None and event.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit(i)


class LagChart(QWidget):
    """Mean identity between monomers 1, 2, 3… apart. A higher-order repeat of k
    monomers stands out as bars at k, 2k, 3k."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(90)
        self.profile = np.zeros(0)
        self.hor: int | None = None

    def set_profile(self, profile: np.ndarray, hor: int | None) -> None:
        self.profile, self.hor = np.asarray(profile, dtype=float), hor
        self.update()

    def paintEvent(self, _event) -> None:          # noqa: N802 (Qt name)
        p = QPainter(self)
        pal = self.palette()
        a = QRectF(44, 8, max(10, self.width() - 54), max(10, self.height() - 26))
        p.fillRect(a, pal.color(pal.ColorRole.Base))
        vals = self.profile[1:] if len(self.profile) > 1 else np.zeros(0)
        ok = np.isfinite(vals)
        text = pal.color(pal.ColorRole.WindowText)
        if ok.any():
            low = min(0.9, float(np.nanmin(vals)) - 0.02)
            n = int(np.flatnonzero(ok)[-1]) + 1
            w = a.width() / n
            fm = p.fontMetrics()
            for k in range(n):
                if not ok[k]:
                    continue
                lag = k + 1
                h = a.height() * max(0.02, (vals[k] - low) / max(1e-9, 1.0 - low))
                on = self.hor is not None and lag % self.hor == 0
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(HIGH_COLOR if on else pal.color(pal.ColorRole.Mid))
                p.drawRect(QRectF(a.left() + k * w + 0.5, a.bottom() - h, max(1.0, w - 1), h))
                if lag == 1 or on or (self.hor is None and lag % 5 == 0):
                    p.setPen(text)
                    lab = str(lag)
                    p.drawText(QPointF(a.left() + k * w + (w - fm.horizontalAdvance(lab)) / 2,
                                       a.bottom() + fm.ascent() + 2), lab)
            p.setPen(text)
            p.drawText(QPointF(2, a.top() + fm.ascent()), "100 %")
            p.drawText(QPointF(2, a.bottom()), f"{100 * low:.0f} %")
        p.setPen(QPen(pal.color(pal.ColorRole.Mid), 1))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawRect(a)
        p.end()


def summary_text(r: td.TandemResult) -> str:
    mean = 100 * float(np.mean(r.identity)) if len(r.identity) else 0.0
    parts = [f"Monomer {r.period:,} bp", f"{r.copies:,} copies",
             f"array {r.array_end - r.array_start:,} bp",
             f"mean identity to the consensus {mean:.1f} %"]
    if r.hor:
        parts.append(f"higher-order repeat of {r.hor} monomers ({r.hor * r.period:,} bp)")
    else:
        parts.append("no higher-order repeat")
    return " · ".join(parts)


class TandemDialog(QDialog):
    """``source()`` gives (name, start, end, sequence) of the region; ``go(a, b)``
    shows a range of the sequence in the genome view."""

    def __init__(self, source, go, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Tandem repeat")
        self.setModal(False)
        self._source, self._go = source, go
        self.region: tuple[str, int, int] | None = None
        self.result: td.TandemResult | None = None
        box = QVBoxLayout(self)
        row = QHBoxLayout()
        self.refresh = QPushButton("Analyse the view", self)
        self.refresh.setToolTip("Look for a tandem repeat in the selected region, or in "
                                "what the genome view shows now")
        self.refresh.clicked.connect(self.analyse_view)
        row.addWidget(self.refresh)
        self.where = QLabel("", self)
        row.addWidget(self.where, 1)
        box.addLayout(row)
        self.summary = QLabel("", self)
        self.summary.setWordWrap(True)
        box.addWidget(self.summary)
        box.addWidget(QLabel("Each monomer's identity to the consensus, along the array "
                             "(click one to go there)", self))
        self.strip = IdentityStrip(self)
        box.addWidget(self.strip, 1)
        box.addWidget(QLabel("Identity between monomers this many apart", self))
        self.lags = LagChart(self)
        box.addWidget(self.lags, 1)
        box.addWidget(QLabel("Consensus monomer", self))
        self.consensus = QPlainTextEdit(self)
        self.consensus.setReadOnly(True)
        self.consensus.setMaximumHeight(90)
        box.addWidget(self.consensus)
        self.status = QLabel("", self)
        box.addWidget(self.status)
        foot = QHBoxLayout()
        self.copy = QPushButton("Copy consensus", self)
        self.copy.clicked.connect(
            lambda: QGuiApplication.clipboard().setText(self.consensus.toPlainText()))
        self.save = QPushButton("Save monomers as BED…", self)
        self.save.clicked.connect(self.save_bed)
        foot.addWidget(self.copy)
        foot.addWidget(self.save)
        foot.addStretch(1)
        box.addLayout(foot)
        self.strip.hovered.connect(self._on_hover)
        self.strip.clicked.connect(self._on_click)
        self._show(None, "")
        self.resize(760, 560)

    def _show(self, result: td.TandemResult | None, message: str) -> None:
        self.result = result
        self.strip.set_result(result)
        self.lags.set_profile(result.lag_identity if result else np.zeros(0),
                              result.hor if result else None)
        self.summary.setText(summary_text(result) if result else message)
        self.consensus.setPlainText(result.consensus if result else "")
        self.copy.setEnabled(result is not None)
        self.save.setEnabled(result is not None)
        self.status.setText("")

    def analyse_view(self) -> None:
        got = self._source()
        if got is None:
            self.region = None
            self.where.setText("")
            self._show(None, "No sequence is open.")
            return
        name, start, end, seq = got
        self.region = (name, start, end)
        self.where.setText(f"{name}:{start + 1:,}-{end:,}  ·  {end - start:,} bp")
        if end - start > td.MAX_REGION:
            self._show(None, f"This region is {end - start:,} bp. The longest analysed is "
                             f"{td.MAX_REGION:,} bp: zoom in or select the array.")
            return
        if not seq:
            self._show(None, "The bases of this region could not be read.")
            return
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            result = td.analyse(seq)
        except td.TandemError as exc:
            self._show(None, str(exc))
            return
        finally:
            QApplication.restoreOverrideCursor()
        self._show(result, "")

    def _monomer(self, i: int) -> tuple[int, int] | None:
        if self.result is None or self.region is None or not 0 <= i < self.result.copies:
            return None
        s, e = self.result.monomers()[i]
        return self.region[1] + s, self.region[1] + e

    def _on_hover(self, i: int) -> None:
        at = self._monomer(i)
        if at is not None:
            self.status.setText(
                f"monomer {i + 1} of {self.result.copies:,} · {at[0] + 1:,}-{at[1]:,} · "
                f"{at[1] - at[0]:,} bp · {100 * float(self.result.identity[i]):.1f} % identity")

    def _on_click(self, i: int) -> None:
        at = self._monomer(i)
        if at is not None:
            self._go(*at)

    def save_bed(self) -> None:
        if self.result is None or self.region is None:
            return
        name, start, _end = self.region
        path, _ = QFileDialog.getSaveFileName(
            self, "Save the monomers", f"{name}_{start + 1}_monomers.bed",
            "BED (*.bed);;All files (*)")
        if not path:
            return
        try:
            Path(path).write_text(td.monomers_as_bed(self.result, name, start),
                                  encoding="utf-8")
        except OSError as exc:
            QMessageBox.warning(self, "Save BED", f"Could not write {path}:\n{exc}")
