"""The Display section of the navigator rail: how annotation tracks are drawn.

Where the names go (on the model, below it, or not at all), the model height, the space
between rows, the name size, the strand colours and arrows, and whether feature hover
info is shown. One setting for every annotation track, kept between sessions."""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QCheckBox,
    QColorDialog,
    QComboBox,
    QFormLayout,
    QHBoxLayout,
    QPushButton,
    QSizePolicy,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from genomeflow.widgets.genome_tracks_view import ANN_STYLE_DEFAULT
from genomeflow.widgets.spin_boxes import NoWheelSpinBox

LABELS = (("On the model", "on"), ("Below the model", "below"), ("Hidden", "off"))


class _ColorButton(QToolButton):
    changed = Signal(str)

    def __init__(self, color: str, parent=None) -> None:
        super().__init__(parent)
        self.setFixedSize(36, 18)
        self.clicked.connect(self._pick)
        self.set_color(color)

    def set_color(self, color: str) -> None:
        self.color = color
        self.setStyleSheet(f"QToolButton {{ background: {color}; border: 1px solid "
                           "palette(mid); border-radius: 3px; }")

    def _pick(self) -> None:
        got = QColorDialog.getColor(QColor(self.color), self, "Colour")
        if got.isValid():
            self.set_color(got.name())
            self.changed.emit(self.color)


class LayoutPanel(QWidget):
    """Emits ``styleChanged`` with the whole style whenever a setting changes."""

    styleChanged = Signal(dict)

    def __init__(self, style: dict | None = None, parent=None) -> None:
        super().__init__(parent)
        self._filling = False
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        form = QFormLayout()
        form.setContentsMargins(0, 0, 0, 0)
        form.setHorizontalSpacing(8)
        form.setVerticalSpacing(6)
        self.label = QComboBox(self)
        for text, key in LABELS:
            self.label.addItem(text, key)
        form.addRow("Names", self.label)
        self.model_h = self._spin(4, 40, " px")
        form.addRow("Model height", self.model_h)
        self.gap = self._spin(0, 30, " px")
        form.addRow("Row spacing", self.gap)
        self.label_pt = self._spin(5, 16, " pt")
        form.addRow("Name size", self.label_pt)
        colors = QHBoxLayout()
        self.forward = _ColorButton(ANN_STYLE_DEFAULT["forward"], self)
        self.forward.setToolTip("Genes on the + strand")
        self.reverse = _ColorButton(ANN_STYLE_DEFAULT["reverse"], self)
        self.reverse.setToolTip("Genes on the − strand")
        for b in (self.forward, self.reverse):
            b.changed.connect(lambda _c: self._emit())
            colors.addWidget(b)
        colors.addStretch(1)
        form.addRow("Strand + / −", colors)
        box.addLayout(form)
        self.arrows = QCheckBox("Strand arrows", self)
        self.arrows.toggled.connect(lambda _on: self._emit())
        box.addWidget(self.arrows)
        self.hover_info = QCheckBox("Show feature info on hover", self)
        self.hover_info.toggled.connect(lambda _on: self._emit())
        box.addWidget(self.hover_info)
        reset = QPushButton("Reset to defaults", self)
        reset.clicked.connect(lambda: (self.set_style(ANN_STYLE_DEFAULT), self._emit()))
        box.addWidget(reset)
        self.label.currentIndexChanged.connect(lambda _i: self._emit())
        for w in (self, self.label):
            w.setSizePolicy(QSizePolicy.Policy.Ignored, w.sizePolicy().verticalPolicy())
        self.set_style(style or ANN_STYLE_DEFAULT)

    def _spin(self, lo: int, hi: int, suffix: str) -> NoWheelSpinBox:
        s = NoWheelSpinBox(self)
        s.setRange(lo, hi)
        s.setSuffix(suffix)
        s.valueChanged.connect(lambda _v: self._emit())
        return s

    def set_style(self, style: dict) -> None:
        st = {**ANN_STYLE_DEFAULT, **style}
        self._filling = True
        try:
            self.label.setCurrentIndex(max(0, self.label.findData(st["label"])))
            self.model_h.setValue(int(st["model_h"]))
            self.gap.setValue(int(st["gap"]))
            self.label_pt.setValue(int(st["label_pt"]))
            self.forward.set_color(st["forward"])
            self.reverse.set_color(st["reverse"])
            self.arrows.setChecked(bool(st["arrows"]))
            self.hover_info.setChecked(bool(st["hover_info"]))
        finally:
            self._filling = False

    def style(self) -> dict:
        return {"label": self.label.currentData(), "model_h": self.model_h.value(),
                "gap": self.gap.value(), "label_pt": self.label_pt.value(),
                "forward": self.forward.color, "reverse": self.reverse.color,
                "arrows": self.arrows.isChecked(),
                "hover_info": self.hover_info.isChecked()}

    def _emit(self) -> None:
        if not self._filling:
            self.styleChanged.emit(self.style())
