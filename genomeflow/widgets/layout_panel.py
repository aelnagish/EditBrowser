"""The Display section of the navigator rail: how annotation tracks are drawn.

Where labels go (on the gene, below it, or not at all), gene height, row spacing,
label size, strand colours and arrows, and whether details show on hover. One
setting for every annotation track, kept between sessions."""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtGui import QColor, QFont
from PySide6.QtWidgets import (
    QCheckBox,
    QColorDialog,
    QFormLayout,
    QHBoxLayout,
    QPushButton,
    QSizePolicy,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from genomeflow.widgets.genome_navigator import RAIL_FIELD_H, _ChevronCombo
from genomeflow.widgets.genome_tracks_view import ANN_STYLE_DEFAULT
from genomeflow.widgets.spin_boxes import NoWheelSpinBox

LABELS = (("On the gene", "on"), ("Below the gene", "below"), ("Hidden", "off"))

# Same rounded field look as Find / Density (figure 2).
_FIELD_QSS = """
QComboBox#displayCombo {
    border: 1px solid palette(midlight); border-radius: 6px;
    padding: 0px 22px 0px 8px; background: palette(base);
}
QComboBox#displayCombo:hover { border-color: #3d7be0; }
QComboBox#displayCombo:on { border-color: #3d7be0; }
QComboBox#displayCombo::drop-down {
    border: none; width: 18px; subcontrol-origin: padding;
    subcontrol-position: center right;
}
QComboBox#displayCombo::down-arrow { image: none; width: 0px; height: 0px; }
QSpinBox {
    border: 1px solid palette(midlight); border-radius: 6px;
    padding: 0px 4px; background: palette(base);
    min-height: %dpx; max-height: %dpx;
}
""" % (RAIL_FIELD_H - 2, RAIL_FIELD_H)


class _ColorButton(QToolButton):
    changed = Signal(str)

    def __init__(self, color: str, parent=None) -> None:
        super().__init__(parent)
        self.setFixedSize(36, RAIL_FIELD_H)
        self.clicked.connect(self._pick)
        self.set_color(color)

    def set_color(self, color: str) -> None:
        self.color = color
        self.setStyleSheet(
            f"QToolButton {{ background: {color}; border: 1px solid palette(mid);"
            f" border-radius: 6px; }}")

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
        box.setSpacing(6)
        form = QFormLayout()
        form.setContentsMargins(0, 0, 0, 0)
        form.setHorizontalSpacing(8)
        form.setVerticalSpacing(6)
        self.label = _ChevronCombo(self)
        self.label.setObjectName("displayCombo")
        self.label.setFixedHeight(RAIL_FIELD_H)
        sf = QFont(self.label.font())
        sf.setPointSizeF(max(8.0, sf.pointSizeF() - 1.5))
        self.label.setFont(sf)
        for text, key in LABELS:
            self.label.addItem(text, key)
        form.addRow("Label", self.label)
        self.label_pt = self._spin(5, 16, " pt")
        form.addRow("Label size", self.label_pt)
        self.model_h = self._spin(4, 40, " px")
        form.addRow("Gene height", self.model_h)
        self.gap = self._spin(0, 30, " px")
        form.addRow("Row spacing", self.gap)
        colors = QHBoxLayout()
        self.forward = _ColorButton(ANN_STYLE_DEFAULT["forward"], self)
        self.reverse = _ColorButton(ANN_STYLE_DEFAULT["reverse"], self)
        from genomeflow.widgets.track_item_popup import HoverTipBinder

        self._hints = HoverTipBinder(self)
        self._hints.bind(self.forward, "Genes on the + strand")
        self._hints.bind(self.reverse, "Genes on the − strand")
        for b in (self.forward, self.reverse):
            b.changed.connect(lambda _c: self._emit())
            colors.addWidget(b)
        colors.addStretch(1)
        form.addRow("Strand + / −", colors)
        box.addLayout(form)
        self.arrows = QCheckBox("Strand arrows", self)
        self.arrows.toggled.connect(lambda _on: self._emit())
        box.addWidget(self.arrows)
        self.hover_info = QCheckBox("Show details on hover", self)
        self.hover_info.toggled.connect(lambda _on: self._emit())
        box.addWidget(self.hover_info)
        reset_row = QHBoxLayout()
        reset_row.setContentsMargins(0, 0, 0, 0)
        # Same native Fusion button as gene-editor Undo (not the compact toolbar style).
        reset = QPushButton("Restore", self)
        reset.setObjectName("displayRestore")
        reset.setAutoDefault(False)
        reset.setDefault(False)
        reset.clicked.connect(lambda: (self.set_style(ANN_STYLE_DEFAULT), self._emit()))
        reset_row.addWidget(reset)
        reset_row.addStretch(1)
        box.addLayout(reset_row)
        self.label.currentIndexChanged.connect(lambda _i: self._emit())
        for w in (self, self.label):
            w.setSizePolicy(QSizePolicy.Policy.Ignored, w.sizePolicy().verticalPolicy())
        self.setStyleSheet(_FIELD_QSS)
        self.set_style(style or ANN_STYLE_DEFAULT)

    def _spin(self, lo: int, hi: int, suffix: str) -> NoWheelSpinBox:
        s = NoWheelSpinBox(self)
        s.setRange(lo, hi)
        s.setSuffix(suffix)
        s.setFixedHeight(RAIL_FIELD_H)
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
