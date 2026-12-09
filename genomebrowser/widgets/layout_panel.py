"""The Display section of the navigator rail: how annotation tracks are drawn, and
how far a sideways scroll may run ahead of the drawn reads.

Where labels go (on the gene, below it, or not at all), gene height, row spacing,
label size, strand colours and arrows, and whether details show on hover. One
setting for every annotation track, kept between sessions."""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor, QFont
from PySide6.QtWidgets import (
    QCheckBox,
    QColorDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSizePolicy,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from genomebrowser.widgets.genome_navigator import (RAIL_FIELD_H, _ChevronCombo, _palette_colors,
                                                 _small_font)
from genomebrowser.widgets.genome_tracks_view import ANN_STYLE_DEFAULT, DEFAULT_COVERAGE_SCALE
from genomebrowser.widgets.spin_boxes import NoWheelSpinBox

LABELS = (("On the gene", "on"), ("Below the gene", "below"), ("Hidden", "off"))
COVERAGE_SCALES = (("Log", "log"), ("Linear", "linear"))
SCROLL_READS_DEFAULT = 60     # % of the read columns in view drawn before a scroll goes on
READ_WINDOW_KB_DEFAULT = 200  # Reads up to: the widest view (kb) that shows reads
MAX_READS_K_DEFAULT = 1000    # Max reads: thousands of reads one view may hold
MISMATCH_KB_DEFAULT = 200     # Mismatches: widest view (kb) marking mismatches
INDEL_OVER_DEFAULT = 5        # Insertions / Deletions: drawn when longer than this (bp)
READ_MARKS_DEFAULT = {"mismatches": True, "window_kb": MISMATCH_KB_DEFAULT,
                      "insertions": True, "ins_over": INDEL_OVER_DEFAULT,
                      "gaps": True, "gap_over": INDEL_OVER_DEFAULT}

DISPLAY_HELP = (
    "<b>Scheme</b> (Colours): Classic, or Colour-blind safe (readable with red-green and "
    "blue-yellow colour blindness): base colours and a magenta insertion that never "
    "look alike or like a read colour, softer TE colours; strand and read colours stay "
    "the same (reads have fixed colours in both, as IGV). In both, "
    "a gene's curation state is a shape: ○ approved, ✕ a check fails, ⊗ approved "
    "although one fails, □ needs review, △ reads suggest another isoform."
    "<br><b>Label</b>: where gene and feature names go: on the gene, below it, or hidden."
    "<br><b>Label size</b>: the size of those names."
    "<br><b>Gene height</b>: how tall a gene or feature bar is."
    "<br><b>Row spacing</b>: the gap between rows of an annotation track."
    "<br><b>Strand + / −</b>: the colours of genes on the + and − strand in the "
    "editing track. Click one to change it."
    "<br><b>Scroll wait</b>: scrolling sideways at read zoom waits until this share "
    "of the read columns in view has its read tiles. 100 %: never a column without "
    "its reads (scrolling slows to the bake speed); 0 %: never waits. This does not "
    "thin which reads are packed — only how far you may scroll ahead of drawn tiles."
    "<br><b>Reads up to</b>: the widest view that shows reads and splice junctions "
    "from reads. Wider views show the coverage only."
    "<br><b>Max reads</b>: the most reads one view may hold, in thousands, counting "
    "every read in view (also those in rows below the track's height). Deep places "
    "reach it sooner and say \u201cToo many reads at this width\u201d: zoom in there."
    "<br><b>Mismatches</b>: how wide a view may be and still mark mismatches on the "
    "reads (one pixel, coloured by base). Close: only from 2 bp per pixel on expanded "
    "reads. Turn marks on or off from the BAM track's right-click menu."
    "<br><b>Insertions</b>: only insertions longer than this size are marked (orange). "
    "On/off is on the track menu."
    "<br><b>Gaps</b>: deletions and splice junctions longer than this size are "
    "highlighted (a dark line with the length). Shorter ones stay open. On/off is on the "
    "track menu."
    "<br><b>Coverage</b>: Log or Linear for the coverage tracks (the bigWig Show "
    "coverage adds) and BAM coverage. Log keeps low depth visible next to high "
    "peaks; the numbers are always real depth. Each track can also be set from its "
    "own menu (Scale)."
    "<br><b>Strand arrows</b>: chevrons along features showing their strand."
    "<br><b>Show details on hover</b>: a card with a feature's or read's details "
    "when the pointer rests on it."
    "<br><b>Restore</b>: every Display setting back to its default.")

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
    scrollReadsChanged = Signal(int)   # % (see SCROLL_READS_DEFAULT)
    coverageScaleChanged = Signal(str)  # "log" | "linear"
    readLimitsChanged = Signal(int, int)   # widest view (kb), max reads (thousands)
    marksChanged = Signal(dict)   # Show mismatches / insertions, Mismatches kb, Min indel
    colorSchemeChanged = Signal(str)   # genomebrowser.ui.palette scheme name

    def __init__(self, style: dict | None = None, parent=None) -> None:
        super().__init__(parent)
        self._filling = False
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(4)
        muted = _palette_colors(self)[2].name()
        self._muted = muted
        # top: Restore defaults and ? on the right (like Sort on Bookmarks); then the
        # settings in small groups: Genes, Reads, Hover
        self._top_row = QHBoxLayout()
        self._top_row.setContentsMargins(0, 0, 0, 0)
        box.addLayout(self._top_row)
        from genomebrowser.ui import palette

        _colours, form_c = self._group(box, "Colours")
        self.color_scheme = _ChevronCombo(self)
        self.color_scheme.setObjectName("displayCombo")
        self.color_scheme.setFixedHeight(RAIL_FIELD_H)
        for key, text in palette.SCHEMES:
            self.color_scheme.addItem(text, key)
        self.color_scheme.setCurrentIndex(
            max(0, self.color_scheme.findData(palette.current())))
        self.color_scheme.currentIndexChanged.connect(
            lambda _i: None if self._filling else self.colorSchemeChanged.emit(
                str(self.color_scheme.currentData())))
        form_c.addRow("Scheme", self.color_scheme)
        genes, form_g = self._group(box, "Genes")
        reads, form_r = self._group(box, "Reads")
        form = form_g
        self.label = _ChevronCombo(self)
        self.label.setObjectName("displayCombo")
        self.label.setFixedHeight(RAIL_FIELD_H)
        sf = QFont(self.label.font())
        sf.setPointSizeF(max(8.0, sf.pointSizeF() - 1.5))
        self.label.setFont(sf)
        self.color_scheme.setFont(sf)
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
        from genomebrowser.widgets.track_item_popup import HoverTipBinder

        self._hints = HoverTipBinder(self)
        self._hints.bind(
            self.color_scheme,
            "Colour-blind safe: colours that stay apart with red-green and blue-yellow "
            "colour blindness (bases, magenta insertions, TE, Team). "
            "Curation states are shapes in both: ○ approved, ✕ problem, □ needs "
            "review, △ more isoforms.")
        self._hints.bind(self.forward, "Genes on the + strand")
        self._hints.bind(self.reverse, "Genes on the − strand")
        for b in (self.forward, self.reverse):
            b.changed.connect(lambda _c: self._emit())
            colors.addWidget(b)
        colors.addStretch(1)
        form.addRow("Strand + / −", colors)
        self.arrows = QCheckBox("Strand arrows", self)
        self.arrows.toggled.connect(lambda _on: self._emit())
        form.addRow("", self.arrows)
        form = form_r
        self.scroll_reads = NoWheelSpinBox(self)
        self.scroll_reads.setRange(0, 100)
        self.scroll_reads.setSingleStep(10)
        self.scroll_reads.setSuffix(" %")
        self.scroll_reads.setFixedHeight(RAIL_FIELD_H)
        self.scroll_reads.setValue(SCROLL_READS_DEFAULT)
        self.scroll_reads.valueChanged.connect(
            lambda v: None if self._filling else self.scrollReadsChanged.emit(int(v)))
        self._hints.bind(
            self.scroll_reads,
            "Scrolling sideways at read zoom waits until this share of the read "
            "columns in view has its tiles. 100 %: never a blank read column "
            "(scroll follows bake speed); 0 %: never waits. Does not change how "
            "many reads are packed in a still view.")
        form.addRow("Scroll wait", self.scroll_reads)
        self.read_window = NoWheelSpinBox(self)
        self.read_window.setRange(10, 1000)
        self.read_window.setSingleStep(50)
        self.read_window.setSuffix(" kb")
        self.read_window.setFixedHeight(RAIL_FIELD_H)
        self.read_window.setValue(READ_WINDOW_KB_DEFAULT)
        self._hints.bind(
            self.read_window,
            "The widest view that shows reads and splice junctions from reads. "
            "Wider views show the coverage only. Wide views of many reads scroll "
            "more slowly.")
        form.addRow("Reads up to", self.read_window)
        self.max_reads = NoWheelSpinBox(self)
        self.max_reads.setRange(100, 10_000)
        self.max_reads.setSingleStep(250)
        self.max_reads.setSuffix(" k")
        self.max_reads.setFixedHeight(RAIL_FIELD_H)
        self.max_reads.setValue(MAX_READS_K_DEFAULT)
        self._hints.bind(
            self.max_reads,
            "The most reads one view may hold, in thousands (all reads in view, also "
            "those in rows below the track's height). Where there are more, zoom in "
            "to see them: deep places show reads only in narrower views.")
        form.addRow("Max reads", self.max_reads)
        for spin in (self.read_window, self.max_reads):
            spin.valueChanged.connect(
                lambda _v: None if self._filling else self.readLimitsChanged.emit(
                    int(self.read_window.value()), int(self.max_reads.value())))
        self.coverage_scale = _ChevronCombo(self)
        self.coverage_scale.setObjectName("displayCombo")
        self.coverage_scale.setFixedHeight(RAIL_FIELD_H)
        self.coverage_scale.setFont(sf)
        for text, key in COVERAGE_SCALES:
            self.coverage_scale.addItem(text, key)
        self.coverage_scale.setCurrentIndex(
            max(0, self.coverage_scale.findData(DEFAULT_COVERAGE_SCALE)))
        self.coverage_scale.currentIndexChanged.connect(
            lambda _i: None if self._filling else self.coverageScaleChanged.emit(
                str(self.coverage_scale.currentData())))
        self._hints.bind(
            self.coverage_scale,
            "How coverage is scaled: the coverage bigWig tracks Show coverage adds "
            "and the coverage of BAM tracks. Log keeps low depth visible when peaks "
            "are high; Linear matches real depth. The numbers on the track are always "
            "real depth. Each track can also be set from its own menu (Scale).")
        form.addRow("Coverage", self.coverage_scale)
        # marks on the reads: thresholds only (on/off is the BAM track's right-click)
        _marks, form_m = self._group(box, "Marks on reads")

        def threshold_row(label: str, spin, hint: str) -> None:
            spin.setFixedHeight(RAIL_FIELD_H)
            self._hints.bind(spin, hint)
            spin.valueChanged.connect(lambda _v: self._emit_marks())
            form_m.addRow(label, spin)

        self.mismatch_window = NoWheelSpinBox(self)
        self.mismatch_window.setRange(0, 1000)
        self.mismatch_window.setSingleStep(50)
        self.mismatch_window.setPrefix("up to ")
        self.mismatch_window.setSuffix(" kb")
        self.mismatch_window.setSpecialValueText("Not show")
        self.mismatch_window.setValue(MISMATCH_KB_DEFAULT)
        threshold_row(
            "Mismatches", self.mismatch_window,
            "Mismatches are marked in views up to this wide (a pixel coloured by "
            "base). 0 (Not show): no mismatches at any zoom. Turn marks on or off "
            "per track from the BAM track's right-click menu.")
        self.ins_over = NoWheelSpinBox(self)
        self.ins_over.setRange(0, 10_000)
        self.ins_over.setPrefix("> ")
        self.ins_over.setSuffix(" bp")
        self.ins_over.setValue(INDEL_OVER_DEFAULT)
        threshold_row(
            "Insertions", self.ins_over,
            "Only insertions longer than this are marked (orange tick whenever "
            "reads are shown; the length number appears when zoomed in closer). "
            "0: every one. On/off is on the track menu.")
        self.gap_over = NoWheelSpinBox(self)
        self.gap_over.setRange(0, 100_000)
        self.gap_over.setPrefix("> ")
        self.gap_over.setSuffix(" bp")
        self.gap_over.setValue(INDEL_OVER_DEFAULT)
        threshold_row(
            "Gaps", self.gap_over,
            "Deletions and splice junctions longer than this are highlighted as a "
            "dark line with their length. "
            "On/off is on the track menu.")
        _hover, form_h = self._group(box, "Hover")
        self.hover_info = QCheckBox("Show details on hover", self)
        self.hover_info.toggled.connect(lambda _on: self._emit())
        form_h.addRow(self.hover_info)
        del genes, reads
        reset_row = self._top_row
        # a small grey text button, as Sort on Bookmarks and Genome
        reset = QPushButton("Restore defaults", self)
        reset.setObjectName("displayRestore")
        reset.setAutoDefault(False)
        reset.setDefault(False)
        reset.setFont(_small_font(reset.font()))
        reset.setCursor(Qt.CursorShape.PointingHandCursor)
        reset.setStyleSheet(
            f"QPushButton#displayRestore {{ color: {muted}; border: none; padding: 0px;"
            " background: transparent; }"
            "QPushButton#displayRestore:hover { color: #3d7be0; }")
        reset.clicked.connect(lambda: (
            self.set_style(ANN_STYLE_DEFAULT), self._emit(),
            self.scroll_reads.setValue(SCROLL_READS_DEFAULT),
            self.set_read_limits(READ_WINDOW_KB_DEFAULT, MAX_READS_K_DEFAULT),
            self.readLimitsChanged.emit(READ_WINDOW_KB_DEFAULT, MAX_READS_K_DEFAULT),
            self.set_marks(READ_MARKS_DEFAULT),
            self.marksChanged.emit(dict(READ_MARKS_DEFAULT)),
            self.set_coverage_scale(DEFAULT_COVERAGE_SCALE),
            self.coverageScaleChanged.emit(DEFAULT_COVERAGE_SCALE)))
        from genomebrowser.widgets import help_button

        self.help = help_button.make_help_popup_button(
            self, "Display", "What each Display setting does",
            lambda: help_button.show_help_message(self.window(), "Display", DISPLAY_HELP))
        reset_row.addStretch(1)
        reset_row.addWidget(reset, 0, Qt.AlignmentFlag.AlignVCenter)
        reset_row.addSpacing(6)
        reset_row.addWidget(self.help, 0, Qt.AlignmentFlag.AlignVCenter)
        self.label.currentIndexChanged.connect(lambda _i: self._emit())
        # Prefer shrinking the fields, not the labels (Ignored clipped "Mismatches"
        # and the other left-hand names when the rail was tight).
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        self.label.setSizePolicy(QSizePolicy.Policy.Ignored,
                                 self.label.sizePolicy().verticalPolicy())
        label_w = 0
        for form in self._forms:
            for r in range(form.rowCount()):
                item = form.itemAt(r, QFormLayout.ItemRole.LabelRole)
                lab = item.widget() if item is not None else None
                if isinstance(lab, QLabel):
                    lab.setStyleSheet(f"color: {muted};")
                    lab.setMinimumWidth(lab.sizeHint().width())
                    label_w = max(label_w, lab.minimumWidth())
        if label_w:
            self.setMinimumWidth(label_w + 120)
        self.setStyleSheet(_FIELD_QSS)
        self.set_style(style or ANN_STYLE_DEFAULT)

    def _group(self, box: QVBoxLayout, title: str) -> tuple[QLabel, QFormLayout]:
        """A small grey group title, then its settings: muted labels on the left."""
        head = QLabel(title, self)
        hf = _small_font(head.font())
        hf.setWeight(QFont.Weight.DemiBold)
        head.setFont(hf)
        head.setStyleSheet(f"color: {self._muted};")
        if box.count() > 1:
            box.addSpacing(6)
        box.addWidget(head)
        form = QFormLayout()
        form.setContentsMargins(0, 0, 0, 0)
        form.setHorizontalSpacing(8)
        form.setVerticalSpacing(4)
        form.setLabelAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
        form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        box.addLayout(form)
        self._forms = getattr(self, "_forms", []) + [form]
        return head, form

    def set_scroll_reads(self, pct: int) -> None:
        self._filling = True
        try:
            self.scroll_reads.setValue(int(pct))
        finally:
            self._filling = False

    def set_read_limits(self, window_kb: int, max_reads_k: int) -> None:
        self._filling = True
        try:
            self.read_window.setValue(int(window_kb))
            self.max_reads.setValue(int(max_reads_k))
        finally:
            self._filling = False

    def marks(self) -> dict:
        """Display thresholds for marks; on/off lives on each BAM track's menu."""
        return {"mismatches": True,
                "window_kb": int(self.mismatch_window.value()),
                "insertions": True,
                "ins_over": int(self.ins_over.value()),
                "gaps": True,
                "gap_over": int(self.gap_over.value())}

    def _emit_marks(self) -> None:
        if not self._filling:
            self.marksChanged.emit(self.marks())

    def set_marks(self, marks: dict) -> None:
        m = {**READ_MARKS_DEFAULT, **(marks or {})}
        self._filling = True
        try:
            self.mismatch_window.setValue(int(m["window_kb"]))
            self.ins_over.setValue(int(m["ins_over"]))
            self.gap_over.setValue(int(m["gap_over"]))
        finally:
            self._filling = False

    def set_color_scheme(self, name: str) -> None:
        self._filling = True
        try:
            i = self.color_scheme.findData(name)
            if i >= 0:
                self.color_scheme.setCurrentIndex(i)
        finally:
            self._filling = False

    def set_coverage_scale(self, scale: str) -> None:
        self._filling = True
        try:
            i = self.coverage_scale.findData(scale)
            if i >= 0:
                self.coverage_scale.setCurrentIndex(i)
        finally:
            self._filling = False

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
