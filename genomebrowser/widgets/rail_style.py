"""Small building blocks in the navigator rail's own look, for the sections other parts
add to it (Gene editor, Team): rounded field-height buttons, a blue primary button,
blue header links, a segmented switch, flat lists and tables, and muted notes.

Everything here follows the Genome / Tracks / Find sections: 22 px rounded fields, the
panel font 1.5 pt smaller inside fields, #3d7be0 for focus and links, muted grey for
secondary text, and no boxes around lists."""

from __future__ import annotations

from PySide6.QtCore import QEvent, Qt, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QAbstractItemView,
    QButtonGroup,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QListWidget,
    QPushButton,
    QSizePolicy,
    QTableWidget,
    QToolButton,
    QWidget,
)

from genomebrowser.widgets.genome_navigator import RAIL_FIELD_H, _SCROLLBAR_QSS, _palette_colors

ACCENT = "#3d7be0"
ACCENT_HOVER = "#2f6bd0"
RED = "#d6452f"
AMBER = "#c77700"
GREEN = "#1e9e5a"
VIOLET = "#7a5bd3"


def small_font(w: QWidget, less: float = 1.5) -> QFont:
    """The rail's field font: the panel font a little smaller."""
    f = QFont(w.font())
    f.setPointSizeF(max(8.0, (f.pointSizeF() or 12.0) - less))
    return f


def muted(w: QWidget) -> str:
    return _palette_colors(w)[2].name()


def is_dark(w: QWidget) -> bool:
    return _palette_colors(w)[0].lightness() < 128


def note(text: str, parent: QWidget, *, wrap: bool = True, small: bool = True) -> QLabel:
    """Secondary text in the muted grey of the rail's counts and hints."""
    lab = QLabel(text, parent)
    lab.setWordWrap(wrap)
    lab.setStyleSheet(f"color: {muted(parent)};")
    if small:
        lab.setFont(small_font(parent))
    lab.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
    lab.setMinimumWidth(0)
    return lab


def subhead(text: str, parent: QWidget) -> QLabel:
    """A small heading inside a section (e.g. "Teammates"), muted and semi-bold."""
    lab = QLabel(text, parent)
    f = small_font(parent, 2.0)
    f.setWeight(QFont.Weight.DemiBold)
    lab.setFont(f)
    lab.setStyleSheet(f"color: {muted(parent)};")
    return lab


class ElidedButton(QPushButton):
    """A button that may be narrower than its text: the text starts at its beginning
    and its middle gives way to "…" (so a file name keeps its start and its ending),
    instead of being centred and cut on both sides. ``full_text()`` is the whole text."""

    PAD = 28          # the style's button margins, padding and border on both sides

    def __init__(self, text: str = "", parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._full = ""
        self.setText(text)

    def setText(self, text: str) -> None:          # noqa: N802 (Qt name)
        self._full = text
        self._elide()

    def full_text(self) -> str:
        return self._full

    def resizeEvent(self, event) -> None:          # noqa: N802 (Qt name)
        super().resizeEvent(event)
        self._elide()

    def changeEvent(self, event) -> None:          # noqa: N802 (Qt name)
        super().changeEvent(event)
        if event.type() in (QEvent.Type.FontChange, QEvent.Type.StyleChange):
            self._elide()

    def _elide(self) -> None:
        full = getattr(self, "_full", "")     # a change event can come before __init__ ends
        room = max(10, self.width() - self.PAD)
        QPushButton.setText(self, self.fontMetrics().elidedText(
            full, Qt.TextElideMode.ElideMiddle, room))


def button(text: str, parent: QWidget, *, primary: bool = False,
           expand: bool = True, elide: bool = False) -> QPushButton:
    """A rail button: field height, rounded, the field font. ``primary``: blue.
    ``elide``: a text longer than the button is shortened in the middle ("…")."""
    b = ElidedButton(text, parent) if elide else QPushButton(text, parent)
    b.setObjectName("railPrimary" if primary else "railButton")
    b.setAutoDefault(False)
    b.setDefault(False)
    b.setFont(small_font(parent))
    b.setFixedHeight(RAIL_FIELD_H + (4 if primary else 0))
    b.setCursor(Qt.CursorShape.PointingHandCursor)
    b.setMinimumWidth(0)
    if expand:
        b.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
    return b


def icon_button(text: str, parent: QWidget, width: int = 26) -> QToolButton:
    """A square-ish rail button for an arrow or a symbol (‹ › ↶ ⋯)."""
    b = QToolButton(parent)
    b.setObjectName("railIcon")
    b.setText(text)
    b.setFixedSize(width, RAIL_FIELD_H)
    b.setCursor(Qt.CursorShape.PointingHandCursor)
    return b


def link(text: str, parent: QWidget, height: int = 24) -> QToolButton:
    """A blue text button for a section header, like Bookmarks' "+ Add (B)"."""
    b = QToolButton(parent)
    b.setText(text)
    b.setAutoRaise(True)
    b.setFixedHeight(height)
    b.setCursor(Qt.CursorShape.PointingHandCursor)
    b.setStyleSheet(
        f"QToolButton {{ color: {ACCENT}; border: none; padding: 0px 2px; margin: 0px; }}"
        "QToolButton:disabled { color: palette(mid); }")
    return b


def more_button(parent: QWidget, height: int = 24) -> QToolButton:
    """The ⋯ menu button of a section header."""
    b = QToolButton(parent)
    b.setText("⋯")
    b.setAutoRaise(True)
    b.setFixedHeight(height)
    b.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
    b.setCursor(Qt.CursorShape.PointingHandCursor)
    b.setStyleSheet("QToolButton { border: none; padding: 0px 4px; margin: 0px; }"
                    "QToolButton::menu-indicator { image: none; width: 0px; }")
    return b


def dot(color: str, parent: QWidget, size: int = 8) -> QLabel:
    d = QLabel(parent)
    d.setFixedSize(size, size)
    d.setStyleSheet(f"background: {color}; border-radius: {size // 2}px;")
    return d


def chip(parent: QWidget) -> QLabel:
    """A small rounded status label (Approved, Needs review…); ``set_chip`` colours it."""
    c = QLabel(parent)
    c.setFont(small_font(parent, 2.5))
    c.setAlignment(Qt.AlignmentFlag.AlignCenter)
    c.setFixedHeight(18)
    c.hide()
    return c


def set_chip(c: QLabel, text: str, color: str) -> None:
    c.setText(text)
    c.setVisible(bool(text))
    c.setStyleSheet(f"QLabel {{ color: {color}; border: 1px solid {color};"
                    " border-radius: 9px; padding: 0px 7px; }")


class Segmented(QFrame):
    """A row of choices, one picked, in a rounded track (like a macOS segmented
    control). ``changed(index)``."""

    changed = Signal(int)

    def __init__(self, labels: list[str], parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("railSegmented")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(2, 2, 2, 2)
        lay.setSpacing(2)
        self.group = QButtonGroup(self)
        self.group.setExclusive(True)
        self.buttons: list[QToolButton] = []
        for i, text in enumerate(labels):
            b = QToolButton(self)
            b.setObjectName("railSegment")
            b.setText(text)
            b.setCheckable(True)
            b.setFont(small_font(self))
            b.setFixedHeight(RAIL_FIELD_H - 2)
            b.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
            b.setCursor(Qt.CursorShape.PointingHandCursor)
            self.group.addButton(b, i)
            lay.addWidget(b, 1)
            self.buttons.append(b)
        self.buttons[0].setChecked(True)
        self.group.idClicked.connect(self.changed)
        track = "rgba(255,255,255,0.08)" if is_dark(self) else "rgba(0,0,0,0.06)"
        self.setStyleSheet(
            f"QFrame#railSegmented {{ background: {track}; border-radius: 7px; }}"
            "QToolButton#railSegment { border: none; border-radius: 5px; padding: 0px 4px;"
            " background: transparent; }"
            "QToolButton#railSegment:hover { background: rgba(127,127,127,0.12); }"
            "QToolButton#railSegment:checked { background: palette(base);"
            " border: 1px solid palette(midlight); }")

    def current(self) -> int:
        return self.group.checkedId()

    def set_current(self, i: int) -> None:
        self.buttons[i].setChecked(True)

    def set_text(self, i: int, text: str) -> None:
        self.buttons[i].setText(text)


def flat_list(w: QListWidget) -> None:
    """A list with no frame on the panel background; rows highlight on hover."""
    w.setFrameShape(QFrame.Shape.NoFrame)
    w.setFont(small_font(w))
    w.setVerticalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)
    w.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
    w.setWordWrap(True)
    w.setTextElideMode(Qt.TextElideMode.ElideMiddle)
    w.setStyleSheet(
        "QListWidget { background: transparent; border: none; outline: 0; }"
        "QListWidget::item { border-radius: 5px; padding: 2px 4px; }"
        "QListWidget::item:hover { background: palette(alternate-base); }"
        "QListWidget::item:selected { background: rgba(61,123,224,0.16);"
        " color: palette(text); }")


def flat_table(w: QTableWidget, row_h: int = 20) -> None:
    """A table in the rail's look: a thin rounded frame, muted header, no grid."""
    w.setFont(small_font(w))
    w.setShowGrid(False)
    w.setAlternatingRowColors(True)
    w.verticalHeader().setDefaultSectionSize(row_h)
    w.setVerticalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)
    w.setHorizontalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)
    head = w.horizontalHeader()
    head.setFont(small_font(w, 2.5))
    head.setDefaultAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
    head.setHighlightSections(False)
    head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
    w.verticalHeader().setFont(small_font(w, 2.5))
    m = muted(w)
    w.setStyleSheet(
        "QTableWidget { border: 1px solid palette(midlight); border-radius: 6px;"
        " background: palette(base); outline: 0; }"
        "QTableWidget::item { padding: 0px 4px; border: none; }"
        "QTableWidget::item:selected { background: rgba(61,123,224,0.18);"
        " color: palette(text); }"
        f"QHeaderView::section {{ background: transparent; color: {m}; border: none;"
        " border-bottom: 1px solid palette(midlight); padding: 2px 4px; }"
        "QTableCornerButton::section { background: transparent; border: none; }")


# Buttons of the rail sections (set once on the section's top widget).
RAIL_QSS = f"""
QPushButton#railButton, QToolButton#railIcon {{
    border: 1px solid palette(midlight); border-radius: 6px;
    padding: 0px 3px; background: palette(base);
}}
QToolButton#railIcon {{ padding: 0px; }}
QPushButton#railButton:hover, QToolButton#railIcon:hover {{ border-color: {ACCENT}; }}
QPushButton#railButton:pressed, QToolButton#railIcon:pressed {{
    border-color: {ACCENT}; background: rgba(61,123,224,0.10);
}}
QPushButton#railButton:disabled, QToolButton#railIcon:disabled {{
    color: palette(mid); border-color: palette(midlight); background: transparent;
}}
QToolButton#railIcon::menu-indicator {{ image: none; width: 0px; }}
QPushButton#railPrimary {{
    border: none; border-radius: 6px; padding: 0px 10px;
    background: {ACCENT}; color: white; font-weight: 600;
}}
QPushButton#railPrimary:hover {{ background: {ACCENT_HOVER}; }}
QPushButton#railPrimary:pressed {{ background: #2a5fb8; }}
QPushButton#railPrimary:disabled {{ background: palette(midlight); color: palette(mid); }}
QLineEdit {{
    border: 1px solid palette(midlight); border-radius: 6px;
    padding: 0px 8px; background: palette(base);
}}
QLineEdit:focus {{ border-color: {ACCENT}; }}
QComboBox#railCombo {{
    border: 1px solid palette(midlight); border-radius: 6px;
    padding: 0px 22px 0px 8px; background: palette(base);
}}
QComboBox#railCombo:hover, QComboBox#railCombo:on {{ border-color: {ACCENT}; }}
QComboBox#railCombo::drop-down {{
    subcontrol-origin: padding; subcontrol-position: center right;
    width: 20px; border: none; background: transparent;
}}
QComboBox#railCombo::down-arrow {{ image: none; width: 0px; height: 0px; }}
""" + _SCROLLBAR_QSS


def combo(parent: QWidget):
    """The rail's rounded combo with a thin chevron (as Density of / Find in)."""
    from genomebrowser.widgets.genome_navigator import _ChevronCombo

    c = _ChevronCombo(parent)
    c.setObjectName("railCombo")
    c.setFixedHeight(RAIL_FIELD_H)
    c.setFont(small_font(parent))
    return c
