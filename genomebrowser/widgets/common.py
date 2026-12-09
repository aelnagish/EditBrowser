"""Small building blocks of the browser: toolbar controls, sections, feature drawing."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QPainter, QPolygonF
from PySide6.QtWidgets import (
    QFormLayout,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSizePolicy,
    QSlider,
    QTextBrowser,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from genomebrowser.backends.features import SequenceFeature, pack_feature_display_rows

ANNOTATION_SELECT_BUTTON_RENDERED_WIDTH = 64
ANNOTATION_FIT_BUTTON_RENDERED_WIDTH = 37
ZOOM_CONTROL_HEIGHT = 20          # − / + (synced under the locus chips)
ZOOM_SLIDER_HEIGHT = 20
ANNOTATION_ZOOM_SLIDER_WIDTH = 120
OVERVIEW_SELECT_FIT_HEIGHT = 20   # Select / Fit / Mark fallback before chip sync
_ZOOM_BTN_SIDE = ZOOM_CONTROL_HEIGHT

# background of each base in the sequence rows
NUCLEOTIDE_COLORS = {
    "A": "#00C800",
    "C": "#7040E8",
    "G": "#707070",
    "T": "#F06090",
    "U": "#F06090",
    "N": "#F0C000",
    "X": "#F0C000",
    "-": "#FFFFFF",
    **{letter: "#FFFFFF" for letter in "IRYWSMKBHDV"},
}


def nucleotide_base_color_map() -> dict[str, tuple[str, str]]:
    """Base -> (background, text) hex colours; text is black or white, whichever reads."""
    out = {}
    for base, bg in NUCLEOTIDE_COLORS.items():
        c = QColor(bg)
        light = 0.299 * c.red() + 0.587 * c.green() + 0.114 * c.blue()
        out[base] = (bg, "#000000" if light > 140 else "#ffffff")
    return out


def _pack_feature_rows(
    features: list[SequenceFeature],
    *,
    split_by_source: bool = True,
) -> tuple[list[int], int]:
    return pack_feature_display_rows(features, split_by_source=split_by_source)


class ReportView(QTextBrowser):
    """The Report tab: a mapping run's HTML report."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setOpenExternalLinks(True)

    def load_html_file(self, path: Path) -> None:
        self.setHtml(Path(path).read_text(encoding="utf-8", errors="replace"))


def style_compact_button(btn: QPushButton, height: int | None = None) -> None:
    """Toolbar push button (Select, Fit, Mark, …); ``height`` matches the left chips."""
    h = max(16, int(height or OVERVIEW_SELECT_FIT_HEIGHT))
    btn.setFixedHeight(h)
    btn.setStyleSheet(
        "QPushButton { border: 1px solid palette(mid); border-radius: 4px;"
        " background: palette(base); padding: 0px 8px; margin: 0px;"
        f" min-height: {h}px; max-height: {h}px; }}"
        "QPushButton:hover { background: palette(midlight); }"
        "QPushButton:pressed { background: palette(mid); }"
        "QPushButton:disabled { color: palette(mid); }"
    )


def make_overview_zoom_button(text: str, parent: QWidget) -> QToolButton:
    """Square −/+ control aligned with the overview zoom slider."""
    return _make_overview_zoom_button(text, parent)


def _make_overview_zoom_button(text: str, parent: QWidget) -> QToolButton:
    """Square −/+ control aligned with the overview zoom slider."""
    btn = QToolButton(parent)
    btn.setText(text)
    btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
    btn.setAutoRaise(False)
    btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
    side = int(_ZOOM_BTN_SIDE)
    btn.setFixedSize(side, side)
    btn.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
    btn.setStyleSheet("QToolButton { padding: 0px; margin: 0px; }")
    return btn


def apply_annotation_zoom_slider_style(slider: QSlider) -> None:
    """Accent groove + small circular thumb for the annotation map zoom slider."""
    from genomebrowser.ui.theme_mode import load_accent_color

    accent = load_accent_color()
    slider.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)
    slider.setStyleSheet(
        f"""
        QSlider#annotationZoomSlider::groove:horizontal {{
            border: 1px solid palette(mid);
            background: palette(base);
            height: 4px;
            border-radius: 2px;
        }}
        QSlider#annotationZoomSlider::sub-page:horizontal {{
            background: {accent};
            border: 1px solid {accent};
            height: 4px;
            border-radius: 2px;
        }}
        QSlider#annotationZoomSlider::add-page:horizontal {{
            background: palette(mid);
            border: 1px solid palette(mid);
            height: 4px;
            border-radius: 2px;
        }}
        QSlider#annotationZoomSlider::handle:horizontal {{
            background: {accent};
            border: 1px solid palette(text);
            width: 10px;
            height: 10px;
            margin: -4px 0;
            border-radius: 5px;
        }}
        QSlider#annotationZoomSlider::handle:horizontal:hover {{
            background: {accent};
            border: 1px solid palette(highlight);
        }}
        """
    )


def _draw_directed_feature(
    painter: QPainter,
    rect: QRectF,
    color: QColor,
    *,
    forward: bool,
    label: str = "",
    label_point_size: int = 7,
) -> None:
    """Draw a feature bar with a directional arrowhead on the leading end."""
    if rect.width() < 2 or rect.height() < 2:
        return
    arrow_w = min(rect.height() * 0.9, max(4.0, rect.width() * 0.18))
    body = QRectF(rect)
    if forward:
        tip_x = rect.right()
        base_x = rect.right() - arrow_w
        body.setRight(base_x)
        arrow = QPolygonF(
            [
                QPointF(tip_x, rect.center().y()),
                QPointF(base_x, rect.top()),
                QPointF(base_x, rect.bottom()),
            ]
        )
    else:
        tip_x = rect.left()
        base_x = rect.left() + arrow_w
        body.setLeft(base_x)
        arrow = QPolygonF(
            [
                QPointF(tip_x, rect.center().y()),
                QPointF(base_x, rect.top()),
                QPointF(base_x, rect.bottom()),
            ]
        )
    painter.setPen(Qt.PenStyle.NoPen)
    painter.setBrush(color)
    if body.width() > 0.5:
        painter.drawRect(body)
    painter.drawPolygon(arrow)
    pt = max(0, min(24, int(label_point_size)))
    if label and pt > 0 and rect.width() > 28:
        painter.setPen(QColor("#ffffff"))
        label_font = QFont(painter.font())
        label_font.setPointSize(pt)
        painter.setFont(label_font)
        text_rect = rect.adjusted(3, 0, -3, 0)
        if not forward:
            text_rect = text_rect.adjusted(arrow_w * 0.4, 0, 0, 0)
        else:
            text_rect = text_rect.adjusted(0, 0, -arrow_w * 0.4, 0)
        painter.drawText(text_rect, Qt.AlignmentFlag.AlignVCenter, label)


class _CollapsibleSection(QWidget):
    """Section title matching Annotations headers; click (or left arrow) to expand."""

    expandedChanged = Signal(bool)

    def __init__(
        self,
        title: str,
        parent: QWidget | None = None,
        *,
        expanded: bool = True,
    ) -> None:
        super().__init__(parent)
        self.setMinimumWidth(0)
        self._expanded = bool(expanded)
        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        # Match tree Display rail: compact header ↔ body / collapsed rows.
        root.setSpacing(3)

        self._header = QWidget(self)
        self._header.setObjectName("annotationSectionHeader")
        self._header.setCursor(Qt.CursorShape.PointingHandCursor)
        self._header.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed
        )
        header_row = QHBoxLayout(self._header)
        header_row.setContentsMargins(0, 0, 0, 0)
        header_row.setSpacing(6)

        self._arrow = QLabel(self._header)
        self._arrow.setFixedWidth(12)
        self._arrow.setAlignment(
            Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
        )
        self._title = QLabel(title, self._header)
        # Regular weight — same as tree Display section headers.
        self._title.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred
        )
        arrow_font = self._arrow.font()
        # 3/4 of the title size (half was too small; 3/2 of that).
        arrow_font.setPointSizeF(max(6.0, self._title.font().pointSizeF() * 0.75))
        self._arrow.setFont(arrow_font)
        # Arrow on the left of the title (Display / Annotation / Find / Others).
        header_row.addWidget(self._arrow, 0)
        header_row.addWidget(self._title, 1)
        self._sync_arrow()
        self._header.mousePressEvent = self._on_header_pressed  # type: ignore[method-assign]
        root.addWidget(self._header)

        self._body = QWidget(self)
        self._body_layout = QVBoxLayout(self._body)
        self._body_layout.setContentsMargins(0, 0, 0, 0)
        self._body_layout.setSpacing(3)
        self._body.setVisible(self._expanded)
        root.addWidget(self._body)

    def body_layout(self) -> QVBoxLayout:
        return self._body_layout

    def add_widget(self, widget: QWidget) -> None:
        self._body_layout.addWidget(widget)

    def add_layout(self, layout: QHBoxLayout | QVBoxLayout | QFormLayout | QGridLayout) -> None:
        self._body_layout.addLayout(layout)

    def is_expanded(self) -> bool:
        return self._expanded

    def set_expanded(self, expanded: bool, *, notify: bool = True) -> None:
        expanded = bool(expanded)
        if expanded == self._expanded:
            return
        self._expanded = expanded
        self._body.setVisible(expanded)
        self._sync_arrow()
        if notify:
            self.expandedChanged.emit(expanded)

    def _sync_arrow(self) -> None:
        # Left side disclosure: ▼ expanded, ▶ collapsed.
        self._arrow.setText("▼" if self._expanded else "▶")

    def _on_header_pressed(self, event) -> None:  # noqa: ANN001
        if event.button() == Qt.MouseButton.LeftButton:
            self.set_expanded(not self._expanded)
        event.accept()



MENU_TEXT_PX = 340          # a file or track name in a menu is at most this wide


def menu_name(menu, text: str, width: int = MENU_TEXT_PX) -> str:
    """A long file or track name for a menu item, shortened in the middle with "…"
    so the menu keeps a moderate width (qian); give the item the full name as its
    tooltip. "&" is doubled so it is not read as a shortcut mark."""
    from PySide6.QtGui import QFontMetrics

    short = QFontMetrics(menu.font()).elidedText(text, Qt.TextElideMode.ElideMiddle, width)
    return short.replace("&", "&&")
