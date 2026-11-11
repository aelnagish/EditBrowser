"""Details card for a read or feature clicked in a genome-browser track.

A small floating card (closes when clicking elsewhere or pressing Esc) with the
record's fields in two columns and buttons to copy the name, the sequence or all
the details. Hover tips use the same rounded white card (``HoverCard``).
"""

from __future__ import annotations

from PySide6.QtCore import QPoint, QRectF, Qt
from PySide6.QtGui import QColor, QGuiApplication, QPainter, QPen
from PySide6.QtWidgets import (
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QScrollArea,
    QVBoxLayout,
    QWidget,
)

from genomeflow.backends import alignment_style as style

MAX_ROWS_H = 360
MAX_W = 460
HOVER_MAX_W = 640          # track name + path tip (wraps long paths)
HOVER_DETAIL_W = 520       # read / junction tip — keep strand counts on one line


def _card_chrome(widget: QWidget) -> tuple[QColor, QColor, str]:
    """Fill, border, and muted text colour for the rounded white card."""
    pal = widget.palette()
    base = pal.color(pal.ColorRole.Base)
    dark = base.lightness() < 128
    border = "#3a3f47" if dark else "#d5d9e0"
    muted = "#9aa3ad" if dark else "#6b7480"
    return QColor(base), QColor(border), muted


def _paint_rounded_card(widget: QWidget, fill: QColor, edge: QColor) -> None:
    p = QPainter(widget)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setPen(QPen(edge, 1))
    p.setBrush(fill)
    p.drawRoundedRect(QRectF(widget.rect()).adjusted(0.5, 0.5, -0.5, -0.5), 8, 8)
    p.end()


def _place_card(widget: QWidget, global_pos: QPoint) -> None:
    widget.adjustSize()
    screen = QGuiApplication.screenAt(global_pos) or QGuiApplication.primaryScreen()
    area = screen.availableGeometry()
    x = min(global_pos.x() + 12, area.right() - widget.width() - 4)
    y = global_pos.y() + 12
    if y + widget.height() > area.bottom():
        y = max(area.top(), global_pos.y() - widget.height() - 12)
    widget.move(max(area.left(), x), y)
    widget.show()


class HoverCard(QFrame):
    """Hover tip with the same title / subtitle / key–value layout as TrackItemPopup.

    Drawn as a child of the viewport (not a ToolTip window), so it stays inside
    the app and never floats above other applications.
    """

    MAX_BODY_ROWS = 10

    def __init__(self, rows: list[tuple[str, str]] | None = None, *,
                 lines: list[str] | None = None, track_name: str = "",
                 footer: str | None = None, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground)
        self.setObjectName("trackHoverCard")
        fill, edge, muted = _card_chrome(self)
        self._card = (fill, edge)
        self.rows = list(rows or ())
        self.lines = list(lines or ())
        self._key = (tuple(self.rows), tuple(self.lines), track_name, footer)
        self.setStyleSheet(f"""
            QLabel#title {{ font-weight: 600; font-size: 13px; }}
            QLabel#plain {{ font-weight: 400; font-size: 12px; }}
            QLabel#sub {{ color: {muted}; font-size: 11px; }}
            QLabel.key {{ color: {muted}; }}
            QLabel#footer {{ color: {muted}; font-size: 11px; }}
        """)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(14, 12, 14, 10)
        outer.setSpacing(4)

        # Track-name hover: plain left-aligned lines; wrap to multiple lines at max width
        # (never elide — long names / paths stay fully readable). Soft breaks after
        # / and _ so Qt can wrap paths that have no spaces.
        if self.lines:
            for i, text in enumerate(self.lines):
                wrapable = (str(text).replace("/", "/\u200b").replace("\\", "\\\u200b")
                            .replace("_", "_\u200b"))
                lab = QLabel(wrapable, self)
                lab.setObjectName("plain")
                lab.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
                lab.setWordWrap(True)
                lab.setMaximumWidth(HOVER_MAX_W)
                lab.setMinimumWidth(min(HOVER_MAX_W, 420))
                if i > 0:
                    lab.setStyleSheet(f"color: {muted}; font-size: 11px; font-weight: 400;")
                outer.addWidget(lab)
            if footer:
                foot = QLabel(footer, self)
                foot.setObjectName("footer")
                outer.addWidget(foot)
            return

        detail_w = HOVER_DETAIL_W
        # Word-wrapped QLabels shrink under adjustSize; pin the card so strand
        # counts (and similar) stay on one line instead of wrapping early.
        self.setMinimumWidth(detail_w)
        self.setMaximumWidth(detail_w)
        title_text = self.rows[0][1] if self.rows else "Item"
        title = QLabel(title_text, self)
        # Junction / position-only tips: plain weight (not a bold name).
        first_key = self.rows[0][0] if self.rows else ""
        title.setObjectName("plain" if first_key == "Position" else "title")
        title.setWordWrap(True)
        title.setMaximumWidth(detail_w)
        outer.addWidget(title)

        # Read hover: row 1 is muted subtitle (position). Junction: Position is the
        # title already — Strand / Support stay in the grid.
        body_start = 1
        if len(self.rows) > 1 and self.rows[1][0] in ("Position", "Track", ""):
            sub_text = self.rows[1][1]
            if track_name and self.rows[1][0] != "Position":
                sub_text = " · ".join(p for p in (sub_text, track_name) if p)
            if sub_text:
                sub = QLabel(sub_text, self)
                sub.setObjectName("sub")
                sub.setWordWrap(True)
                sub.setMaximumWidth(detail_w)
                outer.addWidget(sub)
            body_start = 2
        elif track_name:
            body_start = 1

        body = QWidget()
        grid = QGridLayout(body)
        grid.setContentsMargins(0, 4, 0, 0)
        grid.setHorizontalSpacing(14)
        grid.setVerticalSpacing(3)
        val_w = detail_w - 120
        for r, (k, v) in enumerate(self.rows[body_start:body_start + self.MAX_BODY_ROWS]):
            key = QLabel(k, body)
            key.setProperty("class", "key")
            key.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignTop)
            val = QLabel(v, body)
            # Wrap only intentional multi-line values (Support); single-line
            # Strand / Flags stay unbroken.
            multiline = "\n" in str(v)
            val.setWordWrap(multiline)
            val.setMaximumWidth(val_w)
            if multiline:
                val.setMinimumWidth(val_w)
            grid.addWidget(key, r, 0)
            grid.addWidget(val, r, 1)
        grid.setColumnStretch(1, 1)
        outer.addWidget(body)
        if footer:
            foot = QLabel(footer, self)
            foot.setObjectName("footer")
            outer.addWidget(foot)

    def show_at(self, global_pos: QPoint) -> None:
        """Place near ``global_pos``, clipped to the parent (viewport) if any."""
        self.adjustSize()
        parent = self.parentWidget()
        if parent is None:
            _place_card(self, global_pos)
            return
        local = parent.mapFromGlobal(global_pos)
        x = local.x() + 12
        y = local.y() + 12
        if x + self.width() > parent.width() - 4:
            x = max(0, parent.width() - self.width() - 4)
        if y + self.height() > parent.height() - 4:
            y = max(0, local.y() - self.height() - 12)
        self.move(max(0, x), max(0, y))
        self.show()
        self.raise_()

    def paintEvent(self, event) -> None:  # noqa: N802
        fill, edge = self._card
        _paint_rounded_card(self, fill, edge)


class TrackItemPopup(QFrame):
    def __init__(self, item, *, track_name: str = "", chrom: str = "", fetch=None,
                 parent: QWidget | None = None) -> None:
        """``fetch(start, end)`` reads the reference: features (and alignments without
        their own bases) then copy their sequence from it."""
        super().__init__(parent, Qt.WindowType.Popup | Qt.WindowType.FramelessWindowHint)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        # only the rounded card is painted: no square window behind its corners
        self.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground)
        self.setObjectName("trackItemPopup")
        self.item = item
        self.rows = style.details(item, chrom=chrom)
        self.chrom = chrom
        fill, edge, muted = _card_chrome(self)
        self._card = (fill, edge)
        self.setStyleSheet(f"""
            QLabel#title {{ font-weight: 600; font-size: 13px; }}
            QLabel#sub {{ color: {muted}; font-size: 11px; }}
            QLabel.key {{ color: {muted}; }}
            QPushButton {{ padding: 3px 10px; }}
        """)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(14, 12, 14, 10)
        outer.setSpacing(6)

        title_text = self.rows[0][1] if self.rows else "Item"
        title = QLabel(title_text, self)
        title.setObjectName("title")
        title.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        title.setMaximumWidth(MAX_W)
        title.setWordWrap(True)
        outer.addWidget(title)
        sub_parts = [r[1] for r in self.rows[1:2]]
        if track_name:
            sub_parts.append(track_name)
        sub_text = " · ".join(sub_parts)
        sub = QLabel(self)
        sub.setObjectName("sub")
        # long file names are shortened in the middle so the card stays narrow
        sub.setText(sub.fontMetrics().elidedText(sub_text, Qt.TextElideMode.ElideMiddle,
                                                 MAX_W))
        if sub.text() != sub_text:
            sub.setToolTip(sub_text)
        self.sub = sub
        outer.addWidget(sub)

        body = QWidget()
        grid = QGridLayout(body)
        grid.setContentsMargins(0, 4, 0, 0)
        grid.setHorizontalSpacing(14)
        grid.setVerticalSpacing(3)
        for r, (k, v) in enumerate(self.rows[2:]):
            key = QLabel(k, body)
            key.setProperty("class", "key")
            key.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignTop)
            val = QLabel(v, body)
            val.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            val.setWordWrap(True)
            val.setMaximumWidth(360)
            grid.addWidget(key, r, 0)
            grid.addWidget(val, r, 1)
        grid.setColumnStretch(1, 1)
        scroll = QScrollArea(self)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setWidget(body)
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setStyleSheet("QScrollArea { background: transparent; }")
        body.setStyleSheet("background: transparent;")
        body.adjustSize()
        scroll.setMinimumWidth(min(480, body.sizeHint().width() + 16))
        scroll.setFixedHeight(min(MAX_ROWS_H, body.sizeHint().height() + 6))
        outer.addWidget(scroll)

        buttons = QHBoxLayout()
        buttons.setSpacing(6)
        self.copy_name = QPushButton("Copy name", self)
        self.copy_name.clicked.connect(lambda: self._copy(getattr(item, "name", "") or ""))
        buttons.addWidget(self.copy_name)
        seq = getattr(item, "seq", "") or ""
        self.copy_seq = QPushButton("Copy sequence", self)
        self.fetch = fetch
        if seq:
            self.copy_seq.setToolTip("The read's bases")
            self.copy_seq.clicked.connect(lambda: self._copy(seq))
        elif fetch is not None:
            choices = style.feature_sequences(item, fetch)
            strand = " (reverse complement)" if getattr(item, "strand", "+") == "-" else ""
            if len(choices) == 1:
                self.copy_seq.setToolTip(f"Reference bases of the feature{strand}")
                self.copy_seq.clicked.connect(lambda: self._copy_feature("genomic"))
            else:
                from PySide6.QtWidgets import QMenu

                self.copy_seq.setText("Copy sequence ▾")
                menu = QMenu(self.copy_seq)
                for key, label, n in choices:
                    menu.addAction(f"{label} ({n:,} bp){strand}",
                                   lambda k=key: self._copy_feature(k))
                self.copy_seq.clicked.connect(
                    lambda: menu.exec(self.copy_seq.mapToGlobal(
                        self.copy_seq.rect().bottomLeft())))
                self.seq_menu = menu
        else:
            self.copy_seq.setEnabled(False)
            self.copy_seq.setToolTip("No bases: the file has no sequence for it and the "
                                     "reference is not loaded")
        buttons.addWidget(self.copy_seq)
        self.copy_all = QPushButton("Copy details", self)
        self.copy_all.clicked.connect(lambda: self._copy(self.details_text()))
        buttons.addWidget(self.copy_all)
        buttons.addStretch(1)
        outer.addLayout(buttons)

    def details_text(self) -> str:
        return "\n".join(f"{k}\t{v}" for k, v in self.rows)

    def feature_fasta(self, kind: str = "genomic") -> str:
        seq = style.feature_sequence(self.item, self.fetch, kind)
        name = getattr(self.item, "name", "") or "feature"
        suffix = {"genomic": "", "spliced": " spliced", "cds": " CDS"}.get(kind, "")
        lines = [seq[i:i + 60] for i in range(0, len(seq), 60)]
        it = self.item
        where = f"{self.chrom}:{it.start + 1}-{it.end}({getattr(it, 'strand', '+') or '+'})"
        return f">{name}{suffix} {where}\n" + "\n".join(lines) + "\n"

    def _copy_feature(self, kind: str) -> None:
        self._copy(self.feature_fasta(kind))

    def _copy(self, text: str) -> None:
        QGuiApplication.clipboard().setText(text)
        self.close()

    def show_at(self, global_pos: QPoint) -> None:
        _place_card(self, global_pos)

    def paintEvent(self, event) -> None:  # noqa: N802
        # the card itself: rounded, the window around its corners stays transparent
        fill, edge = self._card
        _paint_rounded_card(self, fill, edge)

    def keyPressEvent(self, event) -> None:
        if event.key() == Qt.Key.Key_Escape:
            self.close()
            return
        super().keyPressEvent(event)
