"""Details card for a read or feature clicked in a genome-browser track.

A small floating card (closes when clicking elsewhere or pressing Esc) with the
record's fields in two columns and buttons to copy the name, the sequence or all
the details. Hover tips use the same rounded white card (``HoverCard``).
"""

from __future__ import annotations

import textwrap

from PySide6.QtCore import QEvent, QObject, QPoint, QRectF, Qt, QTimer
from PySide6.QtGui import QColor, QCursor, QFont, QFontMetrics, QGuiApplication, QPainter, QPen
from PySide6.QtWidgets import (
    QApplication,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QVBoxLayout,
    QWidget,
)

from genomeflow.backends import alignment_style as style

MAX_ROWS_H = 360
MAX_W = 460
HOVER_MAX_W = 640          # track name + path tip (wraps long paths)
HOVER_DETAIL_W = 320       # read tip — wrap Flags / Mate; stay compact
HOVER_JUNCTION_W = 400     # junction tip — strand counts + multi-line reads
HOVER_HINT_W = 300         # short control hints (+ Add, ⋯, section heads, …)
# Bookmark / find tips: max width = a full locus as in figure 2 (name above, place below).
HOVER_LOCUS_SAMPLE = "scaffold_6:1,358,014–1,359,823"
HOVER_HINT_DELAY_MS = 450  # dwell before control hint cards
HOVER_VALUE_MAX_LINES = 2  # Flags etc.: wrap, then stop (click popup has the rest)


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


def limit_hover_value(text: str, *, max_width: int, font: QFont | None = None,
                      max_lines: int = HOVER_VALUE_MAX_LINES) -> str:
    """Wrap a hover value to ``max_width`` (pixel-measured); keep at most ``max_lines``, then ….

    Prefers breaks after ``, `` (Flags lists). Used so QLabel can show fixed lines
    without word-wrap painting through the next grid row.
    """
    text = str(text or "")
    if not text or max_lines < 1 or max_width < 12:
        return text
    fm = QFontMetrics(font or QFont())
    if fm.horizontalAdvance(text) <= max_width:
        return text

    def _fit(s: str) -> str:
        if fm.horizontalAdvance(s) <= max_width:
            return s
        ell = "…"
        while s and fm.horizontalAdvance(s + ell) > max_width:
            s = s[:-1].rstrip(" ,;")
        return (s + ell) if s else ell

    rows: list[str] = []
    parts = text.split(", ")
    if len(parts) > 1:
        cur = parts[0]
        rest = parts[1:]
        for i, part in enumerate(rest):
            trial = f"{cur}, {part}"
            if fm.horizontalAdvance(trial) <= max_width:
                cur = trial
                continue
            rows.append(_fit(cur) if fm.horizontalAdvance(cur) > max_width else cur)
            cur = part
            if len(rows) >= max_lines:
                # leftover including current part → ellipsis on last kept line
                more = ", ".join([part, *rest[i + 1:]])
                if more:
                    last = rows[-1].rstrip(" ,;")
                    rows[-1] = _fit(last + "…") if not last.endswith("…") else last
                cur = ""
                break
        if cur and len(rows) < max_lines:
            rows.append(_fit(cur))
        elif cur and rows:
            last = rows[-1].rstrip(" ,;")
            rows[-1] = _fit(last + "…") if not last.endswith("…") else last
    else:
        # No commas: fall back to character wrap by measured width.
        width_chars = max(8, int(max_width / max(1, fm.averageCharWidth())))
        chunked = textwrap.wrap(text, width_chars, break_long_words=True,
                                break_on_hyphens=False)
        for line in chunked:
            if len(rows) >= max_lines:
                last = rows[-1].rstrip(" ,;")
                rows[-1] = _fit(last + "…") if not last.endswith("…") else last
                break
            rows.append(_fit(line))
    if not rows:
        return _fit(text)
    if len(rows) > max_lines:
        rows = rows[:max_lines]
        last = rows[-1].rstrip(" ,;")
        rows[-1] = _fit(last + "…") if not last.endswith("…") else last
    return "\n".join(rows)


class HoverCard(QFrame):
    """Hover tip with the same title / subtitle / key–value layout as TrackItemPopup.

    Drawn as a child of the viewport (not a ToolTip window), so it stays inside
    the app and never floats above other applications.
    """

    MAX_BODY_ROWS = 10

    def __init__(self, rows: list[tuple[str, str]] | None = None, *,
                 lines: list[str] | None = None, track_name: str = "",
                 footer: str | None = None, parent: QWidget | None = None,
                 compact: bool = False) -> None:
        super().__init__(parent)
        self.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground)
        self.setObjectName("trackHoverCard")
        fill, edge, muted = _card_chrome(self)
        self._card = (fill, edge)
        self.rows = list(rows or ())
        self.lines = list(lines or ())
        self.compact = bool(compact)
        self._key = (tuple(self.rows), tuple(self.lines), track_name, footer,
                     self.compact)
        self.setStyleSheet(f"""
            QLabel#title {{ font-weight: 600; font-size: 13px; }}
            QLabel#plain {{ font-weight: 400; font-size: 12px; }}
            QLabel#sub {{ color: {muted}; font-size: 11px; }}
            QLabel.key {{ color: {muted}; }}
            QLabel#footer {{ color: {muted}; font-size: 11px; }}
        """)
        outer = QVBoxLayout(self)
        if self.compact:
            outer.setContentsMargins(12, 10, 12, 10)
        else:
            outer.setContentsMargins(14, 12, 14, 10)
        outer.setSpacing(4)

        # Track-name hover: plain left-aligned lines; wrap to multiple lines at max width
        # (never elide — long names / paths stay fully readable). Soft breaks after
        # / and _ so Qt can wrap paths that have no spaces.
        #
        # Compact / short tips (bookmarks, ⋯ hints): width is the longest line, capped
        # at the figure-2 locus width — never shrink to the short name (that wrapped
        # "1,358,014" onto several lines). Soft breaks are off so chrom / position
        # stay on one line when they fit; only wrap if still wider than the max.
        if self.lines:
            wide = (not self.compact) and any(
                len(str(t)) > 48 or "/" in str(t) or "\\" in str(t) for t in self.lines)
            fm = QFontMetrics(self.font())
            raw = [str(t) for t in self.lines]
            if self.compact or not wide:
                fig2 = fm.horizontalAdvance(HOVER_LOCUS_SAMPLE)
                longest = max((fm.horizontalAdvance(t) for t in raw), default=0)
                max_w = max(40, min(longest, fig2))
                soft_break = False
            else:
                max_w = HOVER_MAX_W
                soft_break = True
            for i, text in enumerate(raw):
                wrapable = text
                if soft_break:
                    wrapable = (text.replace("/", "/\u200b").replace("\\", "\\\u200b")
                                .replace("_", "_\u200b"))
                lab = QLabel(wrapable, self)
                lab.setObjectName("plain")
                lab.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
                lab.setWordWrap(True)
                # Pin every line to the same width so a short title cannot squeeze the card.
                lab.setFixedWidth(max_w)
                if wide:
                    lab.setMinimumWidth(min(HOVER_MAX_W, 420))
                if i > 0:
                    lab.setStyleSheet(f"color: {muted}; font-size: 11px; font-weight: 400;")
                outer.addWidget(lab)
            if footer:
                foot = QLabel(footer, self)
                foot.setObjectName("footer")
                outer.addWidget(foot)
            return

        # Junction tips start with Position; read tips start with the read name.
        first_key = self.rows[0][0] if self.rows else ""
        detail_w = HOVER_JUNCTION_W if first_key == "Position" else HOVER_DETAIL_W
        # Pin width so wrap happens inside the card instead of stretching it.
        self.setMinimumWidth(detail_w)
        self.setMaximumWidth(detail_w)
        title_text = self.rows[0][1] if self.rows else "Item"
        title = QLabel(title_text, self)
        # Junction / position-only tips: plain weight (not a bold name).
        title.setObjectName("plain" if first_key == "Position" else "title")
        title.setWordWrap(True)
        title.setMaximumWidth(detail_w)
        outer.addWidget(title)

        # Read hover: row 1 is muted subtitle (position). Junction: Position is the
        # title already — Strand / Reads stay in the grid.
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
        grid.setVerticalSpacing(4)
        val_w = detail_w - 120
        fm = QFontMetrics(self.font())
        for r, (k, v) in enumerate(self.rows[body_start:body_start + self.MAX_BODY_ROWS]):
            key = QLabel(k, body)
            key.setProperty("class", "key")
            key.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignTop)
            # Pre-wrap to a fixed line count (pixel-measured). Do not rely on
            # QLabel word-wrap height — that is what let Flags paint through Mate.
            shown = limit_hover_value(v, max_width=val_w, font=self.font())
            val = QLabel(shown, body)
            val.setObjectName("hoverValue")
            val.setWordWrap(False)
            val.setFixedWidth(val_w)
            val.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
            val.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
            n_lines = max(1, shown.count("\n") + 1)
            val.setFixedHeight(fm.lineSpacing() * n_lines + 2)
            grid.addWidget(key, r, 0, Qt.AlignmentFlag.AlignTop)
            grid.addWidget(val, r, 1, Qt.AlignmentFlag.AlignTop)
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


class HoverTipBinder(QObject):
    """Delayed HoverCard tips for ordinary controls (replaces system QToolTip).

    Use for rail / nav help text so every reminding tip matches the track card.
    List rows that already emit ``hoverText`` keep their own arm/show path.
    """

    def __init__(self, owner: QWidget, delay_ms: int = HOVER_HINT_DELAY_MS,
                 on_arm=None) -> None:
        super().__init__(owner)
        self._owner = owner
        self._delay_ms = max(0, int(delay_ms))
        self._on_arm = on_arm
        self._tip: HoverCard | None = None
        self._for: QWidget | None = None
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.timeout.connect(self._show)

    def bind(self, widget: QWidget, *lines: str, compact: bool = True) -> None:
        """Attach a HoverCard tip; clears any system tooltip on ``widget``."""
        widget.setToolTip("")
        widget.tip_lines = [ln for ln in lines if ln]
        widget.tip_compact = bool(compact)
        if not getattr(widget, "_hover_tip_bound", False):
            widget.installEventFilter(self)
            widget._hover_tip_bound = True

    def set_lines(self, widget: QWidget, *lines: str, compact: bool = True) -> None:
        """Update tip text (e.g. nav chips when the locus changes)."""
        widget.tip_lines = [ln for ln in lines if ln]
        widget.tip_compact = bool(compact)
        widget.setToolTip("")
        if self._for is widget and self._tip is not None:
            self.hide()

    def refresh(self, widget: QWidget, *lines: str, compact: bool = True) -> None:
        """Set tip lines and show/refresh while the pointer stays on ``widget``."""
        lines_l = [ln for ln in lines if ln]
        prev = list(getattr(widget, "tip_lines", ()) or ())
        widget.tip_lines = lines_l
        widget.tip_compact = bool(compact)
        widget.setToolTip("")
        if not getattr(widget, "_hover_tip_bound", False):
            widget.installEventFilter(self)
            widget._hover_tip_bound = True
        if not lines_l:
            self.hide()
            return
        if widget is self._for and self._tip is not None:
            if prev == lines_l:
                return
            tip = self._tip
            self._tip = None
            tip.hide()
            tip.close()
            tip.deleteLater()
            self._show()
            return
        self._arm(widget)

    def hide(self, _widget: QWidget | None = None) -> None:
        self._timer.stop()
        tip = self._tip
        self._tip = None
        self._for = None
        if tip is not None:
            tip.hide()
            tip.close()
            tip.deleteLater()

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        et = event.type()
        if et == QEvent.Type.Enter:
            self._arm(obj)
        elif et in (QEvent.Type.Leave, QEvent.Type.MouseButtonPress,
                    QEvent.Type.Wheel, QEvent.Type.Hide,
                    QEvent.Type.WindowDeactivate):
            if obj is self._for or self._for is None:
                self.hide()
        return False

    def _arm(self, widget: QWidget) -> None:
        lines = [ln for ln in getattr(widget, "tip_lines", ()) or () if ln]
        if not lines:
            return
        if widget is self._for and self._tip is not None:
            return
        if self._on_arm is not None:
            self._on_arm()
        self.hide()
        self._for = widget
        if self._delay_ms <= 0:
            self._show()
        else:
            self._timer.start(self._delay_ms)

    def _show(self) -> None:
        widget = self._for
        if widget is None or not widget.isVisible():
            return
        under = QApplication.widgetAt(QCursor.pos())
        if under is not widget and (under is None or under.parent() is not widget):
            self.hide()
            return
        lines = [ln for ln in getattr(widget, "tip_lines", ()) or () if ln]
        if not lines:
            return
        host = self._owner.window() or self._owner
        tip = HoverCard(lines=lines, parent=host,
                        compact=bool(getattr(widget, "tip_compact", True)))
        self._tip = tip
        tip.show_at(QCursor.pos())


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
