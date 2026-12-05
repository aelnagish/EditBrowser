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

from genomebrowser.backends import alignment_style as style

MAX_ROWS_H = 360
MAX_W = 460
HOVER_MAX_W = 640          # track name + path tip (wraps long paths)
HOVER_DETAIL_W = 320       # read tip — wrap Flags / Mate; stay compact
HOVER_JUNCTION_W = 400     # junction tip — strand counts + multi-line reads
HOVER_HINT_W = 300         # short control hints (+ Add, ⋯, section heads, …)
# Bookmark / find / coverage tips: wide enough for a long locus or "Position 12,345,678,901"
# on one line (Qt word-wrap was splitting "Position" from the coordinate).
HOVER_LOCUS_SAMPLE = "Position 12,345,678,901; scaffold_6:12,345,678–12,456,789"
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

    Prefers breaks after ``, `` (Flags lists). Intentional newlines (Reads counts)
    are kept and each line is wrapped on its own. Used so QLabel can show fixed
    lines without word-wrap painting through the next grid row.
    """
    text = str(text or "")
    if not text or max_lines < 1 or max_width < 12:
        return text
    fm = QFontMetrics(font or QFont())

    def _fit(s: str) -> str:
        if fm.horizontalAdvance(s) <= max_width:
            return s
        ell = "…"
        while s and fm.horizontalAdvance(s + ell) > max_width:
            s = s[:-1].rstrip(" ,;")
        return (s + ell) if s else ell

    def _wrap_chunk(chunk: str, budget: int) -> list[str]:
        """Wrap one paragraph into at most ``budget`` lines."""
        if budget < 1:
            return []
        if fm.horizontalAdvance(chunk) <= max_width:
            return [chunk]
        rows: list[str] = []
        parts = chunk.split(", ")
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
                if len(rows) >= budget:
                    more = ", ".join([part, *rest[i + 1:]])
                    if more:
                        last = rows[-1].rstrip(" ,;")
                        rows[-1] = _fit(last + "…") if not last.endswith("…") else last
                    cur = ""
                    break
            if cur and len(rows) < budget:
                rows.append(_fit(cur))
            elif cur and rows:
                last = rows[-1].rstrip(" ,;")
                rows[-1] = _fit(last + "…") if not last.endswith("…") else last
        else:
            width_chars = max(8, int(max_width / max(1, fm.averageCharWidth())))
            chunked = textwrap.wrap(chunk, width_chars, break_long_words=True,
                                    break_on_hyphens=False)
            for line in chunked:
                if len(rows) >= budget:
                    last = rows[-1].rstrip(" ,;")
                    rows[-1] = _fit(last + "…") if not last.endswith("…") else last
                    break
                rows.append(_fit(line))
        return rows or [_fit(chunk)]

    # Preserve intentional newlines (junction "Reads": 8 involved / 2 support / …).
    rows: list[str] = []
    paragraphs = text.split("\n")
    for pi, para in enumerate(paragraphs):
        left = max_lines - len(rows)
        if left <= 0:
            if rows:
                last = rows[-1].rstrip(" ,;")
                rows[-1] = _fit(last + "…") if not last.endswith("…") else last
            break
        # Last paragraphs must fit in the remaining budget (ellipsis if not).
        if pi < len(paragraphs) - 1 and left == 1 and (
                len(paragraphs) - pi > 1 or fm.horizontalAdvance(para) > max_width):
            rows.append(_fit(para + "…"))
            break
        rows.extend(_wrap_chunk(para, left))
    if not rows:
        return _fit(text)
    if len(rows) > max_lines:
        rows = rows[:max_lines]
        last = rows[-1].rstrip(" ,;")
        rows[-1] = _fit(last + "…") if not last.endswith("…") else last
    return "\n".join(rows)


def _label_text_height(fm: QFontMetrics, text: str, width: int) -> int:
    """Pixel height for multi-line label text (enough so lines never paint through)."""
    from PySide6.QtCore import QRect

    if not text:
        return fm.height()
    # Explicit newlines (Reads: involved / support / …): one row per line.
    if "\n" in text:
        lines = text.split("\n")
        return max(fm.height(), len(lines) * fm.lineSpacing()) + 2
    # Single visual line: avoid boundingRect+WordWrap, which often returns ~2×
    # height and left a large blank above junction Position titles.
    if width <= 0 or fm.horizontalAdvance(text) <= max(12, width):
        return fm.height() + 2
    br = fm.boundingRect(
        QRect(0, 0, max(12, width), 10_000),
        int(Qt.AlignmentFlag.AlignLeft | Qt.TextFlag.TextWordWrap),
        text)
    # +4: leading / anti-alias padding — lineSpacing alone was short on macOS and
    # Flags' second line painted through Mate.
    return max(fm.height(), br.height()) + 4


def _key_pads(fm: QFontMetrics, texts: list[str]) -> list[int] | None:
    """Left indents that line up the colons of short "Key: value" lines
    ("   Depth: 27" over "Position: 8,353,117"); None when the lines are not all
    of that kind. The font is proportional, so this is measured, not spaces."""
    keys = []
    for t in texts:
        k, sep, _v = t.partition(": ")
        if not sep or not k or len(k) > 16 or any(c.isdigit() for c in k):
            return None
        keys.append(fm.horizontalAdvance(k + ":"))
    widest = max(keys, default=0)
    return [widest - k for k in keys]


def _count_lines(text: str) -> list[tuple[str, str]] | None:
    """Splits a multi-line value whose every line starts with a count ("75 involved")
    into (number, rest) pairs; None for any other value."""
    lines = str(text).split("\n")
    if len(lines) < 2:
        return None
    out = []
    for line in lines:
        num, sep, rest = line.partition(" ")
        if not sep or not num.replace(",", "").isdigit():
            return None
        out.append((num, rest))
    return out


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
        from PySide6.QtWidgets import QLayout

        outer.setSizeConstraint(QLayout.SizeConstraint.SetFixedSize)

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
            # measured in the labels' font (QLabel#plain: 12px), not the card's
            plain_font = QFont(self.font())
            plain_font.setPixelSize(12)
            plain_fm = QFontMetrics(plain_font)
            pads = _key_pads(plain_fm, raw) if self.compact else None
            fig2 = plain_fm.horizontalAdvance(HOVER_LOCUS_SAMPLE)
            longest = max((plain_fm.horizontalAdvance(t) + (pads[i] if pads else 0)
                           for i, t in enumerate(raw)), default=0)
            # Compact short tips (bookmarks, coverage): one line, width = longest,
            # capped at the figure-2 locus. Longer Display/rail hints wrap inside
            # HOVER_DETAIL_W so the reminding card never clips mid-word.
            wrap_compact = False
            if self.compact or not wide:
                if self.compact and longest + 8 > fig2:
                    max_w = min(max(fig2, HOVER_DETAIL_W), HOVER_MAX_W)
                    wrap_compact = True
                    soft_break = False
                else:
                    max_w = max(40, min(longest + 8, fig2))
                    soft_break = False
            else:
                max_w = HOVER_MAX_W
                soft_break = True
            do_wrap = (not self.compact) or wrap_compact
            for i, text in enumerate(raw):
                wrapable = text
                if soft_break:
                    wrapable = (text.replace("/", "/\u200b").replace("\\", "\\\u200b")
                                .replace("_", "_\u200b"))
                lab = QLabel(wrapable, self)
                lab.setObjectName("plain")
                lab.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
                lab.setWordWrap(do_wrap)
                # Pin every line to the same width so a short title cannot squeeze the card.
                lab.setFixedWidth(max_w)
                if pads:
                    lab.setContentsMargins(pads[i], 0, 0, 0)
                if wide or wrap_compact:
                    lab.setMinimumWidth(min(max_w, HOVER_DETAIL_W))
                # Coverage tips (Position / Depth): every line stays black. Name+path
                # and similar wide tips still mute the secondary line.
                if i > 0 and not self.compact:
                    lab.setStyleSheet(f"color: {muted}; font-size: 11px; font-weight: 400;")
                outer.addWidget(lab)
            if footer:
                foot = QLabel(footer, self)
                foot.setObjectName("footer")
                outer.addWidget(foot)
            return

        # Junction tips start with Position; read tips start with the read name.
        first_key = self.rows[0][0] if self.rows else ""
        is_junction = first_key == "Position"
        max_card_w = HOVER_JUNCTION_W if is_junction else HOVER_DETAIL_W
        fm = QFontMetrics(self.font())
        pad_x = 14 * 2
        gap = 14
        title_text = self.rows[0][1] if self.rows else "Item"
        # Read hover: row 1 is muted subtitle (position). Junction: Position is the
        # title already — Strand / Reads stay in the grid.
        body_start = 1
        sub_text = ""
        if len(self.rows) > 1 and self.rows[1][0] in ("Position", "Track", ""):
            sub_text = self.rows[1][1]
            if track_name and self.rows[1][0] != "Position":
                sub_text = "; ".join(p for p in (sub_text, track_name) if p)
            body_start = 2
        elif track_name:
            body_start = 1
        body_rows = self.rows[body_start:body_start + self.MAX_BODY_ROWS]
        if is_junction:
            # Modest top pad — some air above Position, not the old half-empty card.
            outer.setContentsMargins(10, 10, 10, 8)
            outer.setSpacing(3)
            pad_x = 10 * 2
            # Shrink to content; HOVER_JUNCTION_W is only a ceiling (figure 3).
            # "Strand:" / "Reads:" end in one column (right-aligned, with a colon),
            # like the coverage tip's "Depth:" / "Position:"
            body_rows = [(f"{k}:" if k and not k.endswith(":") else k, v)
                         for k, v in body_rows]
            key_w = max((fm.horizontalAdvance(k) for k, _ in body_rows), default=40)
            val_need = 40
            for _k, v in body_rows:
                for line in str(v).split("\n"):
                    val_need = max(val_need, fm.horizontalAdvance(line))
            title_need = min(fm.horizontalAdvance(title_text) + pad_x, max_card_w)
            detail_w = max(title_need, pad_x + key_w + gap + val_need, 160)
            detail_w = min(max_card_w, detail_w)
            key_align = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignTop
            # Key column only as wide as the labels — values sit just to the right.
            key_col_w = key_w
            val_w = max(40, detail_w - pad_x - key_col_w - gap)
        else:
            # Read tip: values use only the width left after the labels, so Flags
            # wrap inside the card instead of being clipped at the edge.
            detail_w = max_card_w
            key_align = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignTop
            key_col_w = max((fm.horizontalAdvance(k) for k, _ in body_rows), default=48)
            val_w = max(80, detail_w - pad_x - gap - key_col_w)
        self.setMaximumWidth(detail_w)
        if not is_junction:
            self.setMinimumWidth(detail_w)
        else:
            self.setMinimumWidth(min(detail_w, 160))

        title = QLabel(title_text, self)
        # Junction / position-only tips: plain weight (not a bold name).
        title.setObjectName("plain" if is_junction else "title")
        title.setWordWrap(True)
        title.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
        title.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        inner_w = max(40, detail_w - pad_x)
        title.setFixedWidth(inner_w)
        # Exact height (not a loose minimum): AlignVCenter in a tall label left a
        # large blank above Position on junction tips.
        title.setFixedHeight(_label_text_height(fm, title_text, inner_w))
        outer.addWidget(title)

        if sub_text:
            sub = QLabel(sub_text, self)
            sub.setObjectName("sub")
            sub.setWordWrap(True)
            sub.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
            sub.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
            sub.setFixedWidth(inner_w)
            sub.setFixedHeight(_label_text_height(fm, sub_text, inner_w))
            outer.addWidget(sub)

        body = QWidget()
        body.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        grid = QGridLayout(body)
        grid.setContentsMargins(0, 2 if is_junction else 4, 0, 0)
        grid.setHorizontalSpacing(gap)
        grid.setVerticalSpacing(4 if is_junction else 6)
        for r, (k, v) in enumerate(body_rows):
            key = QLabel(k, body)
            key.setProperty("class", "key")
            key.setAlignment(key_align)
            if key_col_w:
                key.setFixedWidth(key_col_w)
            # Pre-wrap to a fixed line count (pixel-measured). Do not rely on
            # QLabel word-wrap height — that is what let Flags paint through Mate.
            # Intentional newlines (Reads) keep a generous line budget.
            # Show the whole value (Flags lists wrap); only cut a very long one.
            line_cap = max(8, str(v).count("\n") + 1, HOVER_VALUE_MAX_LINES)
            shown = limit_hover_value(v, max_width=val_w, font=self.font(),
                                      max_lines=line_cap)
            counts = _count_lines(shown) if is_junction else None
            if counts:
                # Reads: the numbers right-aligned in their own column
                # ("75 involved" / "74 support (98.7%)" / " 1 not support")
                val = QWidget(body)
                sub_grid = QGridLayout(val)
                sub_grid.setContentsMargins(0, 0, 0, 0)
                sub_grid.setHorizontalSpacing(fm.horizontalAdvance(" "))
                sub_grid.setVerticalSpacing(0)
                for n_row, (num, rest) in enumerate(counts):
                    a = QLabel(num, val)
                    a.setObjectName("hoverCount")
                    a.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignTop)
                    b = QLabel(rest, val)
                    b.setObjectName("hoverCountText")
                    b.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
                    sub_grid.addWidget(a, n_row, 0)
                    sub_grid.addWidget(b, n_row, 1)
                sub_grid.setColumnStretch(1, 1)
                val.setFixedWidth(val_w)
                val.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
                val.setProperty("plainText", shown)
                grid.addWidget(key, r, 0, Qt.AlignmentFlag.AlignTop)
                grid.addWidget(val, r, 1, Qt.AlignmentFlag.AlignTop)
                continue
            val = QLabel(shown, body)
            val.setObjectName("hoverValue")
            val.setWordWrap(False)
            val.setFixedWidth(val_w)
            val.setAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
            val.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
            val.setFixedHeight(_label_text_height(fm, shown, val_w))
            grid.addWidget(key, r, 0, Qt.AlignmentFlag.AlignTop)
            grid.addWidget(val, r, 1, Qt.AlignmentFlag.AlignTop)
        if not is_junction:
            grid.setColumnStretch(1, 1)
        outer.addWidget(body)
        if footer:
            foot = QLabel(footer, self)
            foot.setObjectName("footer")
            outer.addWidget(foot)

    def retarget(self, lines: list[str] | str) -> None:
        """Replace every compact line and refit (coverage Position / Depth follow the pointer)."""
        texts = [str(lines)] if isinstance(lines, str) else [str(x) for x in lines]
        if not texts:
            return
        labs = self.findChildren(QLabel, "plain")
        if not labs:
            return
        # Moving used to update only the first label, so Depth stayed on the first base.
        if len(texts) != len(labs):
            return
        fm = labs[0].fontMetrics()
        cap = fm.horizontalAdvance(HOVER_LOCUS_SAMPLE)
        pads = _key_pads(fm, texts) if self.compact else None
        pads = pads or [0] * len(texts)
        width = max(40, min(max(fm.horizontalAdvance(t) + d for t, d in zip(texts, pads)) + 8,
                            cap))
        for lab, text, d in zip(labs, texts, pads):
            lab.setContentsMargins(d, 0, 0, 0)
            lab.setText(text)
            lab.setWordWrap(False)
            lab.setFixedWidth(width)
        self.lines = texts
        track_name = self._key[2] if len(self._key) > 2 else ""
        footer = self._key[3] if len(self._key) > 3 else None
        self._key = (tuple(self.rows), tuple(self.lines), track_name, footer, self.compact)
        self.adjustSize()

    def show_at(self, global_pos: QPoint) -> None:
        """Place near ``global_pos``, clipped to the parent (viewport) if any. One
        card at a time: the one showing before is hidden first."""
        _one_card(self)
        self.adjustSize()
        parent = self.parentWidget()
        # Tool windows are positioned on the screen, even when owned by the browser.
        if parent is None or self.isWindow():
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


_SHOWN_CARD: list = []        # the hover card on screen, if any


def _one_card(card) -> None:
    """Hide the hover card shown before ``card`` (two never overlap)."""
    from shiboken6 import isValid

    for old in _SHOWN_CARD:
        if old is not card and isValid(old) and old.isVisible():
            old.hide()
    _SHOWN_CARD[:] = [card]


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


def _tooltip_text_at(obj, event) -> str | None:
    """The tooltip Qt would show for this ToolTip event (None: leave it to the
    widget, which draws its own hover, e.g. the track view)."""
    from PySide6.QtWidgets import QAbstractItemView, QAbstractScrollArea, QMenu, QTabBar

    if isinstance(obj, QMenu):
        return _menu_tip(obj, event.pos())
    if not isinstance(obj, QWidget) or isinstance(obj.window(), QMenu):
        return None
    pos = event.pos()
    if isinstance(obj, QTabBar):
        i = obj.tabAt(pos)
        return obj.tabToolTip(i) if i >= 0 else ""
    view = obj.parentWidget()
    if isinstance(view, QAbstractItemView) and obj is view.viewport():
        index = view.indexAt(pos)
        tip = index.data(Qt.ItemDataRole.ToolTipRole) if index.isValid() else None
        return str(tip) if tip else ""
    w = obj
    while w is not None:
        if w.toolTip():
            return w.toolTip()
        if w.isWindow() or isinstance(w, QAbstractScrollArea) or (
                isinstance(w.parentWidget(), QAbstractScrollArea)
                and w is w.parentWidget().viewport()):
            return None
        w = w.parentWidget()
    return None


def _menu_tip(menu, pos) -> str:
    """A menu item's own tooltip (not the copy of its text Qt gives by default), when
    the menu shows tooltips; "" otherwise."""
    if not menu.toolTipsVisible():
        return ""
    act = menu.actionAt(pos)
    if act is None or act.isSeparator():
        return ""
    tip = (act.toolTip() or "").strip()
    plain = act.text().replace("&&", "\0").replace("&", "").replace("\0", "&")
    plain = plain.split("\t")[0].strip()
    if not tip or tip in (plain, plain.rstrip(".…").strip()):
        return ""
    return tip


def _tip_area(obj, pos):
    """The part of ``obj`` a tooltip belongs to: the row of a list or tree, the tab
    of a tab bar, else the whole widget (the card goes once the mouse leaves it)."""
    from PySide6.QtWidgets import QAbstractItemView, QMenu, QTabBar

    if isinstance(obj, QMenu):
        act = obj.actionAt(pos)
        return obj.actionGeometry(act) if act is not None else obj.rect()
    if isinstance(obj, QTabBar):
        i = obj.tabAt(pos)
        return obj.tabRect(i) if i >= 0 else obj.rect()
    view = obj.parentWidget()
    if isinstance(view, QAbstractItemView) and obj is view.viewport():
        index = view.indexAt(pos)
        if index.isValid():
            obj.setMouseTracking(True)      # to see the mouse leave the row
            return view.visualRect(index)
    return obj.rect()


def tooltip_lines(text: str) -> list[str]:
    """Tooltip text (plain or rich) as the lines of a hover card."""
    import re

    from PySide6.QtGui import QTextDocument

    if re.search(r"<(html|br|b|i|p|span|div|font|table|tr|td|ul|li|nobr)\b", str(text), re.I):
        doc = QTextDocument()
        doc.setHtml(text)
        text = doc.toPlainText()
    return [ln.strip() for ln in str(text).splitlines() if ln.strip()]


class ToolTipCards(QObject):
    """Shows every ordinary tooltip of the app as the rounded hover card (title, then
    muted lines), the same window as the track names, instead of the system box.
    Installed once on the application."""

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self._tip: HoverCard | None = None
        self._for: QWidget | None = None
        self._area = None                   # the row / tab / widget it is about

    def hide(self) -> None:
        tip, self._tip, self._for, self._area = self._tip, None, None, None
        if tip is not None:
            tip.hide()
            tip.close()
            tip.deleteLater()

    def show_text(self, widget: QWidget, global_pos: QPoint, text: str) -> None:
        lines = tooltip_lines(text)
        if not lines:
            self.hide()
            return
        if self._tip is not None and self._for is widget and self._tip.lines == lines:
            return
        self.hide()
        from PySide6.QtWidgets import QMenu

        if isinstance(widget, QMenu):
            # a menu item: the card beside the menu, as its own window (no room for
            # it inside the menu; the system box looked out of place: qian)
            tip = HoverCard(lines=lines, parent=widget, compact=False)
            tip.setWindowFlags(
                Qt.WindowType.ToolTip | Qt.WindowType.FramelessWindowHint
                | Qt.WindowType.WindowDoesNotAcceptFocus
                | Qt.WindowType.WindowTransparentForInput)
            tip.setAttribute(Qt.WidgetAttribute.WA_ShowWithoutActivating, True)
            tip.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground, True)
            self._tip, self._for = tip, widget
            local = widget.mapFromGlobal(global_pos)
            act = widget.actionAt(local)
            row = widget.actionGeometry(act) if act is not None else None
            top = row.top() if row is not None else local.y()
            tip.show_at(widget.mapToGlobal(QPoint(widget.width() - 8, top - 12)))
            return
        tip = HoverCard(lines=lines, parent=widget.window(), compact=False)
        self._tip, self._for = tip, widget
        tip.show_at(global_pos)

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        et = event.type()
        if et == QEvent.Type.ToolTip:
            text = _tooltip_text_at(obj, event)
            if text is None:
                return False
            if text:
                self.show_text(obj, event.globalPos(), text)
                if self._for is obj:
                    self._area = _tip_area(obj, event.pos())
            else:
                self.hide()
            return True
        if self._tip is not None and obj is self._for and self._area is not None and \
                et in (QEvent.Type.MouseMove, QEvent.Type.HoverMove) and \
                not self._area.contains(event.position().toPoint()):
            self.hide()                     # off its row: gone at once (qian)
            return False
        if self._tip is not None and (
                (et == QEvent.Type.Leave and obj is self._for)
                or et in (QEvent.Type.MouseButtonPress, QEvent.Type.Wheel,
                          QEvent.Type.KeyPress, QEvent.Type.WindowDeactivate)
                or (et == QEvent.Type.Hide and obj is self._for)):
            self.hide()
        return False


def install_tooltip_cards(app: QApplication | None = None) -> ToolTipCards:
    """Every tooltip as the rounded hover card (once per application)."""
    app = app or QApplication.instance()
    cards = getattr(app, "_genomebrowser_tooltip_cards", None)
    if cards is None:
        cards = ToolTipCards(app)
        app.installEventFilter(cards)
        app._genomebrowser_tooltip_cards = cards
    return cards


def show_tooltip_card(widget: QWidget, global_pos: QPoint, text: str) -> None:
    """In place of QToolTip.showText: a short message in the hover card style."""
    install_tooltip_cards().show_text(widget, global_pos, text)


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
        sub_text = "; ".join(sub_parts)
        sub = QLabel(self)
        sub.setObjectName("sub")
        # long file names are shortened in the middle so the card stays narrow
        sub.setText(sub.fontMetrics().elidedText(sub_text, Qt.TextElideMode.ElideMiddle,
                                                 MAX_W))
        sub.setToolTip("")
        self.sub = sub
        self._sub_lines = [p for p in sub_parts if p]
        self._sub_tip = None
        # The cut-off subtitle used to open a system tooltip (one plain line).
        # Hover shows the same rounded card as a track tip: place, then the file.
        if sub.text() != sub_text and self._sub_lines:
            sub.installEventFilter(self)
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
        self.fetch = fetch
        # Sequence copy lives on the track right-click (Copy sequence), not here.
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

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        if obj is getattr(self, "sub", None):
            et = event.type()
            if et == QEvent.Type.Enter:
                self._show_sub_tip()
            elif et in (QEvent.Type.Leave, QEvent.Type.MouseButtonPress,
                        QEvent.Type.Hide):
                self._hide_sub_tip()
        return super().eventFilter(obj, event)

    def _show_sub_tip(self) -> None:
        """Full subtitle in a track-style hover card (not a system tooltip)."""
        lines = list(getattr(self, "_sub_lines", ()) or ())
        if not lines:
            return
        self._hide_sub_tip()
        tip = HoverCard(lines=lines, parent=self)
        tip.setWindowFlags(
            Qt.WindowType.Tool | Qt.WindowType.FramelessWindowHint
            | Qt.WindowType.WindowDoesNotAcceptFocus
            | Qt.WindowType.WindowTransparentForInput)
        tip.setAttribute(Qt.WidgetAttribute.WA_ShowWithoutActivating, True)
        tip.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground, True)
        tip.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents, True)
        self._sub_tip = tip
        anchor = self.sub.mapToGlobal(QPoint(0, self.sub.height()))
        tip.show_at(anchor)

    def _hide_sub_tip(self) -> None:
        tip = getattr(self, "_sub_tip", None)
        self._sub_tip = None
        if tip is not None:
            tip.hide()
            tip.close()
            tip.deleteLater()

    def closeEvent(self, event) -> None:  # noqa: N802
        self._hide_sub_tip()
        super().closeEvent(event)

    def paintEvent(self, event) -> None:  # noqa: N802
        # the card itself: rounded, the window around its corners stays transparent
        fill, edge = self._card
        _paint_rounded_card(self, fill, edge)

    def keyPressEvent(self, event) -> None:
        if event.key() == Qt.Key.Key_Escape:
            self.close()
            return
        super().keyPressEvent(event)
