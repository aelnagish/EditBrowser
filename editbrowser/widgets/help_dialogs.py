"""Help menu windows: "Shortcuts" and "Colour and symbol scheme" (qian 2026-11-20).

Both share one frame: a title with a search box on the right, a list of sections on
the left (a click scrolls there; scrolling moves the highlight) and rounded cards of
rows on the right. Shortcuts are drawn as key caps in the system's own notation
(⌘ ⌥ ⇧ on macOS, Ctrl / Alt / Shift elsewhere).

``SHORTCUTS`` lists every key and mouse gesture the app handles. It is kept in step
with the code by tests/test_help_dialogs.py, which scans the sources for shortcuts
(QAction / QShortcut keys and the key handlers of the tracks) and fails when one is
missing here.

The colour window reads its colours when it is built and again on every switch of
its scheme buttons: the scheme colours from ``editbrowser.ui.palette`` (Classic or
Colour-blind safe; the one in use is marked), the fixed read colours from
``alignment_style`` and the gene strand colours from the Display settings of the view
in front, so it always shows what is drawn."""

from __future__ import annotations

import sys

from PySide6.QtCore import QPointF, QRectF, QSize, Qt, QTimer, Signal
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontMetrics,
    QIcon,
    QKeySequence,
    QLinearGradient,
    QPainter,
    QPainterPath,
    QPen,
)
from PySide6.QtWidgets import (
    QButtonGroup,
    QDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QVBoxLayout,
    QWidget,
)

MAC = sys.platform == "darwin"

# --------------------------------------------------------------------------- data

# A shortcut is written portably: "Ctrl+Shift+E" (Ctrl is ⌘ on macOS, as in Qt),
# "std:Undo" for a QKeySequence.StandardKey, and the mouse words below. Several ways
# to do the same thing go in one tuple and show with "or" between them.
MOUSE_WORDS = {
    "Click": "Click", "Double-click": "Double-click", "Right-click": "Right-click",
    "Drag": "Drag", "Wheel": "Wheel", "Scroll": "Scroll", "Pinch": "Pinch",
    "Swipe": "Two-finger swipe", "Hold": "Hold",
}

# (section, when it works, [(what it does, (shortcut, …)), …])
SHORTCUTS: list[tuple[str, str, list[tuple[str, tuple[str, ...]]]]] = [
    ("Files and window", "Anywhere in the window", [
        ("New tab", ("Ctrl+T",)),
        ("Open genome…", ("std:Open",)),
        ("Open genome from the web… (FASTA, 2bit, assembly hub, UCSC link)",
         ("Ctrl+Shift+O",)),
        ("Add tracks from the web… (track files, track hubs)", ("Ctrl+Alt+O",)),
        ("Open web addresses you copied (not in a text box)", ("std:Paste",)),
        ("Save session as…", ("std:SaveAs",)),
        ("Export image…", ("Ctrl+Shift+E",)),
        ("Close tab (the last tab closes the window)", ("std:Close",)),
        ("Close window", ("Ctrl+Shift+W",)),
        ("Split into two sides", ("Ctrl+\\",)),
        ("Keyboard shortcuts (this window)", ("Ctrl+/",)),
        ("Settings (theme, scroll wait, memory)", ("Ctrl+,",)),
    ]),
    ("Side panel", "Anywhere in the window", [
        ("Browse tab", ("Ctrl+1",)),
        ("Bookmarks tab", ("Ctrl+2",)),
        ("Curate tab", ("Ctrl+3",)),
        ("Team tab", ("Ctrl+4",)),
        ("Find tab", ("Ctrl+5",)),
        ("Display tab", ("Ctrl+6",)),
        ("Sessions tab", ("Ctrl+7",)),
        ("Hide or show the side panel", ("Ctrl+0",)),
        ("Fold the panel to its tabs, or open it (the tab in front, or its key)",
         ("Click",)),
        ("Next or previous tab (over the tabs)", ("Wheel",)),
    ]),
    ("Find and go to", "Anywhere in the window", [
        ("Find a gene, ID or note (the Find tab)", ("Ctrl+F",)),
        ("Find a sequence of bases", ("Ctrl+Shift+F",)),
        ("Go to a position, range or gene (the position box)", ("Ctrl+L",)),
        ("Zoom in", ("std:ZoomIn", "Ctrl+=")),
        ("Zoom out", ("std:ZoomOut",)),
    ]),
    ("Moving around", "Over the tracks", [
        ("Zoom in and out at the mouse", ("Wheel", "Pinch")),
        ("Zoom with a trackpad or a sideways wheel", ("Shift+Scroll", "Ctrl+Scroll")),
        ("Move along the sequence", ("Alt+Wheel", "Swipe")),
        ("Zoom in 2× around a spot", ("Double-click",)),
        ("Zoom to the bases (on the ruler)", ("Double-click",)),
        ("Back to the previous view, or zoom out (on the ruler)",
         ("Right-click", "Shift+Click")),
        ("Back to the previous view", ("Ctrl+[", "std:Back")),
        ("Forward to the next view", ("Ctrl+]", "std:Forward")),
    ]),
    ("Regions and bookmarks", "Over the tracks", [
        ("Show a position line; drag to mark a region", ("Hold+S+Drag",)),
        ("Zoom to the marked region", ("S", "Return")),
        ("Clear the marked region or selection", ("Esc",)),
        ("Bookmark this view", ("B",)),
    ]),
    ("Tracks", "Click a track name first", [
        ("Select a track", ("Click",)),
        ("Add a track to the selection", ("Ctrl+Click",)),
        ("Select a range of tracks", ("Shift+Click",)),
        ("Move the selected tracks", ("Drag",)),
        ("Remove the selected tracks", ("Delete", "Backspace")),
        ("Track menu", ("Right-click",)),
        ("Fit the name column (on its edge)", ("Double-click",)),
    ]),
    ("Gene editing: moving", "In a genome with a curated track (Curate)", [
        ("Next gene", ("Alt+J",)),
        ("Previous gene", ("Alt+Shift+J",)),
        ("Next transcript", ("}",)),
        ("Previous transcript", ("{",)),
        ("Next exon edge", ("]",)),
        ("Previous exon edge", ("[",)),
    ]),
    ("Gene editing: changes", "In a genome with a curated track (Curate)", [
        ("Undo", ("std:Undo", "Alt+Z")),
        ("Redo", ("std:Redo",)),
        ("Save curated annotation", ("std:Save",)),
        ("Approve", ("Alt+A",)),
        ("Problem…", ("Alt+U",)),
        ("New gene here", ("Alt+G",)),
        ("New transcript in this gene", ("Alt+N",)),
        ("Duplicate transcript", ("Alt+C",)),
        ("Duplicate gene", ("Alt+Shift+C",)),
        ("Rename transcript…", ("Alt+R",)),
        ("Delete transcript", ("Del",)),
        ("Add exon here", ("Alt+X",)),
        ("Delete exon", ("Alt+D",)),
        ("Split exon here", ("Alt+I",)),
        ("Improve intron", ("Alt+Shift+N",)),
        ("Predict CDS (longest ORF)", ("Alt+P",)),
        ("Show ORFs", ("Alt+O",)),
        ("Predict isoform from reads…", ("Alt+Shift+I",)),
        ("Move an exon edge", ("Alt+Drag", "Ctrl+Drag")),
        ("Move an edge freely (no snapping)", ("Alt+Shift+Drag",)),
        ("Other track's model on the card: put it in place of the transcript",
         ("Double-click",)),
        ("Other track's model on the card: add it as an isoform", ("Alt+Double-click",)),
    ]),
    ("Lists and pop-ups", "Side panel lists and cards", [
        ("Tick a run of rows the same way", ("Shift+Click",)),
        ("Add a session to the selection", ("Ctrl+Click",)),
        ("Remove the selected sessions from the list", ("Delete", "Backspace")),
        ("Clear the selection / close a pop-up card", ("Esc",)),
    ]),
]

_MAC_MODS = {"Meta": "⌃", "Alt": "⌥", "Shift": "⇧", "Ctrl": "⌘"}
_MAC_ORDER = ("Meta", "Alt", "Shift", "Ctrl")         # ⌃ ⌥ ⇧ ⌘, Apple's order
_PC_ORDER = ("Ctrl", "Meta", "Alt", "Shift")
_KEY_NAMES_MAC = {"Return": "↩", "Esc": "esc", "Del": "⌦", "Delete": "⌫", "Backspace": "⌫",
                  "Left": "←", "Right": "→", "Up": "↑", "Down": "↓", "Space": "Space"}
_KEY_NAMES_PC = {"Del": "Delete", "Return": "Enter", "Left": "←", "Right": "→",
                 "Up": "↑", "Down": "↓"}


def _std_portable(name: str) -> str:
    key = getattr(QKeySequence.StandardKey, name, None)
    if key is None:
        return ""
    binds = QKeySequence.keyBindings(key)
    return binds[0].toString(QKeySequence.SequenceFormat.PortableText) if binds else ""


def _split(text: str) -> list[str]:
    """'Ctrl+Shift+E' → ['Ctrl', 'Shift', 'E']; 'Ctrl++' keeps its '+' key."""
    if text.endswith("++"):
        return [p for p in text[:-2].split("+") if p] + ["+"]
    return [p for p in text.split("+") if p] or [text]


def caps_for(shortcut: str, mac: bool | None = None) -> list[tuple[str, str]]:
    """The key caps of one shortcut: [(label, kind)], kind 'key' or 'mouse'.
    Empty when the platform has no binding (a standard key unbound here)."""
    mac = MAC if mac is None else mac
    if shortcut.startswith("std:"):
        shortcut = _std_portable(shortcut[4:])
        if not shortcut:
            return []
    parts = _split(shortcut)
    mods = [p for p in parts if p in _MAC_MODS]
    rest = [p for p in parts if p not in _MAC_MODS]
    order = _MAC_ORDER if mac else _PC_ORDER
    out: list[tuple[str, str]] = []
    for m in sorted(mods, key=order.index):
        out.append((_MAC_MODS[m] if mac else {"Meta": "Win"}.get(m, m), "key"))
    for r in rest:
        if r in MOUSE_WORDS:
            out.append((MOUSE_WORDS[r], "mouse"))
        else:
            names = _KEY_NAMES_MAC if mac else _KEY_NAMES_PC
            out.append((names.get(r, r.upper() if len(r) == 1 else r), "key"))
    return out


def shortcut_text(shortcut: str, mac: bool | None = None) -> str:
    """Plain text of a shortcut (searching and tests): '⇧⌘E' or 'Ctrl+Shift+E'."""
    mac = MAC if mac is None else mac
    caps = caps_for(shortcut, mac)
    if mac:
        mods = "".join(c for c, k in caps if c in _MAC_MODS.values())
        rest = " ".join(c for c, k in caps if c not in _MAC_MODS.values())
        return mods + rest
    return "+".join(c for c, _k in caps)


# ------------------------------------------------------------------------ look


def _colors(w: QWidget) -> dict[str, QColor]:
    pal = w.palette()
    win = pal.color(pal.ColorRole.Window)
    base = pal.color(pal.ColorRole.Base)
    text = pal.color(pal.ColorRole.WindowText)
    dark = win.lightness() < 128
    return {
        "dark": dark,
        "win": win,
        "base": base,
        "text": text,
        "muted": QColor("#9aa3ad" if dark else "#6b7480"),
        "edge": QColor("#3a3f47" if dark else "#dfe2e7"),
        "hair": QColor("#33373e" if dark else "#eceef1"),
        "cap": QColor("#3b4048" if dark else "#ffffff"),
        "cap_edge": QColor("#555b64" if dark else "#c9ced6"),
        "cap_shadow": QColor("#1f2227" if dark else "#b4bac3"),
        "mouse": QColor("#2e333a" if dark else "#eef1f5"),
        "pill": QColor("#454b54" if dark else "#dde1e7"),
        "side": win.lighter(108) if dark else win.darker(102),
    }


def _px_font(w: QWidget, px: float, weight: QFont.Weight = QFont.Weight.Normal) -> QFont:
    f = QFont(w.font())
    f.setPixelSize(int(round(px)))
    f.setWeight(weight)
    return f


class KeyCaps(QWidget):
    """One or more shortcuts as key caps: ⌘ ⇧ E   or   ⌥ Z."""

    GAP = 4
    CAP_H = 22

    def __init__(self, shortcuts: tuple[str, ...], parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.groups = [c for c in (caps_for(s) for s in shortcuts) if c]
        # the same keys twice (a standard key equal to the one written out): once
        seen, uniq = set(), []
        for g in self.groups:
            k = tuple(g)
            if k not in seen:
                seen.add(k)
                uniq.append(g)
        self.groups = uniq
        self._font = _px_font(self, 12, QFont.Weight.Medium)
        self._small = _px_font(self, 11)
        self.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)

    def _cap_w(self, label: str, kind: str) -> float:
        fm = QFontMetrics(self._font if kind == "key" else self._small)
        return max(float(self.CAP_H), fm.horizontalAdvance(label) + (14 if kind == "key" else 16))

    def _layout(self) -> list[tuple[str, str, float, float]]:
        items: list[tuple[str, str, float, float]] = []
        x = 0.0
        fm_or = QFontMetrics(self._small)
        for gi, g in enumerate(self.groups):
            if gi:
                w = fm_or.horizontalAdvance("or") + 12
                items.append(("or", "or", x, w))
                x += w
            for ci, (label, kind) in enumerate(g):
                if ci and (kind == "mouse" or g[ci - 1][1] == "mouse" or not MAC):
                    w = fm_or.horizontalAdvance("+") + 6
                    items.append(("+", "plus", x, w))
                    x += w
                elif ci:
                    x += 3
                w = self._cap_w(label, kind)
                items.append((label, kind, x, w))
                x += w
        return items

    def sizeHint(self) -> QSize:  # noqa: N802
        items = self._layout()
        w = items[-1][2] + items[-1][3] if items else 0
        return QSize(int(w) + 2, self.CAP_H + 3)

    def paintEvent(self, _e) -> None:  # noqa: N802
        c = _colors(self)
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        h = float(self.CAP_H)
        for label, kind, x, w in self._layout():
            r = QRectF(x + 0.5, 0.5, w - 1, h - 1)
            if kind in ("or", "plus"):
                p.setFont(self._small)
                p.setPen(c["muted"])
                p.drawText(QRectF(x, 0, w, h), Qt.AlignmentFlag.AlignCenter, label)
                continue
            if kind == "key":
                # a key: white cap, grey edge, a deeper edge underneath
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(c["cap_shadow"])
                p.drawRoundedRect(r.translated(0, 1.5), 5, 5)
                p.setPen(QPen(c["cap_edge"], 1))
                p.setBrush(c["cap"])
                p.drawRoundedRect(r, 5, 5)
                p.setFont(self._font)
                p.setPen(c["text"])
            else:
                # a mouse gesture: a flat, light pill
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(c["mouse"])
                p.drawRoundedRect(r, h / 2, h / 2)
                p.setFont(self._small)
                p.setPen(c["muted"].darker(130) if not c["dark"] else c["text"])
            p.drawText(r, Qt.AlignmentFlag.AlignCenter, label)
        p.end()


class _Row(QWidget):
    """A row of a card: draws the hairline above it (not above the first one shown)."""

    def __init__(self, search: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.search = search.lower()
        self.line = False

    def paintEvent(self, _e) -> None:  # noqa: N802
        if self.line:
            p = QPainter(self)
            p.setPen(QPen(_colors(self)["hair"], 1))
            p.drawLine(QPointF(14, 0.5), QPointF(self.width() - 14, 0.5))
            p.end()


class _Card(QFrame):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.lay = QVBoxLayout(self)
        self.lay.setContentsMargins(0, 2, 0, 2)
        self.lay.setSpacing(0)
        self.rows: list[_Row] = []

    def add(self, row: _Row) -> None:
        self.rows.append(row)
        self.lay.addWidget(row)

    def paintEvent(self, _e) -> None:  # noqa: N802
        c = _colors(self)
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setPen(QPen(c["edge"], 1))
        p.setBrush(c["base"])
        p.drawRoundedRect(QRectF(self.rect()).adjusted(0.5, 0.5, -0.5, -0.5), 10, 10)
        p.end()

    def refresh_lines(self) -> int:
        n = 0
        for r in self.rows:
            if not r.isHidden():
                r.line = n > 0
                n += 1
                r.update()
        return n


class _Section(QWidget):
    def __init__(self, title: str, note: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.title = title
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(6)
        head = QHBoxLayout()
        head.setContentsMargins(4, 0, 4, 0)
        t = QLabel(title, self)
        t.setFont(_px_font(self, 14, QFont.Weight.DemiBold))
        head.addWidget(t)
        head.addStretch(1)
        if note:
            n = QLabel(note, self)
            n.setFont(_px_font(self, 11))
            n.setStyleSheet(f"color: {_colors(self)['muted'].name()};")
            head.addWidget(n)
        lay.addLayout(head)
        self.card = _Card(self)
        lay.addWidget(self.card)

    def filter(self, words: list[str]) -> bool:
        any_on = False
        for r in self.card.rows:
            hay = r.search + " " + self.title.lower()
            on = all(w in hay for w in words)
            r.setHidden(not on)
            any_on = any_on or on
        self.setHidden(not any_on)
        self.card.refresh_lines()
        return any_on


def _search_icon(color: QColor) -> QIcon:
    from PySide6.QtGui import QPixmap

    pm = QPixmap(32, 32)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    pen = QPen(color, 3.0)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    p.setPen(pen)
    p.drawEllipse(QRectF(7, 7, 13, 13))
    p.drawLine(QPointF(18.5, 18.5), QPointF(25, 25))
    p.end()
    return QIcon(pm)


class HelpWindow(QDialog):
    """The frame both Help windows share."""

    def __init__(self, title: str, subtitle: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self.setModal(False)
        self.setSizeGripEnabled(True)
        c = _colors(self)
        self.sections: list[_Section] = []

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        # header: title + subtitle, the search box on the right
        header = QWidget(self)
        header.setObjectName("helpHeader")
        hl = QHBoxLayout(header)
        hl.setContentsMargins(22, 18, 22, 14)
        hl.setSpacing(16)
        titles = QVBoxLayout()
        titles.setSpacing(2)
        t = QLabel(title, header)
        t.setFont(_px_font(self, 20, QFont.Weight.DemiBold))
        titles.addWidget(t)
        self.subtitle = QLabel(subtitle, header)
        self.subtitle.setFont(_px_font(self, 12))
        self.subtitle.setStyleSheet(f"color: {c['muted'].name()};")
        titles.addWidget(self.subtitle)
        hl.addLayout(titles, 1)
        self.search = QLineEdit(header)
        self.search.setObjectName("helpSearch")
        self.search.setPlaceholderText("Search")
        self.search.setClearButtonEnabled(True)
        self.search.addAction(_search_icon(c["muted"]), QLineEdit.ActionPosition.LeadingPosition)
        self.search.setFixedWidth(240)
        self.search.setFixedHeight(30)
        self.search.setStyleSheet(
            f"QLineEdit#helpSearch {{ border: 1px solid {c['edge'].name()};"
            f" border-radius: 15px; padding: 0 10px 0 4px; background: {c['base'].name()};"
            f" font-size: 13px; }}"
            f"QLineEdit#helpSearch:focus {{ border-color: {c['cap_edge'].darker(115).name()}; }}")
        self.search.textChanged.connect(self._filter)
        hl.addWidget(self.search, 0, Qt.AlignmentFlag.AlignTop)
        outer.addWidget(header)

        line = QFrame(self)
        line.setFixedHeight(1)
        line.setStyleSheet(f"background: {c['edge'].name()};")
        outer.addWidget(line)

        body = QHBoxLayout()
        body.setContentsMargins(0, 0, 0, 0)
        body.setSpacing(0)
        # the sections, on the left
        self.nav = QListWidget(self)
        self.nav.setObjectName("helpNav")
        self.nav.setFixedWidth(212)
        self.nav.setFrameShape(QFrame.Shape.NoFrame)
        self.nav.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.nav.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.nav.setStyleSheet(
            f"QListWidget#helpNav {{ background: {c['side'].name()}; padding: 12px 10px;"
            f" outline: 0; font-size: 13px; }}"
            f"QListWidget#helpNav::item {{ padding: 6px 10px; border-radius: 6px;"
            f" color: {c['text'].name()}; margin: 1px 0; }}"
            f"QListWidget#helpNav::item:hover {{ background: {c['hair'].name()}; }}"
            f"QListWidget#helpNav::item:selected {{ background: {c['pill'].name()};"
            f" color: {c['text'].name()}; font-weight: 600; }}")
        self.nav.currentRowChanged.connect(self._go_to)
        body.addWidget(self.nav)
        # the cards, on the right
        self.scroll = QScrollArea(self)
        self.scroll.setObjectName("helpScroll")
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.page = QWidget(self.scroll)
        self.page.setObjectName("helpPage")
        self.page.setStyleSheet(f"QWidget#helpPage {{ background: {c['win'].name()}; }}")
        self.page_lay = QVBoxLayout(self.page)
        self.page_lay.setContentsMargins(22, 18, 22, 22)
        self.page_lay.setSpacing(22)
        self.empty = QLabel("Nothing matches your search.", self.page)
        self.empty.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.empty.setStyleSheet(f"color: {c['muted'].name()}; font-size: 13px;")
        self.empty.setHidden(True)
        self.page_lay.addWidget(self.empty)
        self.page_lay.addStretch(1)
        self.scroll.setWidget(self.page)
        self.scroll.verticalScrollBar().valueChanged.connect(self._sync_nav)
        body.addWidget(self.scroll, 1)
        outer.addLayout(body, 1)

        # footer: a note on the left, Close on the right (light grey, no blue)
        foot = QHBoxLayout()
        foot.setContentsMargins(22, 10, 16, 12)
        self.footer = QLabel("", self)
        self.footer.setWordWrap(True)
        self.footer.setFont(_px_font(self, 11))
        self.footer.setStyleSheet(f"color: {c['muted'].name()};")
        foot.addWidget(self.footer, 1)
        close = QPushButton("Close", self)
        close.setObjectName("helpClose")
        close.setAutoDefault(False)
        # as low as the Comment window's and the side panel's Sessions New / Save /
        # Load buttons (qian: 28 px was too tall)
        from editbrowser.widgets import rail_style as rs
        from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

        close.setFont(rs.small_font(self))
        close.setFixedHeight(RAIL_FIELD_H + 2)
        close.setMinimumWidth(72)
        close.setCursor(Qt.CursorShape.PointingHandCursor)
        close.setStyleSheet(_button_qss("helpClose", c).replace("border-radius: 6px",
                                                                "border-radius: 5px"))
        close.clicked.connect(self.close)
        foot.addWidget(close)
        top_line = QFrame(self)
        top_line.setFixedHeight(1)
        top_line.setStyleSheet(f"background: {c['edge'].name()};")
        outer.addWidget(top_line)
        outer.addLayout(foot)
        self._jumping = False

    # sections --------------------------------------------------------------

    def add_section(self, title: str, note: str = "") -> _Section:
        s = _Section(title, note, self.page)
        self.page_lay.insertWidget(self.page_lay.count() - 2, s)
        self.sections.append(s)
        QListWidgetItem(title, self.nav)
        if self.nav.currentRow() < 0:
            self.nav.blockSignals(True)
            self.nav.setCurrentRow(0)
            self.nav.blockSignals(False)
        return s

    def clear_sections(self) -> None:
        for s in self.sections:
            s.setParent(None)
            s.deleteLater()
        self.sections.clear()
        self.nav.blockSignals(True)
        self.nav.clear()
        self.nav.blockSignals(False)

    def _go_to(self, row: int) -> None:
        if self._jumping or not 0 <= row < len(self.sections):
            return
        s = self.sections[row]
        if s.isHidden():
            return
        self._jumping = True
        self.scroll.verticalScrollBar().setValue(max(0, s.y() - 14))
        self._jumping = False

    def _sync_nav(self, value: int) -> None:
        if self._jumping:
            return
        shown = [(i, s) for i, s in enumerate(self.sections) if not s.isHidden()]
        if not shown:
            return
        bar = self.scroll.verticalScrollBar()
        pick = shown[0][0]
        if value >= bar.maximum() and bar.maximum() > 0:
            pick = shown[-1][0]
        else:
            top = value + self.scroll.viewport().height() // 4   # the section in front
            for i, s in shown:
                if s.y() <= top:
                    pick = i
        if pick != self.nav.currentRow():
            self._jumping = True
            self.nav.setCurrentRow(pick)
            self._jumping = False

    def _filter(self, text: str) -> None:
        words = [w for w in text.lower().split() if w]
        shown = 0
        for i, s in enumerate(self.sections):
            on = s.filter(words)
            shown += on
            item = self.nav.item(i)
            if item is not None:
                item.setHidden(not on)
        self.empty.setHidden(shown > 0)
        self.scroll.verticalScrollBar().setValue(0)
        QTimer.singleShot(0, lambda: self._sync_nav(0))

    def finish(self) -> None:
        for s in self.sections:
            s.card.refresh_lines()

    def keyPressEvent(self, e) -> None:  # noqa: N802
        # typing anywhere searches
        if e.text() and e.text().isprintable() and not self.search.hasFocus() and \
                not e.modifiers() & ~Qt.KeyboardModifier.ShiftModifier:
            self.search.setFocus()
            self.search.insert(e.text())
            return
        super().keyPressEvent(e)


def _button_qss(name: str, c: dict) -> str:
    """Light grey fill and a grey edge, as every side-panel button (no blue)."""
    win = c["win"]
    fill = (win.lighter(125) if c["dark"] else win.lighter(106)).name()
    press = win.darker(105).name()
    edge = (win.lighter(160) if c["dark"] else win.darker(128)).name()
    # disabled: grey text and a softer edge, so it never looks clickable
    grey = (win.lighter(190) if c["dark"] else win.darker(165)).name()
    soft = (win.lighter(130) if c["dark"] else win.darker(112)).name()
    return (f"QPushButton#{name} {{ background: {fill}; color: palette(button-text);"
            f" border: 1px solid {edge}; border-radius: 6px; padding: 0px 14px; }}"
            f"QPushButton#{name}:hover {{ border-color: {win.darker(150).name()}; }}"
            f"QPushButton#{name}:pressed {{ background: {press}; }}"
            f"QPushButton#{name}:disabled {{ color: {grey}; border-color: {soft}; }}")


# --------------------------------------------------------------------- shortcuts


class ShortcutsWindow(HelpWindow):
    def __init__(self, parent: QWidget | None = None) -> None:
        mods = "⌘ Command, ⌥ Option, ⇧ Shift, ⌃ Control" if MAC else \
            "Every key and mouse gesture the browser knows"
        super().__init__("Keyboard shortcuts", mods, parent)
        self.setObjectName("ShortcutsWindow")
        c = _colors(self)
        for title, when, rows in SHORTCUTS:
            sec = self.add_section(title, when)
            for what, keys in rows:
                caps = KeyCaps(keys, sec.card)
                if not caps.groups:
                    caps.deleteLater()
                    continue
                text = " ".join(shortcut_text(k) for k in keys)
                row = _Row(f"{what} {text} {' '.join(keys)}", sec.card)
                rl = QHBoxLayout(row)
                rl.setContentsMargins(16, 9, 14, 9)
                rl.setSpacing(12)
                lab = QLabel(what, row)
                lab.setFont(_px_font(self, 13))
                lab.setWordWrap(True)
                lab.setMinimumWidth(120)
                lab.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
                lab.setStyleSheet(f"color: {c['text'].name()};")
                rl.addWidget(lab, 1)
                rl.addWidget(caps, 0, Qt.AlignmentFlag.AlignVCenter)
                sec.card.add(row)
        self.footer.setText("Gene editing keys work in the genome view when a curated "
                            "track is open; menus show the same keys beside each "
                            "command. Type to search.")
        self.finish()
        self.resize(880, 680)


# ---------------------------------------------------------------- colours / symbols


class Swatch(QWidget):
    """A small picture of how a colour is used: fill, line, tick, arc, letter on a
    read, gradient, a set of chips, a curation mark, or a coloured glyph."""

    W, H = 72, 24

    def __init__(self, kind: str, colors, *, text: str = "", dashed: bool = False,
                 mark: str = "", scheme: str = "", parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.kind = kind
        self.colors = [QColor(x) for x in (colors if isinstance(colors, (list, tuple))
                                           else [colors])]
        self.text = text
        self.dashed = dashed
        self.mark = mark
        self.scheme = scheme
        self.setFixedSize(self.W, self.H)

    def paintEvent(self, _e) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        c = _colors(self)
        w, h = float(self.W), float(self.H)
        col = self.colors[0] if self.colors else QColor("#999999")
        k = self.kind
        if k == "fill":
            p.setPen(QPen(col.darker(118), 1))
            p.setBrush(col)
            p.drawRoundedRect(QRectF(6.5, 6.5, w - 13, h - 13), 3, 3)
        elif k == "read":            # a read bar with an arrow tip (strand)
            rev = self.text == "-"
            path = QPainterPath()
            y0, y1 = 7.0, h - 7.0
            if rev:
                path.moveTo(10, (y0 + y1) / 2)
                path.lineTo(16, y0)
                path.lineTo(w - 6, y0)
                path.lineTo(w - 6, y1)
                path.lineTo(16, y1)
            else:
                path.moveTo(6, y0)
                path.lineTo(w - 16, y0)
                path.lineTo(w - 10, (y0 + y1) / 2)
                path.lineTo(w - 16, y1)
                path.lineTo(6, y1)
            path.closeSubpath()
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(col)
            p.drawPath(path)
        elif k == "gene":            # an exon – intron – exon model, in the colour
            p.setPen(QPen(col, 1.4))
            p.drawLine(QPointF(24, h / 2), QPointF(w - 24, h / 2))
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(col)
            p.drawRect(QRectF(6, 7, 18, h - 14))
            p.drawRect(QRectF(w - 24, 7, 18, h - 14))
            if self.text == "frame":
                pen = QPen(col, 1.4, Qt.PenStyle.DashLine)
                p.setPen(pen)
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawRect(QRectF(3.5, 4.5, w - 7, h - 9))
        elif k == "line":
            pen = QPen(col, 2.0 if not self.text else float(self.text))
            if self.dashed:
                pen.setStyle(Qt.PenStyle.DashLine)
            pen.setCapStyle(Qt.PenCapStyle.FlatCap)
            p.setPen(pen)
            p.drawLine(QPointF(8, h / 2), QPointF(w - 8, h / 2))
        elif k == "double":          # two thin lines (MAF: bases that do not align)
            p.setPen(QPen(col, 1.0))
            p.drawLine(QPointF(8, h / 2 - 2), QPointF(w - 8, h / 2 - 2))
            p.drawLine(QPointF(8, h / 2 + 1), QPointF(w - 8, h / 2 + 1))
        elif k == "intron":          # exon – (coloured intron line) – exon
            grey = QColor("#9aa0a8")
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(grey)
            p.drawRect(QRectF(6, 7, 16, h - 14))
            p.drawRect(QRectF(w - 22, 7, 16, h - 14))
            pen = QPen(col, 1.8)
            if self.dashed:
                pen.setStyle(Qt.PenStyle.DashLine)
            p.setPen(pen)
            p.drawLine(QPointF(22, h / 2), QPointF(w - 22, h / 2))
        elif k == "tick":            # a splice-site tick at the end of an exon
            grey = QColor("#9aa0a8")
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(grey)
            p.drawRect(QRectF(10, 7, w / 2 - 10, h - 14))
            p.setBrush(col)
            p.drawRect(QRectF(w / 2 - 1, 4, 3, h - 8))
            p.setPen(QPen(grey, 1.2))
            p.drawLine(QPointF(w / 2 + 2, h / 2), QPointF(w - 8, h / 2))
        elif k == "arc":             # a junction arc
            pen = QPen(col, 2.0)
            p.setPen(pen)
            p.setBrush(Qt.BrushStyle.NoBrush)
            path = QPainterPath(QPointF(8, h - 5))
            path.cubicTo(QPointF(18, 1), QPointF(w - 18, 1), QPointF(w - 8, h - 5))
            p.drawPath(path)
        elif k == "base":            # a mismatch: the base's colour on a read
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor("#d7d7d7") if not c["dark"] else QColor("#5a5f66"))
            p.drawRect(QRectF(6, 6, w - 12, h - 12))
            p.setBrush(col)
            p.drawRect(QRectF(w / 2 - 7, 4, 14, h - 8))
            f = _px_font(self, 11, QFont.Weight.Bold)
            p.setFont(f)
            p.setPen(QColor("#ffffff") if col.lightness() < 150 else QColor("#000000"))
            p.drawText(QRectF(w / 2 - 7, 4, 14, h - 8), Qt.AlignmentFlag.AlignCenter,
                       self.text)
        elif k == "insertion":       # the I-beam drawn over reads
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor("#d7d7d7") if not c["dark"] else QColor("#5a5f66"))
            p.drawRect(QRectF(6, 7, w - 12, h - 14))
            p.setBrush(col)
            p.drawRect(QRectF(w / 2 - 1.5, 3, 3, h - 6))
            p.drawRect(QRectF(w / 2 - 5, 3, 10, 2.5))
            p.drawRect(QRectF(w / 2 - 5, h - 5.5, 10, 2.5))
        elif k == "clip":            # a soft clip end cap
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor("#d7d7d7") if not c["dark"] else QColor("#5a5f66"))
            p.drawRect(QRectF(6, 7, w - 16, h - 14))
            p.setBrush(col)
            p.drawRect(QRectF(w - 13, 5, 3, h - 10))
        elif k == "coverage":
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(col)
            path = QPainterPath(QPointF(6, h - 4))
            for i, v in enumerate((0.3, 0.5, 0.45, 0.8, 0.9, 0.7, 0.75, 0.4, 0.35, 0.55)):
                x = 6 + i * (w - 12) / 9
                path.lineTo(x, h - 4 - v * (h - 8))
            path.lineTo(w - 6, h - 4)
            path.closeSubpath()
            p.drawPath(path)
        elif k == "gradient":
            g = QLinearGradient(QPointF(6, 0), QPointF(w - 6, 0))
            n = max(1, len(self.colors) - 1)
            for i, cc in enumerate(self.colors):
                g.setColorAt(i / n, cc)
            p.setPen(QPen(c["edge"], 1))
            p.setBrush(g)
            p.drawRoundedRect(QRectF(6.5, 6.5, w - 13, h - 13), 3, 3)
        elif k == "chips":
            n = len(self.colors)
            cw = min(12.0, (w - 8) / max(1, n) - 2)
            x = (w - n * (cw + 2) + 2) / 2
            for cc in self.colors:
                p.setPen(QPen(cc.darker(118), 1))
                p.setBrush(cc)
                p.drawRoundedRect(QRectF(x + 0.5, h / 2 - cw / 2 + 0.5, cw - 1, cw - 1), 2, 2)
                x += cw + 2
        elif k == "mark":
            from editbrowser.ui import palette

            size = 13.0
            old = palette._current
            palette._current = self.scheme or old    # draw in the scheme shown
            try:
                mw = palette.mark_width(self.mark, size)
                palette.draw_mark(p, self.mark, (w - mw) / 2, (h - size) / 2, size,
                                  ink=c["text"])
            finally:
                palette._current = old
        elif k == "glyph":
            p.setFont(_px_font(self, 16, QFont.Weight.Bold))
            p.setPen(col)
            p.drawText(QRectF(0, 0, w, h), Qt.AlignmentFlag.AlignCenter, self.text)
        p.end()


def _hexes(colors) -> str:
    cs = colors if isinstance(colors, (list, tuple)) else [colors]
    out = [QColor(x).name() for x in cs]
    return out[0] if len(out) == 1 else (f"{out[0]} → {out[-1]}" if len(out) <= 3
                                         else f"{len(out)} colours")


class ColourSchemeWindow(HelpWindow):
    """What every colour and symbol means, in the scheme in use (or the other one)."""

    schemeShown = Signal(str)

    def __init__(self, parent: QWidget | None = None, gene_colors: tuple[str, str] | None = None
                 ) -> None:
        super().__init__("Colour and symbol scheme",
                         "What each colour and mark in the browser means", parent)
        self.setObjectName("ColourSchemeWindow")
        from editbrowser.ui import palette

        self.gene_colors = gene_colors
        c = _colors(self)
        # Classic | Colour-blind safe: a segmented switch under the title (only what
        # is shown here; the scheme itself is chosen in Display > Colours)
        seg = QWidget(self)
        sl = QHBoxLayout(seg)
        sl.setContentsMargins(22, 0, 22, 12)
        sl.setSpacing(0)
        self.scheme_buttons = QButtonGroup(self)
        self.scheme_buttons.setExclusive(True)
        n = len(palette.SCHEMES)
        for i, (key, label) in enumerate(palette.SCHEMES):
            b = QPushButton(self._scheme_label(key, label), seg)
            b.setObjectName(f"seg{i}")
            b.setCheckable(True)
            b.setAutoDefault(False)
            from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

            b.setFixedHeight(RAIL_FIELD_H + 2)     # as low as the Close button
            b.setProperty("scheme", key)
            fm = QFontMetrics(_px_font(self, 12, QFont.Weight.DemiBold))
            b.setMinimumWidth(fm.horizontalAdvance(f"{label} (in use)") + 40)
            left = "5px" if i == 0 else "0px"
            right = "5px" if i == n - 1 else "0px"
            b.setStyleSheet(
                f"QPushButton#seg{i} {{ border: 1px solid {c['edge'].darker(110).name()};"
                f" {'border-left: none;' if i else ''}"
                f" border-top-left-radius: {left}; border-bottom-left-radius: {left};"
                f" border-top-right-radius: {right}; border-bottom-right-radius: {right};"
                f" background: {c['base'].name()}; padding: 0 16px; font-size: 12px;"
                f" color: {c['muted'].name()}; }}"
                f"QPushButton#seg{i}:checked {{ background: {c['pill'].name()};"
                f" color: {c['text'].name()}; font-weight: 600; }}")
            self.scheme_buttons.addButton(b, i)
            sl.addWidget(b)
        sl.addStretch(1)
        lay: QVBoxLayout = self.layout()
        lay.insertWidget(1, seg)
        self.scheme_buttons.idClicked.connect(
            lambda i: self.show_scheme(palette.SCHEMES[i][0]))
        self.show_scheme(palette.current())
        self.resize(880, 720)

    @staticmethod
    def _scheme_label(key: str, label: str) -> str:
        from editbrowser.ui import palette

        return f"{label} (in use)" if key == palette.current() else label

    def show_scheme(self, name: str) -> None:
        from editbrowser.ui import palette

        self.scheme = name
        for i, (key, label) in enumerate(palette.SCHEMES):
            b = self.scheme_buttons.button(i)
            b.setText(self._scheme_label(key, label))
            b.setChecked(key == name)
        keep = self.search.text()
        self.clear_sections()
        self._build(name)
        self.finish()
        if keep:
            self._filter(keep)
        in_use = dict(palette.SCHEMES).get(palette.current(), palette.current())
        self.footer.setText(
            f"In use: {in_use}. Choose the scheme in Display › Colours; dark mode is in "
            "Settings (⌘,). Read colours are the same in both schemes and in dark mode.")
        self.schemeShown.emit(name)

    def _row(self, sec: _Section, swatch: Swatch, name: str, what: str, colors) -> None:
        c = _colors(self)
        hexes = _hexes(colors) if colors else ""
        row = _Row(f"{name} {what} {hexes}", sec.card)
        rl = QHBoxLayout(row)
        rl.setContentsMargins(12, 7, 16, 7)
        rl.setSpacing(12)
        swatch.setParent(row)
        rl.addWidget(swatch, 0, Qt.AlignmentFlag.AlignVCenter)
        texts = QVBoxLayout()
        texts.setSpacing(1)
        t = QLabel(name, row)
        t.setFont(_px_font(self, 13, QFont.Weight.Medium))
        texts.addWidget(t)
        if what:
            d = QLabel(what, row)
            d.setWordWrap(True)
            d.setFont(_px_font(self, 11.5))
            d.setStyleSheet(f"color: {c['muted'].name()};")
            texts.addWidget(d)
        rl.addLayout(texts, 1)
        if hexes:
            hx = QLabel(hexes, row)
            mono = QFont("Menlo" if MAC else "Monospace")
            mono.setStyleHint(QFont.StyleHint.Monospace)
            mono.setPixelSize(11)
            hx.setFont(mono)
            hx.setStyleSheet(f"color: {c['muted'].name()};")
            hx.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            rl.addWidget(hx, 0, Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight)
        sec.card.add(row)

    def _build(self, name: str) -> None:
        from editbrowser.backends import alignment_style as al
        from editbrowser.backends import te_classes
        from editbrowser.ui import palette
        from editbrowser.widgets import genome_tracks_view as tv

        pal = palette.colors(name)
        live = name == palette.current()
        S = Swatch

        def add(sec, kind, colors, title, what, **kw):
            self._row(sec, S(kind, colors, scheme=name, **kw), title, what,
                      colors if kind not in ("mark",) else None)

        # curation symbols ------------------------------------------------------
        sec = self.add_section("Curation symbols", "Curate list and gene names")
        marks = [   # qian 2026-11-20: every mark turns into the green ○ once approved
            ("marked", "Marked as a problem before",
             "A curator marked this transcript a problem by hand (✕ Problem), for "
             "example in an earlier round. Kept in the GFF3, so it shows again when "
             "the file is opened. Click ✕ Problem to clear it."),
            ("isoform", "Has isoforms",
             "The gene has other transcripts. Becomes a green ○ when approved."),
            ("problem", "No read support, splice site not right or too much TE",
             "An intron no read spans, a splice site that is neither GT-AG nor GC-AG / "
             "AT-AC, a CDS / start / stop problem, RepeatMasker TEs covering 30% or "
             "more of the CDS, or another check that fails (a BUSCO gene, a lost "
             "protein domain). Becomes a green ○ when approved."),
            ("star", "Alternative splice site or UTR not right",
             "A GC-AG or AT-AC splice site, or the UTR not right. Becomes a green ○ "
             "when approved."),
            ("none", "The rest",
             "Every other transcript: not reviewed, needs review or TBD. Becomes a "
             "green ○ when approved."),
            ("approved", "Approved", "The transcript was checked and approved."),
            ("approved_problem", "Approved, but a check still fails",
             "A red ✕ in the green ○: the automatic check fails, also when an edit "
             "after the approval made it fail."),
        ]
        for kind, title, what in marks:
            self._row(sec, S("mark", [], mark=kind, scheme=name), title, what, None)
        sec = self.add_section("Dragging an exon edge", "Label next to the edge")
        add(sec, "glyph", pal["match"], "Supported",
            "Junction reads or a sharp coverage step are there.", text="✓")
        add(sec, "glyph", pal["evidence"], "Annotation only",
            "Snapped to another annotation or isoform; no reads.", text="≈")
        add(sec, "glyph", pal["problem"], "Nothing there", "No evidence at this edge.",
            text="✕")

        # genes ---------------------------------------------------------------
        sec = self.add_section("Genes", "The curated track")
        fwd, rev = self.gene_colors or (pal["gene_fwd"], pal["gene_rev"])
        add(sec, "gene", fwd, "+ strand gene", "Set in Display; the same in both schemes.")
        add(sec, "gene", rev, "− strand gene", "Set in Display; the same in both schemes.")
        add(sec, "gene", pal["selected"], "Selected gene", "Dashed frame.", text="frame")
        add(sec, "gene", tv.PREVIEW_GREY, "Predicted isoform",
            "From the reads, not added yet.")
        add(sec, "tick", pal["match"], "Right splice edge",
            "The intron starts / ends with an allowed pair (GT-AG).")
        add(sec, "tick", pal["problem"], "Wrong splice site",
            "Not an allowed pair; its bases are written beside it.")
        add(sec, "tick", pal["minor"], "Alternative splice site", "GC-AG or AT-AC.")
        add(sec, "intron", pal["match"], "Intron supported by reads",
            "Junction reads splice exactly there.")
        add(sec, "intron", pal["problem"], "Intron without reads",
            "No read spans it (shown when reads are loaded).", dashed=True)
        add(sec, "glyph", pal["problem"], "Name in red", "Any check of the transcript fails.",
            text="Name")

        # reads ---------------------------------------------------------------
        sec = self.add_section("Reads", "Same in both schemes")
        add(sec, "read", al.FWD, "Forward read", "Colour by strand (the default).", text="+")
        add(sec, "read", al.REV, "Reverse read", "Colour by strand (the default).", text="-")
        add(sec, "read", al.NEUTRAL, "No colour / expected",
            "No colour mode, or a pair as expected.", text="+")
        add(sec, "read", al.LARGER, "Farther apart", "Mates farther apart than expected.",
            text="+")
        add(sec, "read", al.SMALLER, "Closer", "Mates closer than expected.", text="+")
        add(sec, "read", al.OUTWARD, "Outward pair (RL)",
            "The reads point away from each other.", text="+")
        add(sec, "read", al.SAME_STRAND, "Same strand pair (LL / RR)",
            "Both mates on one strand.", text="+")
        add(sec, "read", al.MATE_UNMAPPED, "Mate unmapped", "Only one read of the pair maps.",
            text="+")
        add(sec, "gradient", [al._mix(al.MAPQ_LOW, al.MAPQ_HIGH, t) for t in (0, 0.5, 1)],
            "Mapping quality", "MAPQ 0 pale → 60 blue.")
        add(sec, "gradient", [al._mix(al.IDENTITY_LOW, al.IDENTITY_HIGH, t)
                              for t in (0, 0.5, 1)],
            "Identity", "≤ 80 % salmon → 100 % grey.")
        add(sec, "chips", list(al.CATEGORY), "Groups, samples, libraries, tags",
            "One colour per value; the hover card names it.")

        # bases and marks -------------------------------------------------------
        sec = self.add_section("Bases and marks", "Mismatches, indels and coverage")
        bases = pal["bases"]
        full = {"A": "Adenine", "C": "Cytosine", "G": "Guanine", "T": "Thymine"}
        for b in "ACGT":
            add(sec, "base", bases[b], f"{b} ({full[b]})",
                "A read base that differs from the reference.", text=b)
        add(sec, "base", bases["N"], "N (Unknown)", "An unknown or ambiguous base.", text="N")
        ins = pal["insertion"] if not live else tv._INS.name()
        add(sec, "insertion", ins, "Insertion", "Bases in the read, not in the reference.")
        add(sec, "line", tv._DEL_LINE, "Deletion or splice gap",
            "Reference bases missing from the read, or spliced over (RNA).", text="3")
        add(sec, "clip", pal["clip"], "Soft clip", "Read bases that do not align (end cap).")
        add(sec, "coverage", tv._COV_FILL, "Coverage", "Read depth along the sequence.")

        # junctions -----------------------------------------------------------------
        sec = self.add_section("Splice junctions", "Junction track arcs")
        j = pal["junctions"]
        add(sec, "arc", j[0], "+ strand junction", "From reads with an XS / ts of +.")
        add(sec, "arc", j[1], "− strand junction", "From reads with an XS / ts of −.")
        add(sec, "arc", j[2], "Strand unknown", "No strand tag on the reads.")

        # genome alignments (MAF) ------------------------------------------------
        sec = self.add_section("Genome alignments (MAF)", "One row per aligned species")
        add(sec, "gradient", ["#c3c9d1", "#7c8794", "#2f3b4c"], "Aligned",
            "Darker for higher identity to the reference: 60 % or less pale, 100 % dark.")
        add(sec, "line", "#7d8590", "No bases",
            "The species has no bases here: a gap inside an alignment.", text="1")
        add(sec, "double", "#7d8590", "Bases that do not align",
            "The sides align, the bases between them do not.")
        add(sec, "base", bases["T"], "Different base",
            "A species base that differs from the reference.", text="T")
        add(sec, "insertion", ins, "Insertion",
            "Bases in the species, not in the reference.")

        # repeats ---------------------------------------------------------------
        sec = self.add_section("Repeats (TE classes)", "RepeatMasker and TE tracks")
        te = pal["te"]
        what = {
            "LTR": "LTR retrotransposons (Ty1/copia, Ty3/gypsy …)",
            "LINE": "Long interspersed elements", "SINE": "Short interspersed elements",
            "Other_non-LTR": "Other non-LTR retrotransposons (DIRS, PLE …)",
            "DNA": "DNA transposons (TIR)", "MITE": "Miniature inverted-repeat elements",
            "Helitron": "Rolling-circle transposons", "Unknown": "Unclassified repeats",
            "simple_repeat": "Simple and low-complexity repeats",
            "Non-TE": "rRNA, satellites and other non-TE repeats",
        }
        for cat in te_classes.TE_CATEGORY_ORDER:
            if cat in te:
                add(sec, "fill", te[cat], cat.replace("_", " "), what.get(cat, ""))

        # bookmarks, team, alignment view ----------------------------------------
        sec = self.add_section("Bookmarks and Team", "Side panel")
        add(sec, "chips", list(pal["bookmarks"]), "Bookmark colours",
            "Pick one per bookmark (right-click a bookmark).")
        add(sec, "chips", list(pal["team"]), "Team gene blocks",
            "One colour per curator's block.")
        # (no contig / MSA identity colours: EditBrowser does not open .rvmap results)


# ------------------------------------------------------------------- opening them


def show_shortcuts(owner: QWidget) -> ShortcutsWindow:
    """Open (or bring forward) the window's Shortcuts window."""
    w = getattr(owner, "_shortcuts_window", None)
    if w is None:
        w = ShortcutsWindow(owner)
        owner._shortcuts_window = w
    w.show()
    w.raise_()
    w.activateWindow()
    return w


def show_colour_scheme(owner: QWidget, gene_colors: tuple[str, str] | None = None
                       ) -> ColourSchemeWindow:
    """Open the Colour and symbol scheme window, built again each time so it shows
    the scheme and gene colours in use now."""
    old = getattr(owner, "_colour_window", None)
    pos = None
    if old is not None:
        try:
            pos = old.pos() if old.isVisible() else None
            old.close()
            old.deleteLater()
        except RuntimeError:            # already deleted
            pass
    w = ColourSchemeWindow(owner, gene_colors)
    owner._colour_window = w
    if pos is not None:
        w.move(pos)
    w.show()
    w.raise_()
    w.activateWindow()
    return w


class GeneChecksWindow(HelpWindow):
    """What every warning line and isoform row of the Curate card means (qian
    2026-11-24: apart from the colours)."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__("Gene checks", "The warnings and predicted isoforms on the "
                         "Curate card", parent)
        self.setObjectName("GeneChecksWindow")
        from editbrowser.ui import palette

        name = palette.current()
        sec = self.add_section("Intron checks", "Warning lines on the Curate card; "
                               "introns are numbered 5′ to 3′")
        checks = [
            ("problem", "Intron 2: CT-AC",
             "Splice site not allowed: the intron does not start and end with an "
             "allowed pair (GT…AG; GC…AG and AT…AC show as alternative)."),
            ("star", "Intron 2: GC-AG (alternative)",
             "A rare but real splice site (GC…AG or AT…AC), marked □ in the list and "
             "with a violet tick on the track. Worth a look, not an error."),
            ("problem", "Intron 2: no reads",
             "RNA reads are loaded, but no read splices exactly this intron."),
            ("problem", "Intron 2: reads splice elsewhere",
             "A few reads splice exactly here, but a junction overlapping it has more "
             "than five times as many (this one has under 20% of them)."),
            ("problem", "Intron 2: reads splice elsewhere at 1,201–1,410 (24 reads, 92%)",
             "The same, when the reads' intron lies within the two exons around it: "
             "it says where they splice, with their reads and their share of all "
             "reads splicing across the intron. A double click moves the intron there."),
        ]
        for kind, title, what in checks:
            ColourSchemeWindow._row(self, sec, Swatch("mark", [], mark=kind, scheme=name),
                                        title, what, None)
        sec = self.add_section("CDS checks", "Need the genome sequence")
        checks = [
            ("problem", "Start codon: CTG", "The CDS does not start with ATG."),
            ("problem", "No stop codon (ends ACA)",
             "The CDS does not end with TAA, TAG or TGA."),
            ("problem", "Early stop: codon 19", "A stop codon inside the CDS."),
            ("problem", "CDS not in codons (1,000 bp)",
             "The CDS length is not a multiple of 3."),
            ("problem", "CDS off the exons", "The CDS runs outside the exons."),
            ("problem", "mRNA without a CDS", "An mRNA that has no CDS."),
            ("problem", "Problem: why",
             "Marked a problem by hand with ✕ Problem (kept in the GFF3)."),
        ]
        for kind, title, what in checks:
            ColourSchemeWindow._row(self, sec, Swatch("mark", [], mark=kind, scheme=name),
                                        title, what, None)
        sec = self.add_section("TE checks", "Need a RepeatMasker .out track, or a track "
                               "set to Denote as TEs (right-click its name)")
        checks = [
            ("problem", "Overlaps TE: 45% of CDS (LTR/Ty3_gypsy)",
             "TEs cover at least 30% of the CDS (of the exons when there "
             "is no CDS): the model may be a transposon gene. Named after the TE type "
             "covering most of it. Simple repeats and low complexity do not count."),
        ]
        for kind, title, what in checks:
            ColourSchemeWindow._row(self, sec, Swatch("mark", [], mark=kind, scheme=name),
                                        title, what, None)
        sec = self.add_section("Protein checks", "Need a protein track (miniprot "
                               "--gff); compared with the best protein on the strand")
        checks = [
            ("problem", "Protein P1 starts 20 aa earlier (start missing, or gene split)",
             "The protein aligns on past the 5′ end of the CDS: the start codon may "
             "be too late, a first exon missing, or the gene cut in two."),
            ("problem", "Protein P1 goes on 20 aa further (end missing, or gene split)",
             "The same at the 3′ end."),
            ("problem", "CDS starts 33 aa before protein P1 (start too early?)",
             "The whole protein aligns, from its first amino acid, but the CDS starts "
             "earlier. Also at the 3′ end: ‘CDS goes on … past the end of protein’."),
            ("problem", "Protein P1 splices 1,201–1,400; the model does not",
             "An intron in the protein's alignment that the model lacks."),
            ("problem", "Intron 1,201–1,400 not in protein P1",
             "An intron of the model inside the protein's alignment that the protein "
             "does not have."),
            ("problem", "Proteins PA and PB match separate parts: maybe two genes",
             "Two different proteins each cover a separate part of the CDS: the model "
             "may be two genes joined."),
            ("problem", "Protein domain Protein kinase (PF00069) lost or changed",
             "With domains shown from InterProScan (Curate menu): the protein "
             "had this domain when InterProScan read it, and after the edits it is no "
             "longer in the protein, at any place."),
            ("problem", "Signal peptide lost: no longer at the start of the protein",
             "InterProScan found a signal peptide (SignalP or Phobius) and after the "
             "edits it no longer starts the protein (more than 4 amino acids in front "
             "of it, or gone): a secreted protein, such as an effector, may have lost "
             "its signal."),
            ("problem", "BUSCO Ornithine aminotransferase (10024at147548) fragmented: "
             "the protein matches 210 of about 450 aa",
             "After a BUSCO run (Tools › BUSCO…): this conserved "
             "single-copy "
             "gene's protein is much shorter than in related species (BUSCO's own "
             "rule, shorter than the mean less 2 standard deviations). A start, an end "
             "or an exon may be missing, or the gene is cut in two."),
            ("problem", "BUSCO … (…): protein 900 aa, about 450 expected (two genes "
             "joined?)",
             "The protein is far longer than this BUSCO gene usually is (twice as "
             "long, and 6 standard deviations more): it may be two genes joined."),
            ("problem", "BUSCO … (…): the same protein is also in GeneB",
             "A single-copy gene found complete in two genes: a duplicated model, or a "
             "real second copy."),
            ("problem", "BUSCO … (…) matches the genome here, but not this protein "
             "(wrong exons or frame?)",
             "After Find missing genes in the BUSCO window: a missing BUSCO gene "
             "matches the genome inside this gene, but its protein does not: an exon "
             "may be missing or wrong, or the frame is off."),
            ("problem", "BUSCO … (…) lost: the protein no longer matches it",
             "The protein was a BUSCO gene, and after the edits it no longer reaches "
             "BUSCO's score (a frame shift, a wrong exon). Edited proteins are searched "
             "with their BUSCO gene again."),
        ]
        for kind, title, what in checks:
            ColourSchemeWindow._row(self, sec, Swatch("mark", [], mark=kind, scheme=name),
                                        title, what, None)
        sec = self.add_section("Predicted isoforms", "Isoform N: what differs (reads of what is new, share)")
        rows = [
            ("isoform", "skips exon 3",
             "Exon 3 is spliced out: the reads join exon 2 to exon 4."),
            ("isoform", "deletes intron 2",
             "Intron 2 is not spliced: the reads run through it, so this isoform has "
             "no intron 2 (exons 2 and 3 are one)."),
            ("isoform", "other splice site of intron 2",
             "Intron 2 starts or ends elsewhere, so an exon next to it is longer or "
             "shorter. Junctions that fit no kind here show as \"N new splice "
             "junctions\"."),
            ("isoform", "new exon in intron 2",
             "An extra exon inside intron 2."),
            ("isoform", "new intron in exon 3",
             "A part of exon 3 is spliced out."),
            ("isoform", "other start or end",
             "Spliced the same inside, but it starts or ends elsewhere (also another "
             "first or last exon)."),
        ]
        for kind, title, what in rows:
            ColourSchemeWindow._row(self, sec, Swatch("mark", [], mark=kind, scheme=name),
                                    title, what, None)
        self.footer.setText("✕ a problem; □ worth a look; △ a predicted isoform "
                            "(exons and introns counted 5′ to 3′ in the closest "
                            "transcript; several changes joined by ;).")
        self.finish()
        self.resize(880, 680)


def show_gene_checks(owner: QWidget) -> GeneChecksWindow:
    """Open the Gene checks window (one at a time)."""
    old = getattr(owner, "_checks_window", None)
    try:
        if old is not None and old.isVisible():
            old.raise_()
            old.activateWindow()
            return old
    except RuntimeError:                # already deleted
        pass
    w = GeneChecksWindow(owner)
    owner._checks_window = w
    w.show()
    w.raise_()
    w.activateWindow()
    return w


# ------------------------------------------------------------------------ manual

# Manual topics: (title, note, [(step title, text), ...]). A new topic is one
# more entry here; it gets its own place in the list on the left and is searched.
MANUAL = [
    ("Predict isoforms from reads", "Curate › a gene with RNA reads loaded", [
        ("1. Load the reads",
         "Open the RNA-seq BAM files (Tracks) and go to the gene, close enough that "
         "the reads show. Right-click a BAM › Show splice junctions helps to see them."),
        ("2. Select a transcript",
         "Click a transcript of the gene on the editing track (Curate). Its card "
         "lists the isoforms the reads carry, as △ rows: \"Isoform 1: new intron in "
         "exon 2 (14 reads, 40%)\". The numbers are for what is new in it, as the "
         "junction track shows them: the reads that splice its new intron (its "
         "weakest, if it has several) and their share of the reads there (spliced "
         "plus running through); for a kept intron, the reads running through it. "
         "The whole isoform's reads are on its row under the gene and in the hover."),
        ("3. Look at one",
         "Hover a △ row: the isoform shows on the track under the gene. A double "
         "click adds it to the gene as a new transcript."),
        ("4. Or open the window",
         "Curate › Gene › Predict isoform from reads… (⌥⇧I), or right-click the transcript. "
         "Tick the BAMs to read under Reads from; the list is worked out again."),
        ("5. Read the table",
         "Change says how each isoform differs from the closest transcript (Help › "
         "Gene checks lists the kinds); Reads and Share are the whole isoform's (so "
         "more than the △ row's when it shares introns with the gene); "
         "Checks shows its splice-site and CDS warnings."),
        ("6. Add",
         "Hover a row to see it on the track. Double-click a row, or tick rows and "
         "press Add, to add them. The new transcript gets its longest ORF as CDS; "
         "Show ORFs (⌥O) compares the others. Undo takes it back."),
    ]),
    ("How isoforms are predicted", "StringTie's way, from the reads of the ticked tracks", [
        ("1. Splice graph",
         "The gene is cut at every splice site; the pieces are joined by the reads "
         "that run on and by the junctions (a junction needs 3 reads and 3% of the "
         "depth at its ends)."),
        ("2. Candidate isoforms",
         "The path whose weakest part has the most reads is taken, its reads are "
         "taken off, and so on. Also the best path through every strong junction "
         "(3 reads and 10% of the reads at its site), and the gene's own "
         "transcripts."),
        ("3. Read links",
         "Two junctions go into one isoform only when the reads that reach both "
         "(long reads, or junctions close together) show them together."),
        ("4. Reads shared out",
         "Each junction's reads and the unspliced depth are shared between the "
         "isoforms at once. Reads = what an isoform gets; % = its share of all "
         "the isoforms, the annotated ones included."),
        ("5. Kept introns",
         "An intron kept unspliced needs reads all along it: 20% of the reads that "
         "splice it out, and twice the depth of the gene's quietest intron "
         "(pre-mRNA). Splicing is preferred when the two are close."),
        ("6. Left out",
         "An isoform with nothing of its own (only reads left over) gives its "
         "reads back to the annotated one; one with a transcript's introns is that "
         "transcript; one that only moves an intron a little is that intron's fix. "
         "Under 3 reads or 5% of the strongest: not shown. Ends the reads do not "
         "reach come from the closest transcript."),
    ]),
    ("Check genes against proteins", "Proteins of related species as evidence", [
        ("1. Align the proteins",
         "Outside EditBrowser, align proteins of related species (a close "
         "relative's proteome, or UniProt Swiss-Prot) with miniprot: "
         "miniprot -t8 --gff genome.fa proteins.faa > proteins.gff. Keep the ##PAF "
         "lines it writes: they give each protein's full length."),
        ("2. Open the result",
         "Tracks › open proteins.gff. Each alignment is drawn like a gene, named "
         "after its protein. Any GFF3 whose features carry Target= and a CDS "
         "(spaln, GenomeThreader) works the same way."),
        ("3. Read the card",
         "Click a transcript with a CDS on the editing track. When the best "
         "protein on its strand disagrees, the card shows ✕ lines (Help › Gene "
         "checks › Protein checks): the protein starts earlier, goes on further, "
         "has another intron, or two proteins cover two halves."),
        ("4. Find the genes to fix",
         "Curate › Show: With problem lists them with the other checks. The "
         "problem kind is Protein match. Genes no protein matches get no warning: "
         "many genes have no known relative."),
        ("5. Fix it from the protein",
         "Double-click a ✕ protein line. When the protein lies on the transcript's "
         "own exons and only the CDS start or end differs, the CDS is taken from the "
         "protein (its stop codon included). Otherwise the protein's alignment joins "
         "the gene as a new isoform (exons = its CDS parts), to compare with yours. "
         "Undo takes either back."),
        ("6. Protein domains",
         "Curate › Export › Export proteins… writes every transcript's protein. Run "
         "InterProScan on it (interproscan.sh -i proteins.fa -f tsv -appl "
         "Pfam,Phobius; Phobius or SignalP adds signal peptides), then "
         "Curate › Show domains from InterProScan…: the domains show as a "
         "track over the exons, and while it is open an edit that loses a domain "
         "gets a ✕ \"Protein domain … lost or changed\"."),
        ("7. BUSCO",
         "Tools › BUSCO… offers two ways, and every result says which it is "
         "(genome check or gene model check, the lineage, and how it ran). Open a "
         "BUSCO run: the full_table.tsv of a BUSCO run you made yourself, in genome "
         "or protein mode (step 9; how to run BUSCO: busco.ezlab.org). Run protein "
         "mode: each transcript's CDS parts are cut from the genome FASTA, joined "
         "(reverse complemented on the minus strand) and translated with the "
         "standard code, and these proteins are searched here with the lineage's "
         "HMMs, as BUSCO's protein mode does (no BUSCO install; pyhmmer, "
         "which it offers to install). Both ask which gene track it is for, every "
         "time; the Result list names each result's track. Only the track being "
         "edited gets ✕ marks and a BUSCO track. The lineage window lists the "
         "lineages on this computer (busco_downloads and folders you added), "
         "downloads one from BUSCO's list (Download a lineage…) and remembers the last "
         "one. With several results, the Result list at the top switches between "
         "them. The list shows every BUSCO gene as the models are now: fix a "
         "fragment, delete a duplicate or add a missing gene and its call changes at "
         "once. Click a row to go to the gene (a duplicated one: click again for the "
         "next copy). Fragments, duplicates and proteins much too long get a ✕ on "
         "the gene."),
        ("8. Missing BUSCO genes",
         "In the BUSCO window, Find missing genes searches the whole genome (all six "
         "frames) with the missing BUSCO genes. Each Missing row then says where: "
         "'Inside this gene' (Gene column) means the genome has it there but that "
         "model's exons or frame are wrong, and the gene gets a ✕; 'Just under the "
         "cutoff' means the model's protein matches the whole BUSCO gene but its "
         "score misses BUSCO's strict score cutoff by a little (BUSCO itself calls "
         "it missing too), so the model is fine; 'No gene here "
         "yet' (a position) means the match shows on a track, to add the gene; "
         "'Not found in the genome' means it is truly absent or too broken to see. "
         "Click a row to go there. Right-click a row to save the missing proteins "
         "for miniprot."),
        ("9. A BUSCO run of your own",
         "Run BUSCO yourself (see busco.ezlab.org), on the genome FASTA (genome "
         "mode) or on the proteins (protein mode). In the BUSCO window, Open a BUSCO "
         "run… and choose its full_table.tsv (in run_<lineage>/). Genome mode: each "
         "BUSCO gene is put on "
         "the gene model at its place, and one the run found where no model is shows "
         "as 'No gene here yet', to add. Protein or transcriptome mode (no genome "
         "positions): you choose the annotation the IDs belong to (a GFF, GTF or BED "
         "track), each listed with how many match; each BUSCO gene goes on the transcript or gene with that ID "
         "(run BUSCO on Curate › Export › Export proteins…). The window, the ✕ checks and the track then follow BUSCO's own "
         "calls, and an edited gene is searched again with the lineage."),
    ]),
    ("Files the gene editor makes", "Beside the annotation you edit", [
        ("The edit copy",
         "View and edit never changes the annotation you opened. Edits go to a copy "
         "beside it, <name>.gb_curated.gff3 (copies made before December 2026 are "
         "called <name>.curated.gff3 and keep working). Opening that copy, or any GFF "
         "with a history database beside it, opens it for editing straight away."),
        ("The history database",
         "<file>_history_db.sqlite, beside the edit copy, keeps every edit (Undo, "
         "History of a gene, edits not yet saved after a crash) and, in a team, the "
         "save points and team records. Older copies called it <file>.gvcs; it is "
         "renamed the first time the file is opened. Keep it next to the edit copy "
         "and move both together."),
        ("The team's shared file",
         "<team>_team_history_db.sqlite, in the shared folder (Dropbox or a network "
         "drive). A shared file still called <team>.team.gvcs is renamed the first "
         "time a member opens the team or Syncs with this version; members using an "
         "older version must update, or they will not find it."),
    ]),
    ("Q&A: team gene curation", "Questions curators and managers ask", [
        ("Two members change the same gene at the same time. What happens?",
         "Each works on their own copy; nothing is lost. At Sync the two are merged "
         "piece by piece: changes to different exons, the CDS or the notes are both "
         "kept. Two transcripts with the same introns and CDS whose ends differ by "
         "up to 30 bp (Team settings) are not a conflict: one is kept and the first "
         "curator is credited. Only when both changed the same part differently is "
         "it a Sync conflict."),
        ("What is a Sync conflict and who solves it?",
         "Both versions are shown in the gene as separate transcripts, labelled "
         "\"Sync conflict: Anna's version\". Everyone sees them. Anyone in the team "
         "can solve it: open the Sync conflict line in the Team panel and press Keep "
         "mine or Keep Anna's, or simply delete the other transcript on the track. "
         "Unsure? Ask a manager puts it on the managers' list. Curate › Show: Sync "
         "conflicts lists them all. The next Sync shares the result."),
        ("The same member works on two computers at once?",
         "Each computer has its own copy, and they merge at Sync like two members "
         "(same rules, same conflicts). The app warns when your name was opened on "
         "another computer in the last 3 hours. Sync on one computer before you "
         "start on the other."),
        ("A member deleted many genes and synced. What now?",
         "First, the Sync window shows a red warning when more than 20 genes are "
         "deleted, and deleting more than 20 asks first; confirmed genes can only "
         "be deleted by a manager. If it was synced anyway: the member can use "
         "Team › Undo last Sync right after it, before editing again. Later, a "
         "manager opens History, picks the save point before that Sync and "
         "restores the whole team to it. A single gene can be brought back with "
         "Curate › Show history models: right-click an earlier version, Restore "
         "this version."),
        ("Are my edits shared before I approve them?",
         "Yes. Sync shares every change, approved or not, with its status. Nothing "
         "moves between Syncs: genes and numbers only travel when someone presses "
         "Sync."),
        ("What is the difference between Approve and Confirm?",
         "A curator approves a gene (✓): it is done for them. A manager confirms it "
         "(✓✓): it is the team's official result; a manager's Approve confirms at "
         "once. When someone changes an approved transcript (exons, CDS or "
         "strand) it needs approving again and shows \"Edited by\"."),
        ("Two members take the same block?",
         "The one who took it first keeps it; the other is told it is taken. "
         "Taking a block is written to the shared file at once."),
        ("Can I edit a gene outside my block?",
         "Yes, anyone may change any gene. In another member's block you get a "
         "warning once per block; your name stays on the change. In a block nobody "
         "has, you are asked whether to take it."),
        ("How do I see who changed a gene?",
         "Hover the gene for its curator and approval; Curate › History of this "
         "gene lists each change in detail (exons, CDS, status), who and when; the Curation report shows every change with "
         "pictures before and after."),
        ("How do I read the lines in History?",
         "Newest at the top, so read from the bottom up. Each dot is a save point; "
         "the line under a dot goes to the save point it was built on. One straight "
         "line means each step was built on the one before. Your changes not "
         "synced yet are on top, with hollow dots. Save points already synced are "
         "folded into the Sync row that shared them (click it to see them)."),
        ("What does it mean when a line splits in two?",
         "Read upwards: two save points were built on the same one. That is two "
         "members (or two computers) who started from the same copy and worked at "
         "the same time, each on their own. Example: Jiangzhao syncs, then Anna, "
         "who has not synced since, makes her own save point from the older copy: "
         "from the dot they share, one line goes up to each of them."),
        ("And when two lines join again?",
         "A Sync took both in: the dot where they meet is the Sync that combined "
         "the two copies (merged gene by gene, conflicts kept as two transcripts). "
         "In the example, Jiangzhao's next Sync brings in Anna's work, and from "
         "there on it is one line again."),
        ("What do the dot colours mean?",
         "Each dot has the colour of the member who made that save point, the "
         "same colour as in People and on the Blocks track. A hollow dot is a "
         "change on your copy not synced yet. The lines themselves are grey."),
        ("What are the orange dashed line and the grey rows?",
         "A restore. The dashed line goes from the restore row down to the point "
         "it went back to; pick the restore row and that point is shown in orange. "
         "The grey italic rows between them are what the restore took back; "
         "they are kept and can be restored again. Bold rows are team restore "
         "points; violet rows with ⬆ are Syncs that brought a member's new work to "
         "the team."),
        ("Restore: my copy or the whole team?",
         "In History, a save point not synced yet restores only your copy. A synced "
         "point brings the whole team back, and only a manager can do that, after a "
         "warning that names what will be taken back. Each restore first makes a "
         "\"Before restore\" point, and the dashed line in History shows where it "
         "went."),
        ("How do I undo a restore?",
         "A restore never deletes anything. In History pick the row just before the "
         "restore (the details name it) and Restore again. Whether restore rows "
         "themselves should be restorable is still being decided."),
        ("Teammates are in other time zones?",
         "Times are saved in world time and shown in your own: \"Today 13:36\" is "
         "13:36 on your clock. Order and merging do not depend on the time zone."),
        ("I work offline, or Dropbox made a \"conflicted copy\"?",
         "Work offline as usual; Sync when the shared folder is back. Two Syncs "
         "never run at once (a lock; one left by a crash frees itself after 3 "
         "minutes). A Dropbox conflicted copy is moved into a folder next to the "
         "shared file and nothing in it is lost."),
        ("The shared file was moved or deleted?",
         "Sync says Shared file not found. Find it… points to its new place; Make a "
         "new one from my copy… rebuilds it from your copy, as of your last Sync."),
        ("I already curated some genes alone, then start a team. What happens?",
         "Nothing is lost. Start a team project saves your edits and copies the "
         "annotation as it is now into your own folder; that copy, with every edit "
         "and status you made alone, is the team's starting version, and the shared "
         "file is made from it. You become the manager. If you had approved genes, "
         "you are asked once whether they count as confirmed (✓✓); if not, they stay "
         "approved by you. Blocks that hold your earlier work become yours, and a "
         "block whose genes are all approved is marked finished. Members who join "
         "get this starting version, so they see your edits and statuses from the "
         "first moment. History begins at the start of the team: the edits you made "
         "alone are part of the first save point and are not listed one by one. The "
         "file you edited alone stays where it was, unchanged from then on."),
        ("Two people on one computer?",
         "Each member needs their own local folder, even on the same computer. Use "
         "Team › Switch member…: it asks twice and logs the switch, and it "
         "asks for that member's own folder the first time (an empty folder that "
         "already exists)."),
    ]),
    ("Compare two genomes (synteny)", "View › Synteny ribbons from PAF…", [
        ("1. Align the genomes",
         "Make a whole-genome alignment as PAF, for example "
         "minimap2 -x asm5 -c --eqx genomeA.fa genomeB.fa > B_on_A.paf "
         "(-c writes the CIGAR, so genes carry over base by base)."),
        ("2. Two sides",
         "Open both genomes and split the window (View › Split into two sides), "
         "one genome on each side."),
        ("3. Ribbons",
         "View › Synteny ribbons from PAF… and pick the file. The sides go one above "
         "the other with ribbons between them: blue, same orientation; gold, "
         "inverted. Hover a ribbon for its places; click it to show the block on "
         "both sides."),
        ("4. In step",
         "With Link navigation on, moving one side takes the other to the matching "
         "place through the alignment. Right-click the ribbons for the "
         "chromosomes this one aligns to."),
        ("5. Copy a gene",
         "Open the gene models of the other genome for editing (right-click its "
         "gene track › Edit gene models). Then right-click a gene › Copy (gene) to "
         "(genome): it is added there as a new, not reviewed gene."),
        ("6. Remove",
         "View › Remove synteny ribbons, or go back to one side."),
    ]),
    ("Show a genome alignment (MAF)", "Tracks › Add tracks…, a .maf file", [
        ("1. The file",
         "A multiple or pairwise genome alignment in MAF, from UCSC (Multiz), LAST "
         "(lastal, then maf-convert if needed) or Cactus (hal2maf). Plain, gzip or "
         "bgzip. A Mutation Annotation Format file (cancer variants) is not this MAF."),
        ("2. Open it",
         "Add it as a track, or drop it on the window. The first time, the file is "
         "indexed into <file>.mafidx.npz beside it, so every place then loads at "
         "once. A plain gzip file is first copied as block gzip (<name>.maf.bgz)."),
        ("3. Reference",
         "The open genome is the reference: the species whose sequence names match "
         "the genome's. Names may be species.sequence (bgh.scaffold_6) or the "
         "sequence alone (scaffold_6, as LAST writes them; each row of a block is "
         "then its own species). Right-click › Reference species picks another."),
        ("4. Read the rows",
         "One row per other species. Zoomed out: a bar where it aligns, darker for "
         "higher identity; a single line where it has no bases; a double line where "
         "the bases between do not align; blank where nothing aligns. Wider than "
         "300 kb, each alignment block is one bar. Zoomed in: bases that differ in "
         "their colour, then the letters (matching bases grey, or dots: right-click "
         "› Matching bases as dots), and an orange tick where the species has "
         "extra bases."),
        ("5. Hover",
         "The species' sequence and position, its base and strand, and the block's "
         "identity and score. On a tick: how many bases are inserted."),
        ("6. Rows",
         "Right-click › Show species hides rows. Track height or Show all rows for "
         "more of them."),
    ]),
]


# web addresses (widgets/web_open.py, backends/web_files.py, backends/track_hubs.py)
MANUAL.append(("Open files from the web", "File › Open genome from the web… (⇧⌘O) and "
               "Add tracks from the web… (⌥⌘O)", [
    ("1. Paste the address",
     "Open genome from the web takes one address: a genome file (FASTA, .fa.gz or "
     ".2bit), an assembly hub (hub.txt), a GenArk accession such as GCA_009914755.4, "
     "or a UCSC Genome Browser link (hgTracks?db=hg38). Add tracks from the web "
     "(also in the Tracks menu) takes track files (BAM, bigWig, VCF, GFF, BED, bigBed "
     "and the rest) and track hubs, one per line, for the genome in front. You can "
     "also copy links and press ⌘V over the tracks, or drop links from a web browser "
     "onto the window. Common genomes at the top of Open genome from the web open "
     "a model organism (human, mouse, rat, zebrafish, fruit fly, worm, yeast) or a "
     "crop or model plant (Arabidopsis, rice, maize, wheat, soybean, tomato) from "
     "UCSC in one click, with its genes (and conservation for human and mouse, "
     "RepeatMasker for the plants). The list is yours: click Edit list (or right-"
     "click a card) to add, change, remove or reorder genomes, each with its own "
     "address, tracks, place it opens at, colour and icon (one of the built-in icons or "
     "your own SVG or PNG picture); the + card adds a genome, filled in from the "
     "address you typed. Restore the original list goes back to the list the app "
     "came with. "
     "File › Browse online genomes… (or Browse all genomes… beside Common "
     "genomes) lists every genome UCSC offers (its own browser genomes and about "
     "55,000 GenArk assemblies) and the new Ensembl's genomes (about 25,000 "
     "assemblies with an Ensembl, RefSeq or community gene set), fetched once and "
     "read again weekly (Refresh lists reads them now); search by "
     "name, species, assembly or accession, and open one to tick its tracks. "
     "An Ensembl genome opens with the gene set of its date, so a saved session "
     "keeps the genes it was made with; a file that changed online since you last "
     "opened it is read again and its track says so; one that moved or was removed "
     "says so in plain words, and a copy you downloaded never changes. "
     "Tracks UCSC keeps as tables in its database are read through UCSC's data "
     "service, one sequence at a time; the ones the app cannot read are grey under "
     "Not supported (hover one for why). It shows them all "
     "as a table by group (UCSC browser genomes, each GenArk clade, GenArk's "
     "collections VGP, CCGP, HPRC, BRC and Global human references, Legacy (older "
     "NCBI assemblies), Ensembl, Favourites): click ☆ "
     "to keep a genome under Favourites, right-click to make it a Common genomes "
     "card. Tracks › Browse online tracks… lists every track UCSC has for the UCSC or "
     "GenArk genome in front, by group, with the shown ones ticked: tick to show, "
     "untick to hide. A track read from the web says \"Online\" under its name; "
     "right-click it and choose Download to this computer… to keep the whole file "
     "(and its index) in a folder: the track then reads that copy. "
     "The same list is the Online tracks section of the Browse tab (⌘1), "
     "for a genome opened from the web or linked to one: ticking "
     "a track there shows it at once, unticking hides it. "
     "Add tracks takes several addresses at once: "
     "paste many (one per line, or separated by spaces or commas) or select several "
     "under Recent with Shift or ⌘-click."),
    ("2. A genome",
     "A .2bit, or a FASTA with its .fai on the server (a bgzip .fa.gz also with its "
     ".gzi), opens at once and is read in pieces, as IGV and JBrowse do: only the "
     "list of sequences is fetched at first, then the bases of each chromosome you "
     "go to, in the background (the tracks show straight away, the bases a moment "
     "later). What was fetched is kept for next time. A FASTA without an index, or "
     "one packed with plain gzip, is downloaded whole once. Work that reads every "
     "base (such as a BUSCO search of the genome) asks before it fetches the rest. "
     "It opens as a new tab, with the tracks on the other lines, and from Recent "
     "genomes later."),
    ("3. Tracks",
     "BAM, bigWig and VCF (.vcf.gz with its .tbi or .csi on the server) are read in "
     "pieces: only the parts you look at are fetched, plus the places on each side, "
     "and kept, so a place seen once shows at once, even after a restart. A BAM "
     "needs its .bai or .csi beside it on the server. bigBed and bigGenePred, and "
     "GFF / GTF / BED packed with bgzip with their .tbi or .csi on the server, are "
     "read one sequence at a time when you first go there. Other files are "
     "downloaded whole (up to 4 GB)."),
    ("4. Track hubs",
     "The hub's tracks are listed with their names, grouped as in the hub. Tick the "
     "ones to show (the hub's own default tracks come ticked). Grey tracks cannot be "
     "shown yet; hover one for why. With an assembly hub, tick Open the hub's genome "
     "to open its genome too."),
    ("5. UCSC links",
     "A link with db= opens that genome (UCSC's .2bit, read in pieces), its hubs (hubUrl=) "
     "and its place (position=). A shared UCSC session (a /s/ link, or one with "
     "hgS_otherUserName=) opens here too: its genome, its place, the hub tracks that "
     "are on, custom tracks that are data files, and UCSC tracks that UCSC also offers "
     "as files (genes, MANE, conservation). Tracks kept only in UCSC's own database "
     "are named in a note. If UCSC does not answer the app, use My Data › My Sessions "
     "› Save settings to a local file in the UCSC browser and paste that file's path "
     "instead. Links with hgsid= are private to one browser and cannot be opened."),
    ("6. Coverage of a web BAM",
     "Show coverage needs the whole BAM, so it is fetched whole first (up to 4 GB). "
     "For larger ones, add a coverage bigWig, which hubs often have."),
    ("7. The web cache",
     "Cache… in either window shows how much is kept, and sets the limit (20 GB "
     "at first). Past the limit, the pieces used longest ago are removed and "
     "fetched again when needed. Clear removes them; genomes downloaded whole go only with Clear all. "
     "Sessions keep the web address of each file, so they open on another computer. "
     "Files from UCSC's download server (hgdownload) are read from UCSC's copy on "
     "Amazon S3, which is much faster; a file that copy lacks comes from UCSC. A "
     "genome's tracks are got ready side by side while the genome opens."),
    ("8. Online and local sessions",
     "A session whose genome is a web address is an online session. Online sessions "
     "are kept in Documents/EditBrowser/Online sessions, never in the web cache, so "
     "clearing the cache does not remove them; if the genome is no longer in the "
     "cache, it is opened from the web again. A session whose genome is a file on "
     "this computer is local. The Sessions list shows the two groups, Local and "
     "Online (marked 🌐)."),
]))


MANUAL.append(
    ("Genome and annotation files", "File › Open genome…, and Add tracks", [
        ("Genomes",
         "A FASTA (.fa, .fasta, .fna; a .fai index is made beside it the first time), "
         "a bgzip-compressed FASTA (.fa.gz with .fai and .gzi, as samtools faidx makes "
         "them; made the first time if missing) or a UCSC .2bit. All are read by "
         "position, so only the part on screen is read."),
        ("A FASTA compressed with gzip",
         "Plain gzip cannot be read by position. Opening one asks once to make a "
         "bgzip copy (<name>.bgzip.fa.gz, about as small, read by samtools too) or an "
         "uncompressed copy (<name>.fa) beside it, and opens the copy. The original "
         "is not changed; the copy is used again next time."),
        ("GenBank files",
         "A .gb, .gbk or .gbff file opened as a genome gives the genome and its "
         "annotation: the sequences are written once to <file>.fa beside it and the "
         "GenBank file is added as a track. Added as a track to a genome that is "
         "already open, it gives the annotation only. Genes, mRNAs and CDS become "
         "gene models (a CDS with no mRNA gets one); other features (repeats, mobile "
         "elements) are shown as they are. Sequence names are the VERSION "
         "(accession.version), else the LOCUS name."),
        ("Large indexed annotations",
         "A GFF3, GTF or BED compressed with bgzip and indexed with tabix "
         "(genes.gff3.gz with genes.gff3.gz.tbi or .csi) is read one sequence at a "
         "time, when that sequence is first shown, instead of all at once. To make "
         "one: sort it, bgzip it, then tabix -p gff genes.gff3.gz (tabix -p bed for "
         "a BED)."),
        ("bigBed, bigGenePred and bigNarrowPeak",
         "Add them as tracks (.bb, .bigBed). A bigBed with exons (BED12) and a "
         "bigGenePred are drawn as gene models, the transcripts of a bigGenePred "
         "grouped under their gene; they are read one sequence at a time. A "
         "bigNarrowPeak is drawn like a narrowPeak file (weak peaks lighter, a mark at "
         "the summit)."),
        ("Curating GenBank and bigBed genes",
         "View and edit works on a GenBank file and on a bigGenePred or BED12 "
         "bigBed as on a GFF: their gene models are written to a GFF3 edit copy, "
         "<name>.gb_curated.gff3, and edits go there. A BED file with 12 columns is "
         "now drawn with its exons and CDS too."),
    ]))

MANUAL.append(
    ("The top bar", "Above the tracks, right of the position", [
        ("Zoom", "− and + zoom out and in; the slider goes from the whole sequence "
         "(left) to single bases (right)."),
        ("Zoom to the marked region (S)",
         "The first icon (two brackets): drag on the ruler to mark a region, then "
         "click it, or press S."),
        ("Show the whole sequence", "The four corners: fits the sequence in the view."),
        ("Bookmark this view (B)",
         "The ribbon: adds a bookmark for the view, or for the region marked on the "
         "ruler (Bookmarks tab)."),
        ("Copy position",
         "The two sheets: puts the view, or the marked region, on the clipboard as "
         "chr:start-end (a tick shows it was copied). Paste it in another program, "
         "or in the position box of another window."),
        ("Export image (⇧⌘E)",
         "The picture: saves the view as PNG, PDF or SVG, like File › Export image…."),
        ("A narrow window", "When the side is narrow the buttons hide from the right; "
         "widen it to bring them back."),
    ]))


MANUAL.append(
    ("Menus and side panel", "Where each command lives", [
        ("The menu bar", "Every command is in a menu, with its key beside it: File, Edit, "
         "View, Tracks, Bookmarks, Curate, Team, Tools and Help."),
        ("The side panel", "Each tab has a menu of the same name: Browse goes with File "
         "and Tracks, Bookmarks with Bookmarks, Display with View › Display, Find with "
         "Edit › Find gene… (⌘F), Curate with Curate, Team with Team and Sessions with "
         "the session commands in File. ⌘1 to ⌘7 open "
         "the tabs; ⌘0 hides or shows the panel."),
        ("Right-click", "A right-click shows the commands for what you clicked, with the "
         "same names as in the menus."),
        ("Settings", "Settings (⌘,) holds what you set once for every genome: the theme "
         "and background (the theme is also on the Display tab), the read settings "
         "(Scroll wait, and Reads up to, Max reads and the sizes for marks on reads, "
         "which the Display tab shows too) and unloading hidden tabs."),
    ]))


MANUAL.append(
    ("Dark mode and background", "Settings (⌘,), in the EditBrowser menu on macOS; "
     "also View › Appearance", [
        ("Theme", "Same as system follows macOS or Windows, also when it changes; "
         "Light and Dark keep one look."),
        ("Background",
         "The colour of the side panel, the top bar, the name column and every "
         "window: White, Warm white, Cool grey or Grey; in dark mode Graphite, "
         "Charcoal or Near black. Each theme keeps its own."),
        ("What stays the same", "Read colours and every mark on them are the same in "
         "dark mode. Exported images stay light."),
    ]))


class ManualWindow(HelpWindow):
    """Help › Manual: how to do things, one topic per entry of ``MANUAL`` (the
    list on the left), searchable like the other Help windows."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__("Manual", "How to do things in EditBrowser", parent)
        self.setObjectName("ManualWindow")
        self.nav.setFixedWidth(250)         # topic names are longer than section names
        c = _colors(self)
        for title, note, steps in MANUAL:
            sec = self.add_section(title, note)
            for name, what in steps:
                row = _Row(f"{name} {what}", sec.card)
                rl = QVBoxLayout(row)
                rl.setContentsMargins(16, 8, 16, 8)
                rl.setSpacing(1)
                t = QLabel(name, row)
                t.setFont(_px_font(self, 13, QFont.Weight.Medium))
                rl.addWidget(t)
                d = QLabel(what, row)
                d.setWordWrap(True)
                d.setFont(_px_font(self, 11.5))
                d.setStyleSheet(f"color: {c['muted'].name()};")
                rl.addWidget(d)
                sec.card.add(row)
        self.footer.setText("Pick a topic on the left. Type to search.")
        self.finish()
        self.resize(880, 680)


MANUAL.append(
    ("Sessions and IGV", "File › Save session as…, Open session…, and the Sessions tab", [
        ("Saved in IGV's format",
         "A session whose genome is a file on this computer is saved as an IGV "
         "session (.xml), which IGV opens with File › Open Session… or by drag and "
         "drop. Older .rvgb sessions still open, and are written in the same IGV "
         "format when saved. Files in the session's folder are written relative to "
         "it, so IGV still finds them when the folder is moved."),
        ("What IGV shows",
         "The genome, the place in view, and the tracks IGV can read from this "
         "computer: GFF, GTF, BED, VCF, BAM and CRAM with their index, bigWig, "
         "bedGraph, bigBed and peak files, with their names, order, colours, heights, "
         "display mode, data range and shown or hidden. Bookmarks become IGV regions "
         "of interest."),
        ("What only EditBrowser shows",
         "Files from the web, missing files, BAM files without an index, and formats "
         "IGV cannot read (RepeatMasker .out, MAF, PAF, BLAST tables, methylation "
         "calls, GenBank) are left out of the IGV part, so IGV opens the session "
         "without an error. They are kept with bookmark notes, recent places and all "
         "EditBrowser track settings in a part of the file that IGV skips."),
        ("Opening IGV sessions",
         "File › Open session… and the Sessions tab also open sessions IGV saved (.xml). "
         "EditBrowser shows the genome, the place, the tracks it can read, their "
         "names, colours, heights, display mode and data range, and IGV's regions of "
         "interest as bookmarks. An IGV genome name such as hg38, or a GenArk "
         "accession, opens from UCSC. What EditBrowser cannot show (for example "
         ".seg or .tdf files) stays in the file for IGV when EditBrowser saves it."),
        ("UCSC sessions",
         "File › Open session… also opens a UCSC session saved to a file (UCSC: My Data › "
         "My Sessions › Save settings to a local file): its genome, place and tracks "
         "open from the web, as with File › Open genome from the web…."),
        ("Online sessions",
         "A session whose genome is a web address is still saved as before (.rvgb); "
         "IGV cannot open it."),
    ]))


MANUAL.append(
    ("Pictures of many regions", "File › Batch snapshots…, or Bookmarks › Pictures of "
     "all bookmarks…", [
        ("The list", "One region per line: a position (chr1:120,000-135,000, with a name "
         "after it if you like), a gene name, or lines of a BED file. From BED file, "
         "Bookmarks and Selected genes (the genes selected in the Curate list) add "
         "regions to it."),
        ("What is saved", "For each region the view goes there, waits until the reads "
         "and other tracks have loaded, and saves it as File › Export image… does: "
         "PNG, PDF or SVG, every track at full height. Files are numbered in list "
         "order (001_GeneA.png). The view goes back to where it was at the end."),
        ("A page of all pictures", "Tick Also make a page to get index.html in the same "
         "folder: open it in a web browser to flip through the pictures, or send the "
         "folder to a colleague who has no EditBrowser."),
        ("Tips", "The pictures have the width of the window and the tracks you show, so "
         "set those first. Around each region adds room on both sides. Stop ends the "
         "run; the pictures saved so far stay."),
    ]))

def show_manual(owner: QWidget) -> ManualWindow:
    """Open the Manual (one at a time)."""
    old = getattr(owner, "_manual_window", None)
    try:
        if old is not None and old.isVisible():
            old.raise_()
            old.activateWindow()
            return old
    except RuntimeError:                # already deleted
        pass
    w = ManualWindow(owner)
    owner._manual_window = w
    w.show()
    w.raise_()
    w.activateWindow()
    return w
