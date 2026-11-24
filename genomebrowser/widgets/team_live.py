"""Team curation, live: what arrives in the shared folder is seen within seconds.

* ``FolderWatcher`` watches the team folder (a file watcher, and a look every 10 s,
  since watchers miss changes on Dropbox / Google Drive / network folders) and says
  what changed once the files have stopped changing for 2 s (never a half-arrived
  file).
* ``ArrivalStrip`` is the strip over the top of the tracks: "Ben: shared 12 genes in
  block 14 · 2 min ago", with Get now / Show / ×.
* ``count_progress`` counts one person's work (genes, transcripts, genome share) on
  their own computer; it is written into their own file in the shared folder, so
  everyone sees everyone's numbers without a Sync.
* ``PersonRow``, ``ProgressDialog``, ``CommentDialog``, ``ThreadDialog``: the People,
  progress and comments parts of the Team page.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QEvent, QFileSystemWatcher, QObject, Qt, QTimer, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QSizePolicy,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from genome_vcs import team_files as tf
from genomebrowser.widgets import rail_style as rs

DONE_TAGS = ("Approved", "Finished", "Confirmed")
POLL_MS = 10_000          # the look at the folder's files, beside the watcher
STABLE_MS = 2_000         # a file is read once it stopped changing this long
APPROVED_BY = "approved_by"
APPROVED_AT = "approved_at"
APPROVED_WITH = "approved_with"     # the RNA tracks in use when it was approved


# ----------------------------------------------------------------------------- watching

class FolderWatcher(QObject):
    """Says ``changed(paths)`` when files of a team folder changed and have settled."""

    changed = Signal(list)

    def __init__(self, folder: tf.TeamFolder, parent=None, *, ignore=()) -> None:
        super().__init__(parent)
        self.folder = folder
        self.ignore = {str(p) for p in ignore}     # this computer's own files
        self._sig = self._look()
        self._pending = None
        self._fs = QFileSystemWatcher(self)
        self._fs.directoryChanged.connect(lambda _p: self._soon())
        self._fs.fileChanged.connect(lambda _p: self._soon())
        self._watch()
        self._poll = QTimer(self)
        self._poll.setInterval(POLL_MS)
        self._poll.timeout.connect(self.check)
        self._poll.start()
        self._quick = QTimer(self)
        self._quick.setSingleShot(True)
        self._quick.setInterval(300)
        self._quick.timeout.connect(self.check)
        self._stable = QTimer(self)
        self._stable.setSingleShot(True)
        self._stable.setInterval(STABLE_MS)
        self._stable.timeout.connect(self._settled)

    def _watch(self) -> None:
        root = self.folder.root
        want = [str(p) for p in (root, root / "people", root / "comments",
                                 self.folder.shared.parent) if p.is_dir()]
        if self.folder.shared.is_file():
            want.append(str(self.folder.shared))
        have = set(self._fs.directories()) | set(self._fs.files())
        new = [p for p in want if p not in have]
        if new:
            self._fs.addPaths(new)

    def _look(self) -> dict:
        try:
            return self.folder.signature()
        except OSError:
            return {}

    def _soon(self) -> None:
        self._quick.start()

    def absorb(self) -> None:
        """This computer just wrote to the folder: take the files as they are now."""
        self._sig = self._look()
        self._pending = None

    def check(self) -> None:
        now = self._look()
        if now == self._sig:
            self._pending = None
            return
        if now != self._pending:
            self._pending = now
            self._stable.start()

    def _settled(self) -> None:
        now = self._look()
        if now != self._pending:
            self._pending = now            # still arriving: wait again
            self._stable.start()
            return
        old = self._sig
        self._sig, self._pending = now, None
        self._watch()
        paths = sorted(p for p in set(old) | set(now)
                       if old.get(p) != now.get(p) and p not in self.ignore)
        if paths:
            self.changed.emit(paths)

    def stop(self) -> None:
        for t in (self._poll, self._quick, self._stable):
            t.stop()


# ----------------------------------------------------------------------------- counting

def unescape(v: str) -> str:
    from urllib.parse import unquote

    return unquote(v or "")


def credit(g, tr=None) -> str:
    """Who is credited with a gene (or one transcript): who approved it, else who
    last changed it."""
    for x in ([tr] if tr is not None else []) + list(g.transcripts):
        who = unescape(x.attrs.get(APPROVED_BY, ""))
        if who and x.tag in DONE_TAGS:
            return who
    return unescape(g.attrs.get("last_curator", ""))


def gene_done(g) -> bool:
    return bool(g.transcripts) and all(x.tag in DONE_TAGS for x in g.transcripts)


def block_length(b) -> int:
    return sum(max(0, end - start + 1) for _s, start, end in b.spans)


def count_progress(doc, me: str, *, confirmed: set[str] | None = None, blocks=None,
                   mine: list[int] | None = None, genome_bp: int = 0) -> dict:
    """One person's work on their own copy: genes done (every transcript approved,
    credited to them), how many of those a manager confirmed, transcripts approved,
    and the genome covered (each of their blocks: its length × the share of its genes
    done)."""
    from genome_vcs.repository import clean_name

    key = clean_name(me).lower()
    confirmed = confirmed or set()
    genes = conf = txs = 0
    for gid, g in doc.genes.items():
        if gene_done(g) and clean_name(credit(g)).lower() == key:
            genes += 1
            conf += gid in confirmed
        for tr in g.transcripts:
            if tr.tag in DONE_TAGS and clean_name(credit(g, tr)).lower() == key:
                txs += 1
    bp = 0
    for k in mine or []:
        b = blocks.get(k) if blocks is not None else None
        if b is None or not b.genes:
            continue
        done = sum(1 for gid in b.genes if gid in doc.genes and gene_done(doc.genes[gid]))
        bp += block_length(b) * done // len(b.genes)
    return {"genes": genes, "confirmed": conf, "transcripts": txs, "bp": int(bp),
            "genome_bp": int(genome_bp), "blocks": list(mine or [])}


def team_done(doc) -> dict:
    """The whole team's state on this copy: genes and transcripts done, of all."""
    g_all = len(doc.genes)
    t_all = sum(len(g.transcripts) for g in doc.genes.values())
    g_done = sum(1 for g in doc.genes.values() if gene_done(g))
    t_done = sum(1 for g in doc.genes.values() for x in g.transcripts if x.tag in DONE_TAGS)
    return {"genes": g_done, "genes_all": g_all, "transcripts": t_done,
            "transcripts_all": t_all}


def mb(bp: int) -> str:
    return f"{bp / 1e6:.1f} Mb" if bp >= 100_000 else f"{bp / 1e3:.1f} kb"


def progress_line(p: dict) -> str:
    """"812 genes ✓ (812 ✓✓) · 1,140 transcripts · 31.2 Mb (4.1 %)"."""
    if not p:
        return "no numbers yet"
    out = f"{p.get('genes', 0):,} genes ✓ ({p.get('confirmed', 0):,} ✓✓)" \
          f" · {p.get('transcripts', 0):,} transcripts"
    bp, total = int(p.get("bp", 0)), int(p.get("genome_bp", 0))
    if bp or total:
        out += f" · {mb(bp)}" + (f" ({100 * bp / total:.1f} %)" if total else "")
    return out


# ----------------------------------------------------------------------------- widgets

class ArrivalStrip(QFrame):
    """A slim one-line note over the top of the tracks: what teammates just did
    (qian 2026-11-23: the old box was tall and hid the genes). It goes by itself after
    a while (a note about your own region stays), or with ×; the Team page keeps the
    list."""

    STAY_MS = 12_000

    def __init__(self, host: QWidget) -> None:
        super().__init__(host)
        from PySide6.QtCore import QTimer

        self.setObjectName("arrivalStrip")
        self.host = host
        self.setStyleSheet(
            "QFrame#arrivalStrip { background: palette(base); border: 1px solid #c9ced6;"
            " border-radius: 13px; }"
            "QPushButton#stripClose { border: none; color: #8a8f98; font-size: 15px; }"
            "QPushButton#stripClose:hover { color: #303540; }")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(10, 2, 4, 2)
        lay.setSpacing(6)
        self.dot = rs.dot(rs.VIOLET, self)
        lay.addWidget(self.dot, 0, Qt.AlignmentFlag.AlignVCenter)
        self.text = QLabel("", self)
        self.text.setFont(rs.small_font(self, 0.5))
        self.text.setTextFormat(Qt.TextFormat.PlainText)
        self.text.setWordWrap(False)
        self.text.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
        lay.addWidget(self.text, 1, Qt.AlignmentFlag.AlignVCenter)
        self.get = rs.button("Get now", self)
        self.show_btn = rs.button("Show", self)
        self.close_btn = QPushButton("×", self)
        self.close_btn.setObjectName("stripClose")
        self.close_btn.setFlat(True)
        self.close_btn.setFixedSize(20, 20)
        self.close_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.close_btn.setToolTip("Close (the Team page keeps the list)")
        for b in (self.get, self.show_btn):
            b.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
            w = max(56, b.fontMetrics().horizontalAdvance(b.text()) + 20)
            b.setFixedWidth(w)
            b.setFixedHeight(20)
            lay.addWidget(b, 0, Qt.AlignmentFlag.AlignVCenter)
        lay.addWidget(self.close_btn, 0, Qt.AlignmentFlag.AlignVCenter)
        self.close_btn.clicked.connect(self.hide)
        self.setFixedHeight(28)
        self.lines: list[str] = []
        self._full = ""
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.timeout.connect(self._time_up)
        self.hide()
        host.installEventFilter(self)

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        if obj is self.host and event.type() == QEvent.Type.Resize and self.isVisible():
            self.place()
        return False

    def _time_up(self) -> None:
        if self.underMouse():
            self._timer.start(3000)             # read on: wait while the pointer is on it
        else:
            self.hide()

    def place(self) -> None:
        w = min(560, max(240, self.host.width() - 40))
        self.setFixedWidth(w)
        self.move((self.host.width() - w) // 2, 34)        # under the ruler
        self.raise_()
        self._elide()

    def _elide(self) -> None:
        room = max(40, self.text.width())
        self.text.setText(self.text.fontMetrics().elidedText(
            self._full, Qt.TextElideMode.ElideRight, room))

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        self._elide()

    def set_lines(self, lines: list[str], amber: bool = False, *, can_get: bool = True) -> None:
        self.lines = list(lines)
        if not lines:
            self.hide()
            return
        more = len(lines) - 1
        self._full = lines[0] + (f"  (+{more} more)" if more else "")
        self.setToolTip("\n".join(lines))
        self.dot.setStyleSheet(self.dot.styleSheet().replace(rs.VIOLET, rs.AMBER)
                               if amber else self.dot.styleSheet().replace(rs.AMBER, rs.VIOLET))
        self.get.setVisible(can_get)
        self.show()
        self.place()
        if amber:
            self._timer.stop()                  # about your own region: stays
        else:
            self._timer.start(self.STAY_MS)


class PersonRow(QFrame):
    """One person of the team: avatar, name (and Manager), where they work, their
    numbers. Click: go to their block; right-click: what can be done about them."""

    def __init__(self, name: str, role: str, line1: str, line2: str, color: str,
                 parent=None) -> None:
        super().__init__(parent)
        from genomebrowser.widgets.team_ui import _avatar

        self.name = name
        self.setObjectName("personRow")
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(6, 4, 6, 4)
        lay.setSpacing(8)
        lay.addWidget(_avatar(name, self, 20, color), 0, Qt.AlignmentFlag.AlignTop)
        col = QVBoxLayout()
        col.setSpacing(0)
        head = QHBoxLayout()
        head.setSpacing(6)
        who = QLabel(name, self)
        f = QFont(self.font())
        f.setWeight(QFont.Weight.DemiBold)
        who.setFont(f)
        head.addWidget(who)
        if role == tf.MANAGER:
            badge = QLabel("Manager", self)
            badge.setFont(rs.small_font(self, 2.5))
            badge.setStyleSheet(f"color: {rs.muted(self)}; border: 1px solid #c9ced6;"
                                " border-radius: 7px; padding: 0px 6px;")
            head.addWidget(badge)
        head.addStretch(1)
        col.addLayout(head)
        self.line1 = rs.note(line1, self, wrap=True)
        self.line2 = rs.note(line2, self, wrap=True)
        col.addWidget(self.line1)
        col.addWidget(self.line2)
        self.line2.setVisible(bool(line2))
        lay.addLayout(col, 1)
        self.setStyleSheet("QFrame#personRow { border-radius: 6px; }"
                           "QFrame#personRow:hover { background: palette(alternate-base); }")
        self.on_click = None
        self.on_menu = None
        for w in (self, self.line1, self.line2):
            w.setSizePolicy(QSizePolicy.Policy.Ignored, w.sizePolicy().verticalPolicy())
            w.setMinimumWidth(0)

    def mousePressEvent(self, event) -> None:  # noqa: N802
        pos = event.globalPosition().toPoint()
        if event.button() == Qt.MouseButton.RightButton:
            if self.on_menu is not None:
                self.on_menu(pos)
        elif self.on_click is not None:
            self.on_click(pos)


class ProgressDialog(QDialog):
    """Team > Progress…: everyone's numbers as a table."""

    HEAD = ["Person", "Genes ✓", "of them ✓✓", "Transcripts ✓", "Genome done",
            "Region", "Last active"]

    def __init__(self, parent, rows: list[list[str]]) -> None:
        super().__init__(parent)
        self.setWindowTitle("Team progress")
        self.resize(760, 320)
        box = QVBoxLayout(self)
        self.table = QTableWidget(len(rows), len(self.HEAD), self)
        self.table.setHorizontalHeaderLabels(self.HEAD)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        for r, row in enumerate(rows):
            for c, text in enumerate(row):
                it = QTableWidgetItem(text)
                if c:
                    it.setTextAlignment(Qt.AlignmentFlag.AlignRight
                                        | Qt.AlignmentFlag.AlignVCenter)
                self.table.setItem(r, c, it)
        box.addWidget(self.table, 1)
        box.addWidget(rs.note("Each person's numbers come from their own computer and "
                              "arrive within a minute, without a Sync. Genome done: each "
                              "of their blocks' length × the share of its genes done.",
                              self))
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close, self)
        bb.rejected.connect(self.reject)
        bb.accepted.connect(self.accept)
        box.addWidget(bb)


def _help_frame(dlg: QDialog, title: str, subtitle: str):
    """The Help windows' look for a small dialog (qian 2026-11-23): a title with a
    grey line under it, a hairline, the body, a hairline and a footer of light grey
    rounded buttons (no blue). Returns (body layout, footer layout, colours)."""
    from genomebrowser.widgets.help_dialogs import _colors, _px_font

    c = _colors(dlg)
    dlg.setStyleSheet(rs.RAIL_QSS)        # the rail's rounded fields and combo
    outer = QVBoxLayout(dlg)
    outer.setContentsMargins(0, 0, 0, 0)
    outer.setSpacing(0)
    head = QVBoxLayout()
    head.setContentsMargins(22, 16, 22, 12)
    head.setSpacing(2)
    t = QLabel(title, dlg)
    t.setFont(_px_font(dlg, 18, QFont.Weight.DemiBold))
    head.addWidget(t)
    if subtitle:
        sub = QLabel(subtitle, dlg)
        sub.setWordWrap(True)
        sub.setFont(_px_font(dlg, 12))
        sub.setStyleSheet(f"color: {c['muted'].name()};")
        sub.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        head.addWidget(sub)
    outer.addLayout(head)

    def line() -> None:
        ln = QFrame(dlg)
        ln.setFixedHeight(1)
        ln.setStyleSheet(f"background: {c['edge'].name()};")
        outer.addWidget(ln)

    line()
    body = QVBoxLayout()
    body.setContentsMargins(22, 14, 22, 14)
    body.setSpacing(10)
    outer.addLayout(body, 1)
    line()
    foot = QHBoxLayout()
    foot.setContentsMargins(22, 10, 16, 12)
    foot.setSpacing(8)
    outer.addLayout(foot)
    return body, foot, c


def _help_button(text: str, dlg: QDialog, c: dict) -> QPushButton:
    """A footer button as the Help windows' Close: light grey, grey edge, rounded."""
    from genomebrowser.widgets.help_dialogs import _button_qss

    b = QPushButton(text, dlg)
    b.setObjectName("helpButton")
    b.setAutoDefault(False)
    b.setDefault(False)
    # as low as the side panel's Sessions New / Save / Load (qian: 28 px too tall)
    from genomebrowser.widgets.genome_navigator import RAIL_FIELD_H

    b.setFont(rs.small_font(dlg))
    b.setFixedHeight(RAIL_FIELD_H + 2)
    b.setMinimumWidth(72)
    b.setCursor(Qt.CursorShape.PointingHandCursor)
    b.setStyleSheet(_button_qss("helpButton", c).replace("border-radius: 6px",
                                                         "border-radius: 5px"))
    return b


def _text_box_qss(c: dict) -> str:
    return (f"QPlainTextEdit {{ border: 1px solid {c['edge'].darker(110).name()};"
            f" border-radius: 8px; padding: 6px; background: {c['base'].name()}; }}"
            f"QPlainTextEdit:focus {{ border-color: {rs.ACCENT}; }}")


class CommentDialog(QDialog):
    """Write a comment (or a reply): to whom, and what. Looks like the Help
    windows: title and where on top, the rail's chevron combo, grey buttons."""

    def __init__(self, parent, title: str, about: str, names: list[str], to: str = "",
                 *, reply: bool = False, text: str = "", button: str = "") -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(500, 320)
        body, foot, c = _help_frame(self, title, about)
        self.to = rs.combo(self)
        self.to.addItems(["Managers", "Everyone"] + [n for n in names
                                                     if n not in ("Managers", "Everyone")])
        if to:
            i = self.to.findText(to)
            if i >= 0:
                self.to.setCurrentIndex(i)
        # a comment is for everyone in the team: no "To" to choose (qian 2026-11-23)
        self.to.hide()
        self.text = QPlainTextEdit(self)
        self.text.setPlaceholderText("Your comment…")
        self.text.setStyleSheet(_text_box_qss(c))
        if text:
            self.text.setPlainText(text)
        body.addWidget(self.text, 1)
        hint = QLabel("Everyone in the team sees it.", self)
        hint.setFont(rs.small_font(self))
        hint.setStyleSheet(f"color: {c['muted'].name()};")
        foot.addWidget(hint, 1)
        cancel = _help_button("Cancel", self, c)
        cancel.clicked.connect(self.reject)
        self.send = _help_button(button or ("Reply" if reply else "Add"), self, c)
        self.send.clicked.connect(self.accept)
        foot.addWidget(cancel)
        foot.addWidget(self.send)
        self.text.setFocus()

    def values(self) -> tuple[str, str]:
        return self.to.currentText(), self.text.toPlainText().strip()


def thread_html(h: dict) -> str:
    from html import escape

    from genomebrowser.widgets.team_ui import _ago

    def one(e: dict) -> str:
        return (f"<b>{escape(e.get('by', '?'))}</b> <span style='color:#7a828c'>"
                f"{escape(_ago(e.get('at', '')))}</span><br>"
                + escape(e.get("text", "")).replace("\n", "<br>"))
    parts = [one(h)] + [one(r) for r in h.get("replies", [])]
    if h.get("done"):
        parts.append(f"<span style='color:#7a828c'>Marked done by "
                     f"{escape(h.get('done_by', '?'))}</span>")
    return "<br><br>".join(parts)


class ThreadDialog(QDialog):
    """The conversation on a gene (or one thread): every comment and reply in
    time order as rounded cards, a reply box and Mark done (no Go there: qian 2026-11-23). The author
    of a line can edit it ("Edit" on its card; kept in ``edits``: {id: text}).
    qian 2026-11-23: one conversation per gene, a reply shows under it."""

    def __init__(self, parent, h: dict, where: str, me: str = "",
                 threads: list[dict] | None = None) -> None:
        super().__init__(parent)
        from genome_vcs.repository import clean_name

        self.thread = h
        self.threads = list(threads or [h])
        self.edits: dict[str, str] = {}
        self._me = clean_name(me).lower() if me else ""
        self.setWindowTitle("Comments")
        self.resize(520, 460)
        body, foot, c = _help_frame(self, "Comments", where)
        self._c = c
        from PySide6.QtWidgets import QScrollArea

        area = QScrollArea(self)
        area.setWidgetResizable(True)
        area.setFrameShape(QFrame.Shape.NoFrame)
        area.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        inner = QWidget(area)
        inner.setObjectName("threadPage")
        inner.setStyleSheet("QWidget#threadPage { background: transparent; }")
        lay = QVBoxLayout(inner)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(8)
        lines = sorted((e for x in self.threads for e in [x] + list(x.get("replies", []))),
                       key=lambda e: (e.get("at", ""), e.get("id", "")))
        self.cards: dict[str, QLabel] = {}
        for e in lines:
            lay.addWidget(self._card(inner, e))
        all_done = all(x.get("done") for x in self.threads)
        if all_done:
            done = QLabel(f"Marked done by {self.threads[0].get('done_by', '?')}", inner)
            done.setStyleSheet(f"color: {c['muted'].name()};")
            lay.addWidget(done)
        lay.addStretch(1)
        area.setWidget(inner)
        body.addWidget(area, 1)
        self.reply = QPlainTextEdit(self)
        self.reply.setPlaceholderText("Reply…")
        self.reply.setFixedHeight(76)
        self.reply.setStyleSheet(_text_box_qss(c))
        body.addWidget(self.reply)
        # not "self.done": that would hide QDialog.done(), which Close and Mark
        # done go through (the app printed "QPushButton is not callable" and quit)
        self.done_btn = _help_button("Open again" if all_done else "Mark done", self, c)
        self.send = _help_button("Reply", self, c)
        close = _help_button("Close", self, c)
        close.clicked.connect(self.reject)
        foot.addWidget(self.done_btn)
        foot.addStretch(1)
        foot.addWidget(close)
        foot.addWidget(self.send)
        self.choice = ""
        self.done_btn.clicked.connect(lambda: self._end("done"))
        self.send.clicked.connect(lambda: self._end("reply") if self.text() else None)
        self.reply.setFocus()

    def _card(self, parent: QWidget, e: dict) -> QFrame:
        from html import escape

        from genome_vcs.repository import clean_name
        from genomebrowser.widgets.team_ui import _ago

        c = self._c
        card = QFrame(parent)
        card.setObjectName("threadCard")
        card.setStyleSheet(
            f"QFrame#threadCard {{ background: {c['base'].name()};"
            f" border: 1px solid {c['edge'].name()}; border-radius: 10px; }}")
        cl = QVBoxLayout(card)
        cl.setContentsMargins(12, 8, 12, 10)
        cl.setSpacing(3)
        top = QHBoxLayout()
        top.setSpacing(6)
        when = _ago(e.get("at", "")) + (" · edited" if e.get("edited") else "")
        who = QLabel(f"<b>{escape(e.get('by', '?'))}</b>&nbsp;&nbsp;<span style="
                     f"'color:{c['muted'].name()}'>{escape(when)}</span>", card)
        who.setTextFormat(Qt.TextFormat.RichText)
        top.addWidget(who, 1)
        if self._me and clean_name(e.get("by", "")).lower() == self._me and e.get("id"):
            edit = rs.link("Edit", card, 18)
            edit.setFont(rs.small_font(card))
            edit.clicked.connect(lambda _c=False, e=e: self._edit(e))
            top.addWidget(edit, 0)
        cl.addLayout(top)
        text = QLabel(card)
        text.setWordWrap(True)
        text.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        text.setText(e.get("text", ""))
        cl.addWidget(text)
        self.cards[e.get("id", "")] = text
        return card

    def _edit(self, e: dict) -> None:
        """Change the text of one's own comment (saved when the window closes)."""
        try:
            cid = e.get("id", "")
            now = self.edits.get(cid, e.get("text", ""))
            d = CommentDialog(self, "Edit comment", "", [], reply=True, text=now,
                              button="Save")
            if d.exec() != QDialog.DialogCode.Accepted:
                return
            new = d.values()[1]
            if new and new != e.get("text", ""):
                self.edits[cid] = new
                self.cards[cid].setText(new)
        except Exception:                  # noqa: BLE001 - a Qt handler must not raise
            return

    def text(self) -> str:
        return self.reply.toPlainText().strip()

    def _end(self, what: str) -> None:
        self.choice = what
        self.accept()


def comment_where(h: dict) -> str:
    a = h.get("about") or {}
    kind, ident, where = a.get("kind", ""), a.get("id", ""), a.get("where", "")
    if kind == "gene":
        return f"On gene {ident}" + (f" ({where})" if where else "")
    if kind == "block":
        return f"On block {ident}" + (f" ({where})" if where else "")
    return ""


def thread_is_for(h: dict, me: str, manager: bool) -> bool:
    """A thread asks something of ``me``: sent to them (or to everyone, or to the
    managers when they are one), or they wrote in it and someone answered."""
    from genome_vcs.repository import clean_name

    key = clean_name(me).lower()
    to = h.get("to", "")
    if clean_name(h.get("by", "")).lower() == key:
        return any(clean_name(r.get("by", "")).lower() != key for r in h.get("replies", []))
    return to == "Everyone" or (to == "Managers" and manager) or \
        clean_name(to).lower() == key


def unread(threads: list[dict], me: str, manager: bool, seen: str) -> int:
    """Open threads for ``me`` with a line by someone else after ``seen`` (a time)."""
    from genome_vcs.repository import clean_name

    key = clean_name(me).lower()
    n = 0
    for h in threads:
        if h.get("done") or not thread_is_for(h, me, manager):
            continue
        lines = [h] + h.get("replies", [])
        if any(e.get("at", "") > seen and clean_name(e.get("by", "")).lower() != key
               for e in lines):
            n += 1
    return n


def evidence_names(canvas) -> list[str]:
    """The RNA tracks the gene checks use now (file names)."""
    from genomebrowser.backends import genome_tracks as gt

    out = []
    for x in getattr(canvas, "tracks", []):
        if x.kind != gt.KIND_ALIGNMENT or x.settings.get("gene_checks") is False:
            continue
        try:
            if x.has_junction_cache() and x.has_spliced_reads():
                out.append(Path(x.path).name)
        except (AttributeError, OSError):
            continue
    return sorted(out)
