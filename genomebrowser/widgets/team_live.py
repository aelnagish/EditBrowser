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
    QComboBox,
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
    """The strip over the top of the tracks: what teammates just did. It stays until
    acted on or closed."""

    def __init__(self, host: QWidget) -> None:
        super().__init__(host)
        self.setObjectName("arrivalStrip")
        self.host = host
        self.setStyleSheet(
            "QFrame#arrivalStrip { background: palette(base); border: 1px solid #c9ced6;"
            " border-radius: 8px; }")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(10, 5, 6, 5)
        lay.setSpacing(6)
        self.dot = rs.dot(rs.VIOLET, self)
        lay.addWidget(self.dot, 0, Qt.AlignmentFlag.AlignVCenter)
        self.text = QLabel("", self)
        self.text.setFont(rs.small_font(self, 0.5))
        self.text.setTextFormat(Qt.TextFormat.RichText)
        self.text.setWordWrap(True)
        self.text.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        lay.addWidget(self.text, 1)
        self.get = rs.button("Get now", self)
        self.show_btn = rs.button("Show", self)
        self.close_btn = QPushButton("×", self)
        self.close_btn.setFlat(True)
        self.close_btn.setFixedSize(20, 20)
        self.close_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.close_btn.setToolTip("Close (the Team page keeps the list)")
        for b in (self.get, self.show_btn):
            b.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
            w = max(64, b.fontMetrics().horizontalAdvance(b.text()) + 24)
            b.setMinimumWidth(w)
            b.setFixedWidth(w)
            lay.addWidget(b, 0)
        lay.addWidget(self.close_btn)
        self.close_btn.clicked.connect(self.hide)
        self.lines: list[str] = []
        self.hide()
        host.installEventFilter(self)

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        if obj is self.host and event.type() == QEvent.Type.Resize and self.isVisible():
            self.place()
        return False

    def place(self) -> None:
        w = min(620, max(240, self.host.width() - 40))
        self.setFixedWidth(w)
        self.adjustSize()
        self.move((self.host.width() - w) // 2, 34)        # under the ruler
        self.raise_()

    def set_lines(self, lines: list[str], amber: bool = False, *, can_get: bool = True) -> None:
        self.lines = list(lines)
        if not lines:
            self.hide()
            return
        from html import escape

        shown = lines[:3]
        more = len(lines) - len(shown)
        self.text.setText("<br>".join(escape(x) for x in shown)
                          + (f"<br><i>and {more} more on the Team page</i>" if more else ""))
        self.dot.setStyleSheet(self.dot.styleSheet().replace(rs.VIOLET, rs.AMBER)
                               if amber else self.dot.styleSheet().replace(rs.AMBER, rs.VIOLET))
        self.get.setVisible(can_get)
        self.show()
        self.place()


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


class CommentDialog(QDialog):
    """Write a comment (or a reply): to whom, and what."""

    def __init__(self, parent, title: str, about: str, names: list[str], to: str = "",
                 *, reply: bool = False) -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(460, 240)
        box = QVBoxLayout(self)
        if about:
            box.addWidget(rs.note(about, self))
        row = QHBoxLayout()
        self.to = QComboBox(self)
        self.to.addItems(["Managers", "Everyone"] + [n for n in names
                                                     if n not in ("Managers", "Everyone")])
        if to:
            i = self.to.findText(to)
            if i >= 0:
                self.to.setCurrentIndex(i)
        if not reply:
            row.addWidget(QLabel("To:", self))
            row.addWidget(self.to, 1)
            box.addLayout(row)
        self.text = QPlainTextEdit(self)
        self.text.setPlaceholderText("Your comment…")
        box.addWidget(self.text, 1)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                              | QDialogButtonBox.StandardButton.Cancel, self)
        bb.button(QDialogButtonBox.StandardButton.Ok).setText("Send" if not reply else "Reply")
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        box.addWidget(bb)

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
    """One comment thread: read it, reply, mark it done, or go to its gene."""

    def __init__(self, parent, h: dict, where: str) -> None:
        super().__init__(parent)
        self.thread = h
        self.setWindowTitle("Comment")
        self.resize(480, 360)
        box = QVBoxLayout(self)
        top = rs.note(where, self)
        box.addWidget(top)
        view = QLabel(thread_html(h), self)
        view.setWordWrap(True)
        view.setTextFormat(Qt.TextFormat.RichText)
        view.setAlignment(Qt.AlignmentFlag.AlignTop)
        view.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        box.addWidget(view, 1)
        self.reply = QPlainTextEdit(self)
        self.reply.setPlaceholderText("Reply…")
        self.reply.setFixedHeight(70)
        box.addWidget(self.reply)
        row = QHBoxLayout()
        self.go = rs.button("Go there", self)
        self.done = rs.button("Open again" if h.get("done") else "Mark done", self)
        self.send = rs.button("Reply", self)
        close = rs.button("Close", self)
        close.clicked.connect(self.reject)
        for b in (self.go, self.done):
            row.addWidget(b)
        row.addStretch(1)
        row.addWidget(self.send)
        row.addWidget(close)
        box.addLayout(row)
        self.go.setVisible(bool(where))
        self.choice = ""
        self.go.clicked.connect(lambda: self._end("go"))
        self.done.clicked.connect(lambda: self._end("done"))
        self.send.clicked.connect(lambda: self._end("reply") if self.text() else None)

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
