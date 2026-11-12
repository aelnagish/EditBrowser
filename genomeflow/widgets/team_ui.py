"""The Team menu: curating gene models as a team with genome_vcs.

genome_vcs (a package of its own, beside genomeflow) keeps every version of the curated
annotation in ``<file>.gvcs`` next to it: commits, one branch per curator, and a merge
that works gene by gene, then transcript by transcript. A *shared copy* is one more
``.gvcs`` file in a folder everyone reaches (a network drive, Dropbox, a USB stick):
Share sends your branch there, Get others' work brings theirs back and merges it. No git,
no server, no account."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QSettings, Qt
from PySide6.QtGui import QFont, QGuiApplication
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSizePolicy,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from genome_vcs import Repository, VCSError
from genome_vcs import diff as vdiff
from genome_vcs.repository import SHARED, clean_name
from genomeflow.widgets import rail_style as rs

BRANCH_PREFIX = "curator/"
_NAME_KEY = "team/name"


def _where(place) -> str:
    seqid, start, end, _s = place
    return f"{seqid}:{start:,}-{end:,}" if seqid else ""


class ConflictDialog(QDialog):
    """Genes both curators changed differently: what each side did, and which to keep."""

    def __init__(self, items, go_to, parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Resolve conflicts")
        self.resize(820, 380)
        box = QVBoxLayout(self)
        box.addWidget(QLabel(
            f"{len(items)} gene(s) were changed differently by you and by the other "
            "curator. Pick the version to keep; Go to shows the gene (the track shows "
            "yours until you apply).", self))
        self.table = QTableWidget(len(items), 6, self)
        self.table.setHorizontalHeaderLabels(["Gene", "Where", "You changed",
                                              "They changed", "Keep", ""])
        self.table.verticalHeader().setVisible(False)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(3, QHeaderView.ResizeMode.Stretch)
        self.choice: dict[str, QComboBox] = {}
        for r, c in enumerate(items):
            where = _where(c.place)

            def said(text):
                if text is None:
                    return "deleted it" if c.base is not None else "-"
                if c.base is None:
                    return "added it"
                return "; ".join(vdiff.describe(c.base, text)) or "-"

            mine, theirs = said(c.ours), said(c.theirs)
            for col, text in enumerate((c.unit, where, mine, theirs)):
                item = QTableWidgetItem(text)
                item.setToolTip(text)
                self.table.setItem(r, col, item)
            combo = QComboBox(self)
            combo.addItem("Mine" + ("" if c.ours is not None else " (deleted)"), "ours")
            combo.addItem("Theirs" + ("" if c.theirs is not None else " (deleted)"), "theirs")
            if c.base is not None:
                combo.addItem("As it was before both", "base")
            self.table.setCellWidget(r, 4, combo)
            self.choice[c.unit] = combo
            go = QPushButton("Go to", self)
            go.clicked.connect(lambda _on=False, w=where: go_to(w))
            self.table.setCellWidget(r, 5, go)
        box.addWidget(self.table, 1)
        buttons = QDialogButtonBox(self)
        buttons.addButton("Apply and finish the merge", QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        box.addWidget(buttons)

    def choices(self) -> dict[str, str]:
        return {gid: combo.currentData() for gid, combo in self.choice.items()}


class HistoryDialog(QDialog):
    """The commits of this branch: what each changed, and going back (revert one commit,
    or restore the annotation as it was at one)."""

    def __init__(self, team_menu: "TeamMenu", repo: Repository, gene: str | None = None,
                 ref: str | None = None):
        super().__init__(team_menu.owner)
        self.team, self.repo, self.gene = team_menu, repo, gene
        self.setWindowTitle(f"History of {gene}" if gene else
                            f"{_who(ref)}'s save points" if ref else "History")
        self.resize(760, 440)
        box = QVBoxLayout(self)
        if gene:
            self.rows = [c for c, _t in repo.history(gene)]
        else:
            tip = (repo.ref(SHARED + ref) or ref) if ref else None
            self.rows = repo.log(tip)
        self.table = QTableWidget(len(self.rows), 4, self)
        self.table.setHorizontalHeaderLabels(["When", "Who", "What", "Commit"])
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        for r, c in enumerate(self.rows):
            for col, text in enumerate((c.time.replace("T", " ")[:16], c.author, c.message,
                                        c.short)):
                self.table.setItem(r, col, QTableWidgetItem(text))
        self.table.itemSelectionChanged.connect(self._show)
        box.addWidget(self.table, 2)
        self.details = QPlainTextEdit(self)
        self.details.setReadOnly(True)
        box.addWidget(self.details, 1)
        row = QHBoxLayout()
        self.revert = QPushButton("Undo this commit", self)
        self.revert.clicked.connect(self._revert)
        self.restore = QPushButton(f"Restore {gene} as it was here" if gene
                                   else "Restore everything as it was here", self)
        self.restore.clicked.connect(self._restore)
        self.export = QPushButton("Export as GFF3…", self)
        self.export.clicked.connect(self._export)
        close = QPushButton("Close", self)
        close.clicked.connect(self.accept)
        for b in (self.revert, self.restore, self.export):
            row.addWidget(b)
        row.addStretch(1)
        row.addWidget(close)
        box.addLayout(row)
        for b in (self.revert, self.restore):
            b.setEnabled(ref is None)       # going back is for your own branch
        if self.rows:
            self.table.selectRow(0)

    def current(self):
        r = self.table.currentRow()
        return self.rows[r] if 0 <= r < len(self.rows) else None

    def _show(self) -> None:
        c = self.current()
        if c is None:
            return
        changes = self.repo.diff(c.parent, c.id) if c.parent else []
        if self.gene:
            changes = [x for x in changes if x.unit == self.gene]
        head = f"{c.message}\n{c.author}, {c.time}  ({c.short})\n\n"
        self.details.setPlainText(head + ("\n".join(str(x) for x in changes)
                                          or "First version." if not c.parent else
                                          "\n".join(str(x) for x in changes) or "-"))

    def _export(self) -> None:
        c = self.current()
        if c is not None:
            self.team.export_version(c.id, f"{c.author}, {c.time[:16].replace('T', ' ')}")

    def _revert(self) -> None:
        c = self.current()
        if c is not None and self.team.revert(c.id):
            self.accept()

    def _restore(self) -> None:
        c = self.current()
        if c is not None and self.team.restore(c.id, [self.gene] if self.gene else None):
            self.accept()


def _who(branch: str) -> str:
    """curator/Alice -> Alice; other branches keep their name."""
    return branch[len(BRANCH_PREFIX):] if branch.startswith(BRANCH_PREFIX) else branch


def _ago(iso: str) -> str:
    import datetime as _dt

    try:
        when = _dt.datetime.fromisoformat(iso)
    except (TypeError, ValueError):
        return ""
    if when.tzinfo is None:
        when = when.replace(tzinfo=_dt.timezone.utc)
    s = (_dt.datetime.now(_dt.timezone.utc) - when).total_seconds()
    if s < 90:
        return "just now"
    if s < 3600:
        return f"{int(s // 60)} min ago"
    if s < 86400:
        return f"{int(s // 3600)} h ago"
    if s < 86400 * 2:
        return "yesterday"
    return when.astimezone().strftime("%d %b")


def _avatar(name: str, parent, size: int = 22) -> QLabel:
    from genomeflow.widgets.genome_navigator import BOOKMARK_COLORS

    color = BOOKMARK_COLORS[sum(map(ord, name)) % len(BOOKMARK_COLORS)]
    a = QLabel((name[:1] or "?").upper(), parent)
    a.setFixedSize(size, size)
    a.setAlignment(Qt.AlignmentFlag.AlignCenter)
    f = rs.small_font(parent, 1.0)
    f.setWeight(QFont.Weight.DemiBold)
    a.setFont(f)
    a.setStyleSheet(f"background: {color}; color: white; border-radius: {size // 2}px;")
    return a


class _MateRow(QFrame):
    """One teammate: who, how much new work they have for you, when they last saved."""

    def __init__(self, name: str, detail: str, new: int, parent=None) -> None:
        super().__init__(parent)
        self.setObjectName("mateRow")
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(6, 4, 6, 4)
        lay.setSpacing(8)
        lay.addWidget(_avatar(name, self, 20))
        col = QVBoxLayout()
        col.setSpacing(0)
        who = QLabel(name, self)
        f = QFont(self.font())
        f.setWeight(QFont.Weight.DemiBold)
        who.setFont(f)
        col.addWidget(who)
        col.addWidget(rs.note(detail, self, wrap=False))
        lay.addLayout(col, 1)
        if new:
            badge = QLabel(f"{new} new", self)
            badge.setFont(rs.small_font(self, 2.5))
            badge.setStyleSheet(f"color: white; background: {rs.ACCENT}; border-radius: 8px;"
                                " padding: 1px 7px;")
            lay.addWidget(badge, 0, Qt.AlignmentFlag.AlignVCenter)
        self.setStyleSheet("QFrame#mateRow { border-radius: 6px; }"
                           "QFrame#mateRow:hover { background: palette(alternate-base); }")
        self.on_click = None

    def mousePressEvent(self, event) -> None:  # noqa: N802
        if self.on_click is not None:
            self.on_click(event.globalPosition().toPoint())


class TeamPanel(QWidget):
    """The Team section of the navigator rail.

    Not in a team yet: what team work is, and Start / Join. In a team: who you are and
    where the shared copy is, what is waiting (edits not in a save point, save points
    not shared, teammates' new work), one Sync button that does all of it, the
    teammates with their new work, and the history of the gene selected."""

    def __init__(self, team_menu: "TeamMenu") -> None:
        super().__init__()
        from genomeflow.widgets.track_item_popup import HoverTipBinder

        self.team = team_menu
        self.hints = HoverTipBinder(self)
        self._cache_key = None
        self._mates: list = []
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(8)
        self.buttons: dict[str, QPushButton] = {}

        # header: ⋯ (everything, as the Team menu); placed by GeneEditor.attach_team
        self.more = rs.more_button(self)
        menu = QMenu(self.more)
        menu.aboutToShow.connect(lambda: self.team.fill(menu))
        self.more.setMenu(menu)
        self.hints.bind(self.more, "Every Team command")

        # ---- not in a team
        self.intro = QWidget(self)
        ib = QVBoxLayout(self.intro)
        ib.setContentsMargins(0, 0, 0, 0)
        ib.setSpacing(6)
        self.intro_text = rs.note(
            "Curate this annotation with others. Each curator keeps their own copy; one "
            "shared file in a folder you all reach (network drive, Dropbox, USB stick) "
            "carries the work between you, gene by gene. No server or account.", self)
        ib.addWidget(self.intro_text)
        self.buttons["setup"] = rs.button("Start a team project…", self, primary=True)
        self.buttons["join"] = rs.button("Join a team…", self)
        self.buttons["join"].setFixedHeight(self.buttons["setup"].height())
        ib.addWidget(self.buttons["setup"])
        ib.addWidget(self.buttons["join"])
        self.intro_hint = rs.note("", self)
        ib.addWidget(self.intro_hint)
        box.addWidget(self.intro)

        # ---- in a team
        self.body = QWidget(self)
        bb = QVBoxLayout(self.body)
        bb.setContentsMargins(0, 0, 0, 0)
        bb.setSpacing(8)
        me = QHBoxLayout()
        me.setSpacing(8)
        self.avatar_host = QHBoxLayout()
        self.avatar_host.setContentsMargins(0, 0, 0, 0)
        me.addLayout(self.avatar_host)
        col = QVBoxLayout()
        col.setSpacing(0)
        from genomeflow.widgets.genome_navigator import _ElidedLabel

        # bold: the branch you work on; below, one line: the shared copy (middle "…",
        # the full path on hover, Reveal in Finder / Copy file path on right-click)
        self.me = _ElidedLabel("", self)
        f = QFont(self.me.font())
        f.setWeight(QFont.Weight.DemiBold)
        self.me.setFont(f)
        col.addWidget(self.me)

        def line(caption: str):
            row = QHBoxLayout()
            row.setContentsMargins(0, 0, 0, 0)
            row.setSpacing(4)
            cap = rs.note(caption, self, wrap=False)
            cap.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Preferred)
            row.addWidget(cap)
            val = _ElidedLabel("", self)
            val.setFont(rs.small_font(self))
            val.setStyleSheet(f"color: {rs.muted(self)};")
            row.addWidget(val, 1)
            col.addLayout(row)
            return cap, val

        _c, self.branch = line("Branch:")
        self.shared_lbl, self.where = line("Shared:")
        self.where.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.where.customContextMenuRequested.connect(self._shared_menu)
        me.addLayout(col, 1)
        bb.addLayout(me)

        # what is waiting: three short lines with a coloured dot each
        self.waiting = QVBoxLayout()
        self.waiting.setSpacing(2)
        bb.addLayout(self.waiting)

        # conflicts: an amber card instead of Sync
        self.conflict_box = QFrame(self)
        self.conflict_box.setObjectName("conflictBox")
        self.conflict_box.setStyleSheet(
            f"QFrame#conflictBox {{ border: 1px solid {rs.AMBER}; border-radius: 6px;"
            " background: rgba(199,119,0,0.08); }")
        cb = QVBoxLayout(self.conflict_box)
        cb.setContentsMargins(8, 6, 8, 8)
        cb.setSpacing(6)
        self.conflict_text = QLabel("", self)
        self.conflict_text.setWordWrap(True)
        self.conflict_text.setFont(rs.small_font(self))
        cb.addWidget(self.conflict_text)
        self.buttons["resolve"] = rs.button("Resolve conflicts…", self, primary=True)
        cb.addWidget(self.buttons["resolve"])
        bb.addWidget(self.conflict_box)

        self.buttons["sync"] = rs.button("Sync with team", self, primary=True)
        self.hints.bind(self.buttons["sync"],
                        "Make a save point of your edits, bring in every teammate's new "
                        "work (gene by gene), and share yours, in one go")
        bb.addWidget(self.buttons["sync"])
        row = QHBoxLayout()
        row.setSpacing(6)
        for key, text, tip in (
                ("commit", "Save point…", "Keep this version with a short note "
                                          "(a commit). Only you see it until you share"),
                ("changes", "Changes", "What changed since your last save point"),
                ("history", "History", "Every save point, yours and merged ones; undo one "
                                       "or go back to one")):
            b = rs.button(text, self)
            self.hints.bind(b, tip)
            self.buttons[key] = b
            row.addWidget(b, 1)
        bb.addLayout(row)
        self.result = rs.note("", self)
        bb.addWidget(self.result)

        # teammates
        mates_head = QHBoxLayout()
        mates_head.addWidget(rs.subhead("TEAMMATES", self))
        mates_head.addStretch(1)
        self.fetched = rs.note("", self, wrap=False)
        self.fetched.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        mates_head.addWidget(self.fetched)
        bb.addLayout(mates_head)
        self.mates = QVBoxLayout()
        self.mates.setSpacing(2)
        bb.addLayout(self.mates)
        self.mates_empty = rs.note("No one else has shared work yet. Colleagues join with "
                                   "Join a team and the shared copy.", self)
        bb.addWidget(self.mates_empty)

        # the gene selected
        self.gene_head = rs.subhead("THIS GENE", self)
        bb.addWidget(self.gene_head)
        gl = QHBoxLayout()
        gl.setSpacing(6)
        self.gene_line = rs.note("", self)
        gl.addWidget(self.gene_line, 1)
        self.buttons["gene"] = rs.link("History", self, height=18)
        self.buttons["gene"].setFont(rs.small_font(self))
        gl.addWidget(self.buttons["gene"], 0, Qt.AlignmentFlag.AlignTop)
        bb.addLayout(gl)
        box.addWidget(self.body)

        # commands only in ⋯ (kept here so every command has a widget to enable)
        for key in ("push", "get", "branch", "export", "relink"):
            self.buttons[key] = QPushButton(self)
            self.buttons[key].hide()
        for key, _text, slot in team_menu.COMMANDS:
            self.buttons[key].clicked.connect(
                lambda _on=False, f=getattr(team_menu, slot): (f(), self.refresh()))
        for w in (self, self.where, self.intro_text, *self.buttons.values()):
            w.setSizePolicy(QSizePolicy.Policy.Ignored, w.sizePolicy().verticalPolicy())
            w.setMinimumWidth(0)
        self.buttons["gene"].setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self.setStyleSheet(rs.RAIL_QSS)

    def _shared_menu(self, pos) -> None:
        """Right-click on the shared copy: show it in Finder, or copy its path."""
        import platform as _platform

        from genomeflow.ui.platform import reveal_in_file_manager

        repo = self.team.repo()
        if repo is None or not repo.remote:
            return
        path = Path(repo.remote)
        menu = QMenu(self)
        system = _platform.system()
        reveal = ("Reveal in Finder" if system == "Darwin" else
                  "Show in Explorer" if system == "Windows" else "Show in File Manager")
        menu.addAction(reveal, lambda: reveal_in_file_manager(path)).setEnabled(path.exists())
        menu.addAction("Copy file path",
                       lambda: QGuiApplication.clipboard().setText(str(path)))
        menu.exec(self.where.mapToGlobal(pos))

    # ------------------------------------------------------------------ filling

    @staticmethod
    def _clear(lay) -> None:
        while lay.count():
            item = lay.takeAt(0)
            w = item.widget()
            if w is not None:
                w.hide()
                w.setParent(None)
                w.deleteLater()
            elif item.layout() is not None:
                TeamPanel._clear(item.layout())

    def _wait_line(self, color: str, text: str) -> None:
        row = QHBoxLayout()
        row.setSpacing(6)
        row.addWidget(rs.dot(color, self), 0, Qt.AlignmentFlag.AlignVCenter)
        lab = QLabel(text, self)
        lab.setFont(rs.small_font(self))
        lab.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        row.addWidget(lab, 1)
        self.waiting.addLayout(row)

    def refresh(self) -> None:
        state = self.team.state()
        for key, b in self.buttons.items():
            b.setEnabled(state["enabled"].get(key, False))
        on = state["repo"] is not None
        self.intro.setVisible(not on)
        self.body.setVisible(on)
        if not on:
            self.intro_hint.setText(
                "" if state["enabled"]["setup"] else
                "To start one, open an annotation for editing first (right-click a GFF3 "
                "track: Edit gene models). Joining needs nothing open.")
            self.intro_hint.setVisible(bool(self.intro_hint.text()))
            return
        info = self.team.overview()
        repo = state["repo"]
        self.me.setText(info["me"])
        self.branch.setText(repo.head)
        self.hints.bind(self.branch, repo.head, "The branch your edits go on")
        self.where.setText(Path(repo.remote).name if repo.remote else "not shared yet")
        if repo.remote:
            self.hints.bind(self.where, Path(repo.remote).name, str(repo.remote))
        self._clear(self.avatar_host)
        self.avatar_host.addWidget(_avatar(info["me"], self, 28))
        n = state["conflicts"]
        self.conflict_box.setVisible(bool(n))
        self.buttons["sync"].setVisible(not n)
        if n:
            self.conflict_text.setText(
                f"<b>{n} gene{'' if n == 1 else 's'}</b> changed both by you and by "
                f"{_who(info['merging'].removeprefix(SHARED)) or 'a teammate'}. Pick which version to keep, "
                "then Sync shares the result.")
            self.buttons["resolve"].setText(f"Resolve {n} conflict{'' if n == 1 else 's'}…")
        self._clear(self.waiting)
        if info["remote"] and not Path(info["remote"]).is_file():
            self._wait_line(rs.RED, "Shared copy not found: connect its drive, or "
                                    "⋯ > Change shared copy…")
        own = BRANCH_PREFIX + clean_name(info["me"])
        if repo.head != own:
            self._wait_line(rs.AMBER, f"On {_who(repo.head)}'s branch: Sync shares onto it. "
                                      "⋯ > Switch branch… to go back to yours")
        if info["unsaved"]:
            k = info["unsaved"]
            self._wait_line(rs.AMBER, f"{k} edit{'' if k == 1 else 's'} not in a save point")
        elif info["maybe_dirty"]:
            self._wait_line(rs.AMBER, "Saved edits not in a save point yet")
        if info["unshared"]:
            k = info["unshared"]
            self._wait_line(rs.ACCENT, f"{k} save point{'' if k == 1 else 's'} not shared")
        new = sum(m["new"] for m in info["mates"])
        if new:
            names = ", ".join(m["name"] for m in info["mates"] if m["new"])
            self._wait_line(rs.VIOLET, f"New work from {names}")
        if not self.waiting.count():
            self._wait_line(rs.GREEN, "Up to date with the shared copy"
                            if info["remote"] else "Not shared yet: Sync picks a folder")
        self._clear(self.mates)
        for m in info["mates"]:
            detail = (f"{m['new']} new save point{'' if m['new'] == 1 else 's'}"
                      if m["new"] else "nothing new for you") + \
                (f" · {m['when']}" if m["when"] else "")
            r = _MateRow(m["name"], detail, m["new"], self)
            r.on_click = lambda pos, b=m["branch"]: self.team.mate_menu(b, pos, self)
            self.mates.addWidget(r)
        self.mates_empty.setVisible(not info["mates"])
        self.fetched.setText(f"checked {info['fetched']}" if info["fetched"] else "")
        gene = info["gene"]
        self.gene_head.setVisible(gene is not None)
        self.gene_line.setVisible(gene is not None)
        self.buttons["gene"].setVisible(gene is not None)
        if gene is not None:
            self.gene_line.setText(gene)
        self.result.setText(self.team.last_result)
        self.result.setVisible(bool(self.team.last_result))


class TeamMenu:
    """The Team commands, for the editing track of a ``GeneEditor``."""

    COMMANDS = (("setup", "Start a team project…", "setup"),
                ("join", "Join a team…", "join"),
                ("sync", "Sync with team", "sync"),
                ("commit", "Make a save point…", "commit"),
                ("push", "Share my work only", "push"),
                ("get", "Get one teammate's work…", "get_work"),
                ("resolve", "Resolve conflicts…", "resolve"),
                ("changes", "What did I change?", "changes"),
                ("history", "History…", "history"),
                ("gene", "History of this gene…", "gene_history"),
                ("branch", "Switch branch…", "switch_branch"),
                ("export", "Export a version as GFF3…", "export_pick"),
                ("relink", "Change shared copy…", "relink"))

    def __init__(self, editor) -> None:
        self.editor = editor
        self.last_result = ""          # one line under Sync: what the last step did
        self._overview_key = None
        self._overview = None

    @property
    def owner(self):
        return self.editor.owner

    # helpers ------------------------------------------------------------------

    def _say(self, text: str, warn: bool = False) -> None:
        (QMessageBox.warning if warn else QMessageBox.information)(self.owner, "Team", text)

    def _track(self):
        t = self.editor.track()
        if t is None:
            self._say("Open an annotation for editing first (right-click a GFF3 track: "
                      "Edit gene models).")
        return t

    def repo(self, t=None) -> Repository | None:
        t = t or self.editor.track()
        if t is None:
            return None
        got = t.__dict__.get("_vcs", ...)
        if got is ... or (got is not None and not got.path.is_file()):
            try:
                got = Repository.find(t.path)
            except VCSError:
                got = None
            t._vcs = got
            if got is not None and got.user:
                t.doc.curator = got.user
        return got

    def _busy(self, work):
        """Run a step with a busy cursor; a refusal is shown, not raised."""
        QGuiApplication.setOverrideCursor(Qt.CursorShape.BusyCursor)
        try:
            return work(), None
        except (VCSError, OSError) as exc:
            return None, str(exc)
        finally:
            QGuiApplication.restoreOverrideCursor()

    def _ready(self):
        """The track and its repository, with the edits on disk; (None, None) if not."""
        t = self._track()
        if t is None:
            return None, None
        repo = self.repo(t)
        if repo is None:
            self._say("This annotation is not in a team project yet: Team > Start a team "
                      "project (or Join a team).")
            return None, None
        self.editor.save_track(t)
        return t, repo

    def _commit_pending(self, t, repo) -> None:
        """Edits not committed yet become a commit before a step that needs it."""
        if not repo.merging():
            repo.commit(f"Curation by {repo.user}")
            self._mark_clean(t)

    def _reload(self, t) -> None:
        """The file changed under the track (another branch, a merge): read it again."""
        t.reload()
        self._mark_clean(t)
        self._overview_key = None
        self.editor.canvas.gene_track_changed(t)
        self.editor.refresh()

    def _ask_name(self, taken: set[str] | None = None) -> str:
        """Your name for the history and your branch. ``taken``: names (as branch
        names, lower case) already used in the team; one of those is refused, since
        two curators on one branch would overwrite each other's work."""
        taken = taken or set()
        last = str(QSettings().value(_NAME_KEY, "") or "")
        if clean_name(last).lower() in taken:
            last = ""
        label = "Your name (for the history):"
        while True:
            name, ok = QInputDialog.getText(self.owner, "Team", label, text=last)
            name = name.strip() if ok else ""
            if not name:
                return ""
            if clean_name(name).lower() not in taken:
                QSettings().setValue(_NAME_KEY, name)
                return name
            self._say(f"Someone in this team already uses the name \"{name}\". Each "
                      "curator needs a name of their own (it names their branch).", True)
            label, last = "Your name (one no one in the team uses yet):", ""

    @staticmethod
    def _team_names(shared: Path) -> set[str]:
        """The curator names already in a shared copy, lower case."""
        try:
            other = Repository.open(shared)
        except VCSError:
            return set()
        try:
            return {n[len(BRANCH_PREFIX):].lower() for n in other.branches()
                    if n.startswith(BRANCH_PREFIX)}
        finally:
            other.close()

    def _my_branch(self, repo: Repository) -> str:
        """Work on the curator's own branch, made from here when new."""
        branch = BRANCH_PREFIX + clean_name(repo.user)
        if repo.head != branch:
            if not repo.ref(branch):
                if repo.ref(SHARED + branch):
                    pass                                   # theirs-before: switch takes it
                else:
                    repo.create_branch(branch)
            repo.switch(branch)
        return branch

    def state(self) -> dict:
        t = self.editor.track()
        repo = self.repo(t) if t is not None else None
        on = repo is not None
        n = len(repo.conflicts()) if on else 0
        if t is None:
            label = "Join a team, or open an annotation for editing to start one."
        elif not on:
            label = f"{t.path.name} is not in a team project yet."
        else:
            label = f"{repo.user or '?'} · branch {repo.head}" + (
                f" · shared copy: {Path(repo.remote).name}" if repo.remote
                else " · not shared yet")
        enabled = {k: on for k, _t, _s in self.COMMANDS}
        enabled["setup"] = t is not None and not on
        enabled["join"] = True
        enabled["resolve"] = bool(n)
        enabled["gene"] = on and bool(t.genes_sel or t.selected)
        return {"label": label, "enabled": enabled, "conflicts": n,
                "repo": repo if on else None}

    # what the panel shows ---------------------------------------------------------

    def teammates(self, repo: Repository) -> list[str]:
        """Branches of other curators (and main), as last seen in the shared copy or
        here: everything one could merge."""
        names = {n[len(SHARED):] for n in repo.branches(shared=True)} | set(repo.branches())
        names.discard(repo.head)
        names.discard(BRANCH_PREFIX + clean_name(repo.user or ""))   # never yourself
        return sorted(names, key=lambda n: (n == "main", n.lower()))

    def _tip(self, repo: Repository, name: str) -> tuple[str | None, str]:
        """The newest known commit of a teammate's branch, and the name to merge it by
        (the shared copy's version when there is one)."""
        shared = repo.ref(SHARED + name)
        if shared:
            return shared, SHARED + name
        return repo.ref(name), name

    @staticmethod
    def _mark_clean(t) -> None:
        """The working file now matches a save point (or a merge in progress)."""
        try:
            t._team_clean = t.path.stat().st_mtime_ns
        except OSError:
            pass

    @staticmethod
    def _maybe_dirty(t, repo: Repository) -> bool:
        """Saved edits since the last save point? Known when this window made that save
        point; else a guess from the file's time (the real answer reads the whole
        annotation, too slow to ask on every click)."""
        import datetime as _dt

        try:
            mtime = t.path.stat().st_mtime_ns
        except OSError:
            return False
        clean = t.__dict__.get("_team_clean")
        if clean is not None:
            return mtime != clean
        cid = repo.head_commit()
        if cid is None:
            return True
        try:
            when = _dt.datetime.fromisoformat(repo.get_commit(cid).time).timestamp()
        except (ValueError, VCSError):
            return False
        return mtime / 1e9 > when + 2

    def overview(self) -> dict:
        t = self.editor.track()
        repo = self.repo(t)
        try:
            key = (str(repo.path), repo.path.stat().st_mtime_ns, repo.head,
                   t.path.stat().st_mtime_ns)
        except OSError:
            key = None
        if key is None or key != self._overview_key:
            graph = repo._graph()
            mine = repo.head_commit()
            have = repo.ancestors(mine, graph) if mine else set()
            mates = []
            for name in self.teammates(repo):
                tip, _ref = self._tip(repo, name)
                if not tip:
                    continue
                new = len(repo.ancestors(tip, graph) - have)
                try:
                    c = repo.get_commit(tip)
                    when, author = _ago(c.time), c.author
                except VCSError:
                    when, author = "", ""
                if name == "main" and not new:
                    continue             # the starting point: only when it moved on
                mates.append({"branch": name, "name": _who(name), "new": new,
                              "when": when, "author": author})
            shared = repo.ref(SHARED + repo.head)
            unshared = (len(have - repo.ancestors(shared, graph)) if shared
                        else len(have)) if repo.remote else 0
            fetched = str(QSettings().value(f"team/fetched/{repo.path}", "") or "")
            self._overview = {"me": repo.user or "?", "remote": repo.remote,
                              "mates": mates, "unshared": unshared,
                              "fetched": _ago(fetched) if fetched else "",
                              "maybe_dirty": self._maybe_dirty(t, repo)}
            self._overview_key = key
        out = dict(self._overview)
        out["unsaved"] = t.doc.unsaved
        out["merging"] = repo._get("merge_state", "branch") if repo.merging() else ""
        gid = t.genes_sel[0] if t.genes_sel else (t.primary()[0].id if t.primary() else None)
        out["gene"] = None
        if gid:
            g = t.doc.genes.get(gid)
            hist = repo.history(gid)
            name = g.name if g is not None else gid
            if hist:
                c = hist[0][0]
                out["gene"] = (f"{name}: {len(hist)} save point{'' if len(hist) == 1 else 's'}"
                               f", last by {c.author} {_ago(c.time)}")
            else:
                out["gene"] = f"{name}: as it was when the team started"
        return out

    def export_version(self, what: str, label: str = "") -> bool:
        """Write the annotation as it is at a save point or on a branch (a teammate's,
        or the shared copy's) to a GFF3 file of its own; nothing else changes."""
        t = self.editor.track()
        repo = self.repo(t)
        if repo is None:
            return False
        from genome_vcs import serialization as ser

        if what != repo.head and repo.remote and Path(repo.remote).is_file() and (repo.ref(SHARED + what) or repo.ref(what)):
            self._busy(repo.fetch)              # a teammate's newest, not the last seen
        try:
            cid = repo.ref(what) if what == repo.head else (
                repo.ref(SHARED + what) or repo.resolve_ref(what))
        except VCSError as exc:
            self._say(str(exc), True)
            return False
        stem = t.path.name.removesuffix(".gff3")
        tag = clean_name(label or what[:8])
        path, _f = QFileDialog.getSaveFileName(
            self.owner, "Export as GFF3", str(t.path.with_name(f"{stem}.{tag}.gff3")),
            "GFF3 (*.gff3 *.gff)")
        if not path:
            return False

        def work():
            state = repo.state(cid)
            Path(path).write_text(ser.join_units({k: repo.blob(h) for k, h in state.items()}),
                                  encoding="utf-8")
            return len(state)

        n, err = self._busy(work)
        if err:
            self._say(err, True)
            return False
        self._say(f"Exported {n:,} genes to {path}.")
        return True

    def mate_menu(self, branch: str, pos, parent) -> None:
        """Click on a teammate: get their work, or read their history."""
        menu = QMenu(parent)
        who = _who(branch)
        menu.addAction(f"Get {who}'s work", lambda: (self.merge_one(branch),
                                                    self.editor.refresh()))
        menu.addAction(f"{who}'s save points…", lambda: self.history(branch))
        menu.addAction(f"Export {who}'s version as GFF3…",
                       lambda: self.export_version(branch, who))
        menu.exec(pos)

    # commands -----------------------------------------------------------------

    def setup(self) -> None:
        t = self._track()
        if t is None:
            return
        if self.repo(t) is not None:
            return self._say("This annotation is in a team project already.")
        name = self._ask_name()
        if not name:
            return
        self.editor.save_track(t)

        def work():
            repo = Repository.init(t.path, name)
            self._my_branch(repo)
            return repo

        repo, err = self._busy(work)
        if err:
            return self._say(err, True)
        t._vcs = repo
        t.doc.curator = name
        self._mark_clean(t)
        shared = self._choose_shared(repo)
        self._say(f"The team project is set up ({repo.path.name}, next to the annotation). "
                  f"You work on the branch {repo.head}.\n\n"
                  + (f"Colleagues join with Team > Join a team and the shared copy:\n{shared}"
                     if shared else "Share it later with Team > Share my work."))

    def _remote_ok(self, repo: Repository) -> bool:
        """The shared copy is where it was; else say what to do (False)."""
        if not repo.remote or Path(repo.remote).is_file():
            return True
        self._say(f"The team's shared copy is missing:\n{repo.remote}\n\nIf its drive or "
                  "Dropbox folder is just not connected, connect it and try again. If the "
                  "file is gone: Team ⋯ > Change shared copy… makes a new one from your "
                  "copy (with everyone's work you have synced), or points to one a "
                  "teammate made. Nothing in your own copy is lost.", True)
        return False

    def relink(self) -> None:
        """Change shared copy: a new one made from this copy (when the old one is lost
        or moves), or another existing one (a teammate made the new one)."""
        t, repo = self._ready()
        if repo is None:
            return
        box = QMessageBox(self.owner)
        box.setWindowTitle("Change shared copy")
        box.setText("Where should Sync exchange work from now on?")
        box.setInformativeText(f"Now: {repo.remote or 'no shared copy yet'}")
        make = box.addButton("Make a new shared copy…", QMessageBox.ButtonRole.AcceptRole)
        use = box.addButton("Use an existing one…", QMessageBox.ButtonRole.ActionRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.exec()
        if box.clickedButton() is make:
            got = self._choose_shared(repo)
            if got:
                self._overview_key = None
                self._say(f"New shared copy: {got}\n\nIt holds your work and every "
                          "teammate's work as you last synced it. Tell your teammates to "
                          "point to it: Team ⋯ > Change shared copy… > Use an existing one.")
        elif box.clickedButton() is use:
            path, _f = QFileDialog.getOpenFileName(
                self.owner, "The team's shared copy", "", "Team projects (*.team.gvcs *.gvcs)")
            if not path:
                return
            old = repo.remote

            def work():
                repo.remote = str(Path(path).resolve())
                return repo.fetch()

            _n, err = self._busy(work)
            if err:
                repo.remote = old
                return self._say(err, True)
            self._fetched(repo)
            self._say(f"Sync now uses {path}.")

    def _choose_shared(self, repo: Repository) -> str:
        """Make the shared copy in a folder everyone reaches; '' when not now."""
        folder = QFileDialog.getExistingDirectory(
            self.owner, "Folder for the team's shared copy (a network drive, Dropbox…; "
            "cancel: not now)")
        if not folder:
            return ""
        target = Path(folder) / (Path(repo._get("meta", "file_name")).stem + ".team.gvcs")
        got, err = self._busy(lambda: repo.make_shared(target))
        if err:
            self._say(err, True)
            return ""
        return str(got)

    def join(self) -> None:
        """Join a team: copy the shared copy here and open its annotation for editing
        (the genome stays the one open in this window)."""
        shared, _f = QFileDialog.getOpenFileName(
            self.owner, "The team's shared copy", "", "Team projects (*.gvcs)")
        if not shared:
            return
        folder = QFileDialog.getExistingDirectory(
            self.owner, "Where to keep your own copy (a folder on this computer, "
            "not the shared folder)")
        if not folder:
            return
        if Path(folder).resolve() == Path(shared).resolve().parent:
            return self._say("Keep your own copy outside the shared folder: the shared "
                             "folder should only hold the team's .team.gvcs file. Your "
                             "annotation, its .gvcs history and the edit journal are yours "
                             "alone; Sync is what moves work through the shared file.",
                             True)
        name = self._ask_name(self._team_names(Path(shared)))
        if not name:
            return

        def work():
            repo = Repository.clone(Path(shared), Path(folder), name)
            self._my_branch(repo)
            return repo

        repo, err = self._busy(work)
        if err:
            return self._say(err, True)
        path = repo.working
        repo.close()
        self.owner._load_tracks([path], [{"editable": True}])
        self._say(f"You joined the team: your copy is {path}, open for editing, on the "
                  f"branch {BRANCH_PREFIX + clean_name(name)}.\n\nEdit genes, then press Sync "
                  "with team to share yours and get everyone else's.")

    def commit(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        if repo.merging():
            return self.resolve()
        msg, ok = QInputDialog.getText(self.owner, "Make a save point",
                                       "What did you change? (a short note)")
        if not ok:
            return
        done, err = self._busy(lambda: repo.commit(msg.strip() or f"Curation by {repo.user}"))
        if err:
            return self._say(err, True)
        self._overview_key = None
        self._mark_clean(t)
        self._say("Save point made." if done else "Nothing new since the last save point.")

    def push(self) -> None:
        t, repo = self._ready()
        if repo is None or not self._remote_ok(repo):
            return
        if repo.merging():
            return self._say("Settle the conflicts first (Resolve conflicts).", True)
        if not repo.remote and not self._choose_shared(repo):
            return
        branch, err = self._busy(lambda: (self._commit_pending(t, repo), repo.push())[1])
        if err:
            return self._say(err, True)
        self._overview_key = None
        self._say(f"Shared: your branch {branch} is in the shared copy.")

    def get_work(self) -> None:
        t, repo = self._ready()
        if repo is None or not self._remote_ok(repo):
            return
        if repo.merging():
            return self.resolve()
        names, err = self._busy(lambda: repo.fetch() if repo.remote else [])
        if err:
            return self._say(err, True)
        self._fetched(repo)
        others = [n for n in names if n != repo.head] + \
                 [n for n in repo.branches() if n != repo.head and n not in names]
        if not others:
            return self._say("There is no one else's work to get yet.")
        branch, ok = QInputDialog.getItem(self.owner, "Get others' work",
                                          "Merge this branch into yours:", others, 0, False)
        if not ok:
            return
        self.merge_one(branch, fetch=False)

    def _fetched(self, repo: Repository) -> None:
        from genome_vcs.repository import _now

        QSettings().setValue(f"team/fetched/{repo.path}", _now())
        self._overview_key = None

    def merge_one(self, branch: str, fetch: bool = True):
        """Bring one teammate's work into yours; conflicts open Resolve."""
        t, repo = self._ready()
        if repo is None:
            return None
        if repo.merging():
            return self.resolve()
        if fetch and repo.remote and Path(repo.remote).is_file():
            _n, err = self._busy(repo.fetch)
            if err:
                return self._say(err, True)
            self._fetched(repo)
        got, err = self._busy(lambda: (self._commit_pending(t, repo),
                                       repo.merge(branch))[1])
        if err:
            return self._say(err, True)
        self._reload(t)
        who = _who(branch.removeprefix(SHARED))
        warn = ("\n\nPlease check:\n" + "\n".join(got.warnings[:10])) if got.warnings else ""
        if got.kind == "conflicts":
            self._say(f"Merged {got.merged} gene(s) from {who}; {len(got.conflicts)} "
                      f"were changed differently on both sides." + warn)
            self.resolve()
        elif got.kind == "up to date":
            self._say(f"You have everything from {who} already.")
        else:
            self._say(f"Merged {who}: {got.merged} gene(s) came in, no conflicts." + warn)
        return got

    def sync(self) -> None:
        """Sync with team: a save point of your edits, every teammate's new work merged
        in (gene by gene; conflicts stop here for you to settle), then yours shared."""
        t, repo = self._ready()
        if repo is None or not self._remote_ok(repo):
            return
        if repo.merging():
            self.resolve()
            if repo.merging():
                return
        if not repo.remote and not self._choose_shared(repo):
            return
        note = ""
        if self._maybe_dirty(t, repo):
            note, ok = QInputDialog.getText(
                self.owner, "Sync with team",
                "What did you change? (a short note for the history; may be empty)")
            if not ok:
                return
        made, err = self._busy(lambda: repo.commit(note.strip() or f"Curation by {repo.user}")
                               if not repo.merging() else None)
        if err:
            return self._say(err, True)
        _n, err = self._busy(repo.fetch)
        if err:
            return self._say(err, True)
        self._mark_clean(t)
        self._fetched(repo)
        graph = repo._graph()
        got_from = []
        # first the shared copy's version of the branch you are on: someone else (or
        # you on another computer) may have shared onto it; then every teammate
        sources = [(repo.head, repo.ref(SHARED + repo.head), SHARED + repo.head)]
        sources += [(n, *self._tip(repo, n)) for n in self.teammates(repo)]
        for name, tip, ref in sources:
            mine = repo.head_commit()
            if not tip or (mine and tip in repo.ancestors(mine, graph)):
                continue
            res, err = self._busy(lambda r=ref: repo.merge(r))
            if err:
                self._reload(t)
                return self._say(err, True)
            graph = repo._graph()
            if res.kind == "conflicts":
                self._reload(t)
                self.last_result = (f"Stopped at {_who(name)}'s work: settle the conflicts, "
                                    "then Sync again.")
                self.resolve()
                if repo.merging():
                    return
                continue
            k = res.merged
            got_from.append(f"{k} gene{'' if k == 1 else 's'} from {_who(name)}" if k
                            else f"{_who(name)}'s save points")
        if got_from:
            self._reload(t)
        _b, err = self._busy(repo.push)
        if err:
            return self._say(err, True)
        self._overview_key = None
        import time as _time

        parts = []
        if made:
            parts.append("saved your edits")
        if got_from:
            parts.append("got " + ", ".join(got_from))
        parts.append("shared")
        self.last_result = f"Synced {_time.strftime('%H:%M')}: " + ", ".join(parts) + "."

    def resolve(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        items = repo.conflicts()
        if not items:
            return self._say("No conflicts to settle.")
        dialog = ConflictDialog(items, self._go_to, self.owner)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return

        def work():
            left = repo.resolve(dialog.choices())
            if not left:
                repo.finish_merge()
            return left

        left, err = self._busy(work)
        self._reload(t)
        if err:
            return self._say(err, True)
        self._overview_key = None
        self._say("All conflicts settled; the merge is complete. Sync (or Share my work) "
                  "sends it to the team." if not left else f"{left} conflict(s) still to settle.")

    def changes(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        got, err = self._busy(repo.status)
        if err:
            return self._say(err, True)
        self._text("What I changed since my last commit",
                   "\n".join(str(c) for c in got) or "Nothing since the last commit.")

    def history(self, branch: str | None = None) -> None:
        t, repo = self._ready()
        if repo is not None:
            HistoryDialog(self, repo, ref=branch).exec()

    def gene_history(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        got = t.primary()
        gene = (t.genes_sel[0] if t.genes_sel else got[0].id if got else None)
        if not gene:
            return self._say("Select a gene first.")
        HistoryDialog(self, repo, gene).exec()

    def revert(self, commit: str) -> bool:
        t, repo = self._ready()
        if repo is None:
            return False
        got, err = self._busy(lambda: (self._commit_pending(t, repo), repo.revert(commit))[1])
        if err:
            self._say(err, True)
            return False
        self._reload(t)
        new, skipped = got
        self._say(("Undone with a new commit." if new else "Nothing to undo.") +
                  (f"\n\nLeft as they are (changed again since): {', '.join(skipped[:20])}"
                   if skipped else ""))
        return True

    def restore(self, commit: str, genes=None) -> bool:
        t, repo = self._ready()
        if repo is None:
            return False
        new, err = self._busy(lambda: (self._commit_pending(t, repo),
                                       repo.restore(commit, genes))[1])
        if err:
            self._say(err, True)
            return False
        self._reload(t)
        self._say("Restored, as a new commit." if new else "It is like that already.")
        return True

    def export_pick(self) -> None:
        """Team ⋯ > Export a version: yours, a teammate's, or the shared copy's."""
        t, repo = self._ready()
        if repo is None:
            return
        names = [repo.head] + self.teammates(repo)
        branch, ok = QInputDialog.getItem(self.owner, "Export a version as GFF3",
                                          "Whose latest version:", names, 0, False)
        if ok:
            self.export_version(branch, _who(branch))

    def switch_branch(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        names = [n for n in repo.branches() if n != repo.head] + \
                [n[len(SHARED):] for n in repo.branches(shared=True)
                 if n[len(SHARED):] != repo.head and not repo.ref(n[len(SHARED):])]
        if not names:
            return self._say("There is no other branch.")
        branch, ok = QInputDialog.getItem(self.owner, "Switch branch",
                                          f"You are on {repo.head}. Work on:", names, 0, False)
        if not ok:
            return
        _r, err = self._busy(lambda: (self._commit_pending(t, repo), repo.switch(branch)))
        if err:
            return self._say(err, True)
        self._reload(t)

    def _text(self, title: str, text: str) -> None:
        d = QDialog(self.owner)
        d.setWindowTitle(title)
        d.resize(620, 400)
        box = QVBoxLayout(d)
        view = QPlainTextEdit(text, d)
        view.setReadOnly(True)
        box.addWidget(view)
        d.exec()

    def _go_to(self, where: str) -> None:
        if where:
            self.owner._goto.setText(where)
            self.owner._go_to()

    # the menu -----------------------------------------------------------------

    def fill(self, menu: QMenu) -> None:
        menu.clear()
        state = self.state()
        repo = state["repo"]
        if repo is None:
            label = "Not in a team project"
        else:
            # who you are, and the branch only when it is not your own: short, so the
            # menu stays narrow (the panel shows the shared copy)
            label = repo.user or "?"
            if repo.head != BRANCH_PREFIX + clean_name(repo.user or ""):
                label += f" · on {_who(repo.head)}"
        if len(label) > 36:
            label = label[:35] + "…"
        info = menu.addAction(label)
        info.setEnabled(False)
        menu.addSeparator()
        for key, text, slot in self.COMMANDS:
            if key == "resolve" and state["conflicts"]:
                text = f"Resolve conflicts ({state['conflicts']})…"
            menu.addAction(text, getattr(self, slot)).setEnabled(state["enabled"][key])
            if key in ("join", "sync", "resolve", "gene"):
                menu.addSeparator()
