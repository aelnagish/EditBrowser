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
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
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

    def __init__(self, team_menu: "TeamMenu", repo: Repository, gene: str | None = None):
        super().__init__(team_menu.owner)
        self.team, self.repo, self.gene = team_menu, repo, gene
        self.setWindowTitle(f"History of {gene}" if gene else "History")
        self.resize(760, 440)
        box = QVBoxLayout(self)
        if gene:
            self.rows = [c for c, _t in repo.history(gene)]
        else:
            self.rows = repo.log()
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
        close = QPushButton("Close", self)
        close.clicked.connect(self.accept)
        for b in (self.revert, self.restore):
            row.addWidget(b)
        row.addStretch(1)
        row.addWidget(close)
        box.addLayout(row)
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

    def _revert(self) -> None:
        c = self.current()
        if c is not None and self.team.revert(c.id):
            self.accept()

    def _restore(self) -> None:
        c = self.current()
        if c is not None and self.team.restore(c.id, [self.gene] if self.gene else None):
            self.accept()


class TeamPanel(QWidget):
    """The Team commands as buttons, in the navigator rail."""

    def __init__(self, team_menu: "TeamMenu") -> None:
        super().__init__()
        self.team = team_menu
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(4)
        self.where = QLabel("", self)
        self.where.setWordWrap(True)
        box.addWidget(self.where)
        self.buttons: dict[str, QPushButton] = {}
        for key, text, slot in team_menu.COMMANDS:
            b = QPushButton(text, self)
            b.clicked.connect(lambda _on=False, f=getattr(team_menu, slot): (f(),
                                                                             self.refresh()))
            box.addWidget(b)
            self.buttons[key] = b
        for w in (self, self.where, *self.buttons.values()):
            w.setSizePolicy(QSizePolicy.Policy.Ignored, w.sizePolicy().verticalPolicy())
            w.setMinimumWidth(0)

    def refresh(self) -> None:
        state = self.team.state()
        self.where.setText(state["label"])
        for key, b in self.buttons.items():
            b.setEnabled(state["enabled"][key])
        n = state["conflicts"]
        self.buttons["resolve"].setText(f"Resolve conflicts ({n})…" if n
                                        else "Resolve conflicts…")


class TeamMenu:
    """The Team commands, for the editing track of a ``GeneEditor``."""

    COMMANDS = (("setup", "Start a team project…", "setup"),
                ("join", "Join a team…", "join"),
                ("commit", "Save as commit…", "commit"),
                ("push", "Share my work", "push"),
                ("get", "Get others' work…", "get_work"),
                ("resolve", "Resolve conflicts…", "resolve"),
                ("changes", "What did I change?", "changes"),
                ("history", "History…", "history"),
                ("gene", "History of this gene…", "gene_history"),
                ("branch", "Switch branch…", "switch_branch"))

    def __init__(self, editor) -> None:
        self.editor = editor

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

    def _reload(self, t) -> None:
        """The file changed under the track (another branch, a merge): read it again."""
        t.reload()
        self.editor.canvas.gene_track_changed(t)
        self.editor.refresh()

    def _ask_name(self) -> str:
        name, ok = QInputDialog.getText(self.owner, "Team", "Your name (for the history):",
                                        text=str(QSettings().value(_NAME_KEY, "") or ""))
        name = name.strip() if ok else ""
        if name:
            QSettings().setValue(_NAME_KEY, name)
        return name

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
        return {"label": label, "enabled": enabled, "conflicts": n}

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
        shared = self._choose_shared(repo)
        self._say(f"The team project is set up ({repo.path.name}, next to the annotation). "
                  f"You work on the branch {repo.head}.\n\n"
                  + (f"Colleagues join with Team > Join a team and the shared copy:\n{shared}"
                     if shared else "Share it later with Team > Share my work."))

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
        folder = QFileDialog.getExistingDirectory(self.owner, "Where to keep your copy")
        if not folder:
            return
        name = self._ask_name()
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
                  f"branch {BRANCH_PREFIX + clean_name(name)}.\n\nEdit genes, then Save "
                  "as commit and Share my work; Get others' work brings theirs.")

    def commit(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        if repo.merging():
            return self.resolve()
        msg, ok = QInputDialog.getText(self.owner, "Save as commit",
                                       "What did you change? (a short note)")
        if not ok:
            return
        done, err = self._busy(lambda: repo.commit(msg.strip() or f"Curation by {repo.user}"))
        if err:
            return self._say(err, True)
        self._say("Committed." if done else "Nothing new to commit.")

    def push(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        if repo.merging():
            return self._say("Settle the conflicts first (Resolve conflicts).", True)
        if not repo.remote and not self._choose_shared(repo):
            return
        branch, err = self._busy(lambda: (self._commit_pending(t, repo), repo.push())[1])
        if err:
            return self._say(err, True)
        self._say(f"Shared: your branch {branch} is in the shared copy.")

    def get_work(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        if repo.merging():
            return self.resolve()
        names, err = self._busy(lambda: repo.fetch() if repo.remote else [])
        if err:
            return self._say(err, True)
        others = [n for n in names if n != repo.head] + \
                 [n for n in repo.branches() if n != repo.head and n not in names]
        if not others:
            return self._say("There is no one else's work to get yet.")
        branch, ok = QInputDialog.getItem(self.owner, "Get others' work",
                                          "Merge this branch into yours:", others, 0, False)
        if not ok:
            return
        got, err = self._busy(lambda: (self._commit_pending(t, repo),
                                       repo.merge(branch))[1])
        if err:
            return self._say(err, True)
        self._reload(t)
        warn = ("\n\nPlease check:\n" + "\n".join(got.warnings[:10])) if got.warnings else ""
        if got.kind == "conflicts":
            self._say(f"Merged {got.merged} gene(s) from {branch}; {len(got.conflicts)} "
                      f"were changed differently on both sides." + warn)
            self.resolve()
        elif got.kind == "up to date":
            self._say(f"You have everything from {branch} already.")
        else:
            self._say(f"Merged {branch}: {got.merged} gene(s) came in, no conflicts." + warn)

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
        self._say("All conflicts settled; the merge is complete. Share my work sends it "
                  "to the team." if not left else f"{left} conflict(s) still to settle.")

    def changes(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        got, err = self._busy(repo.status)
        if err:
            return self._say(err, True)
        self._text("What I changed since my last commit",
                   "\n".join(str(c) for c in got) or "Nothing since the last commit.")

    def history(self) -> None:
        t, repo = self._ready()
        if repo is not None:
            HistoryDialog(self, repo).exec()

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
        info = menu.addAction(state["label"])
        info.setEnabled(False)
        menu.addSeparator()
        for key, text, slot in self.COMMANDS:
            if key == "resolve" and state["conflicts"]:
                text = f"Resolve conflicts ({state['conflicts']})…"
            menu.addAction(text, getattr(self, slot)).setEnabled(state["enabled"][key])
            if key in ("join", "get", "changes"):
                menu.addSeparator()
