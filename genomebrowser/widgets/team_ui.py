"""The Team menu: curating gene models as a team with genome_vcs.

genome_vcs (a package of its own, beside genomebrowser) keeps every version of the curated
annotation in ``<file>.gvcs`` next to it: commits, one branch per curator, and a merge
that works gene by gene, then transcript by transcript. A *shared copy* is one more
``.gvcs`` file in a folder everyone reaches (a network drive, Dropbox, a USB stick):
Share sends your branch there, Get others' work brings theirs back and merges it. No git,
no server, no account."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QSettings, Qt, QTimer
from PySide6.QtGui import (QColor, QFont, QGuiApplication, QImage, QPainter, QPainterPath,
                           QPixmap)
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
from genome_vcs import serialization as vser
from genome_vcs import team_files as tf
from genome_vcs.repository import change_kind
from genome_vcs.merge import default_prefer
from genome_vcs.repository import SHARED, clean_name
from genomebrowser.widgets import rail_style as rs
from genomebrowser.widgets import team_live as tl
from genomebrowser.widgets.team_more import TeamMore

BRANCH_PREFIX = "curator/"
_NAME_KEY = "team/name"
_COMPUTER_KEY = "team/computer_id"
DONE_TAGS = ("Approved", "Finished", "Confirmed")


def this_computer() -> tuple[str, str]:
    """(a lasting id of this computer, its name as people know it)."""
    import socket
    import uuid

    cid = str(QSettings().value(_COMPUTER_KEY, "") or "")
    if not cid:
        cid = uuid.uuid4().hex[:12]
        QSettings().setValue(_COMPUTER_KEY, cid)
    host = socket.gethostname().split(".")[0] or "this computer"
    return cid, host


def _day(stamp: str) -> str:
    """"2026-11-13T08:10:00Z" -> "13 Nov"."""
    months = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct",
              "Nov", "Dec")
    try:
        return f"{int(stamp[8:10])} {months[int(stamp[5:7]) - 1]}"
    except (ValueError, IndexError):
        return stamp


CONFIRMED_VERSION = "Confirmed version (approved by a manager)"
NOTE_KEY = "curation_note"      # on a gene: why it was changed in someone else's block
BLOCK_FREE = "Not assigned"
_BLOCK_COLORS = ("#3d7be0", "#1e9e5a", "#c77700", "#7a5bd3", "#d6452f", "#0e9aa7",
                 "#b0497a", "#6b8e23", "#8a6d3b", "#4b5fc0")


def block_spans(blocks: tf.Blocks, lengths: dict[str, int] | None = None) -> dict:
    """``{block: [(seqid, start, end)]}`` covering whole sequences: the space between
    two blocks is split in the middle, the first block of a sequence starts at 1 and
    the last one runs to its end (when the length is known)."""
    lengths = lengths or {}
    per: dict[str, list] = {}
    for b in blocks.blocks:
        for seqid, start, end in b.spans:
            per.setdefault(seqid, []).append([start, end, b.number])
    out: dict[int, list] = {}
    for seqid, spans in per.items():
        spans.sort()
        bounds = [1]
        for (s0, e0, _k0), (s1, e1, _k1) in zip(spans, spans[1:]):
            cut = (e0 + s1) // 2
            bounds.append(min(max(cut, s0 + 1), e1))      # never past either block
        for i, (s, e, k) in enumerate(spans):
            a = bounds[i] if i == 0 else bounds[i] + 1
            z = bounds[i + 1] if i + 1 < len(spans) else max(e, lengths.get(seqid, e))
            out.setdefault(k, []).append((seqid, a, max(a, z)))
    return out


def _block_label(k: int, held: dict | None) -> str:
    return f"Block {k} · " + (held["name"] if held else BLOCK_FREE) + \
        (" (finished)" if held and held["done"] else "")


def blocks_gff(blocks: tf.Blocks, claims: dict[int, dict],
               lengths: dict[str, int] | None = None) -> str:
    """The Blocks track as GFF3: one feature per block and sequence, typed by who
    holds it, so it also opens as a plain annotation track."""
    out = ["##gff-version 3"]
    spans = block_spans(blocks, lengths)
    for b in blocks.blocks:
        held = claims.get(b.number)
        who = held["name"] if held else ""
        label = _block_label(b.number, held)
        for i, (seqid, start, end) in enumerate(spans.get(b.number, [])):
            attrs = [f"ID=block{b.number}.{i + 1}", f"Name={label}",
                     f"genes={len(b.genes)}", f"curator={who or 'no one yet'}"]
            if held:
                attrs.append(f"taken={_day(held['taken'])}")
                if held["done"]:
                    attrs.append(f"finished={_day(held['done'])}")
            kind = (who or BLOCK_FREE).replace("\t", " ")
            out.append("\t".join((seqid, "team", kind, str(start), str(end), ".", ".", ".",
                                  ";".join(a.replace(";", ",") for a in attrs))))
    return "\n".join(out) + "\n"


def make_block_track(path: Path, blocks: tf.Blocks, claims: dict[int, dict],
                     lengths: dict[str, int] | None = None):
    """The Blocks track: who holds which part of the genome, by name and colour."""
    from genomebrowser.backends import genome_tracks as gt

    class BlockTrack(gt.Track):
        kind = gt.KIND_ANNOTATION
        format = "annotation"
        team_blocks = True

        def fill(self, blocks: tf.Blocks, claims: dict[int, dict],
                 lengths: dict[str, int] | None = None) -> None:
            per: dict[str, list] = {}
            spans = block_spans(blocks, lengths)
            for b in blocks.blocks:
                held = claims.get(b.number)
                who = held["name"] if held else ""
                label = _block_label(b.number, held)
                info = {"Block": str(b.number), "Genes": f"{len(b.genes):,}",
                        "Curator": who or "Not assigned (right-click: Take this block)"}
                if held:
                    if held.get("by"):
                        info["Given by"] = held["by"]
                    info["Taken"] = _day(held["taken"])
                    if held["done"]:
                        info["Finished"] = _day(held["done"])
                for seqid, start, end in spans.get(b.number, []):
                    per.setdefault(seqid, []).append(gt.TrackItem(
                        start - 1, end, ".", label, who or BLOCK_FREE, info=dict(info)))
            self._chroms = {k: gt.ChromIndex(v) for k, v in per.items()}
            self._alias = {}
            self._filtered = {}

        def feature_types(self) -> list[str]:
            return sorted({it.kind for ix in self._chroms.values() for it in ix.items})

        def _rows_of(self, ix, ref_id: str):
            # blocks never overlap: one row, end to end along the sequence
            return [0] * len(ix.items), (1 if ix.items else 0)

    track = BlockTrack(path, "Blocks (who works where)")
    track.fill(blocks, claims, lengths)
    return track


class MembersDialog(QDialog):
    """Curator names: who is in the team, who is a manager, and from which computers
    each name works. Managers add names and name other managers."""

    def __init__(self, team_menu: "TeamMenu", folder: tf.TeamFolder, me: str):
        super().__init__(team_menu.owner)
        self.team, self.folder, self.me = team_menu, folder, me
        self.setWindowTitle("Curator names")
        self.resize(560, 380)
        box = QVBoxLayout(self)
        self.note = QLabel("", self)
        self.note.setWordWrap(True)
        box.addWidget(self.note)
        self.table = QTableWidget(0, 3, self)
        self.table.setHorizontalHeaderLabels(["Name", "Role", "Works from"])
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        self.table.itemSelectionChanged.connect(self._update)
        box.addWidget(self.table, 1)
        row = QHBoxLayout()
        self.add = QPushButton("Add a name…", self)
        self.add.clicked.connect(self._add)
        self.role = QPushButton("Make manager", self)
        self.role.clicked.connect(self._role)
        self.remove = QPushButton("Remove", self)
        self.remove.clicked.connect(self._remove)
        self.become = QPushButton("Become manager", self)
        self.become.clicked.connect(self._become)
        close = QPushButton("Close", self)
        close.clicked.connect(self.accept)
        for b in (self.add, self.role, self.remove, self.become):
            row.addWidget(b)
        row.addStretch(1)
        row.addWidget(close)
        box.addLayout(row)
        self.fill()

    def names(self) -> list[str]:
        return [self.table.item(r, 0).text() for r in range(self.table.rowCount())]

    def current(self) -> str:
        r = self.table.currentRow()
        return self.table.item(r, 0).text() if r >= 0 else ""

    def fill(self) -> None:
        members = self.folder.members()
        people = self.folder.everyone()
        keep = self.current()
        names = sorted(members, key=lambda n: (members[n].get("role") != tf.MANAGER,
                                               n.lower()))
        self.table.setRowCount(len(names))
        for r, name in enumerate(names):
            comps = people.get(name, {}).get("computers", {})
            where = ", ".join(f"{c.get('host', '?')} ({_day(c.get('last', ''))})"
                              for c in comps.values()) or "has not joined yet"
            role = "Manager" if members[name].get("role") == tf.MANAGER else "Curator"
            for col, text in enumerate((name, role, where)):
                self.table.setItem(r, col, QTableWidgetItem(text))
            if name == keep:
                self.table.selectRow(r)
        self._update()

    def _update(self) -> None:
        boss = self.folder.is_manager(self.me) and self.folder.role(self.me) == tf.MANAGER
        orphan = not self.folder.managers()
        who = self.current()
        self.note.setText(
            "You are a manager: add the names of your curators here. Each one then "
            "picks their own name with Join a team." if boss else
            "This team has no manager. Become manager to add names and do the final "
            "approval." if orphan else
            "Managers (" + ", ".join(self.folder.managers()) + ") add names and do the "
            "final approval.")
        self.add.setVisible(boss)
        self.role.setVisible(boss)
        self.remove.setVisible(boss)
        self.become.setVisible(orphan)
        is_boss = self.folder.role(who) == tf.MANAGER
        self.role.setEnabled(bool(who) and who != self.me)
        self.role.setText("Make curator" if is_boss else "Make manager")
        self.remove.setEnabled(bool(who) and who != self.me)

    def _add(self) -> None:
        name, ok = QInputDialog.getText(self, "Add a name", "The curator's name:")
        name = name.strip() if ok else ""
        if not name:
            return
        taken = {clean_name(n).lower() for n in self.folder.members()}
        if clean_name(name).lower() in taken:
            QMessageBox.warning(self, "Curator names",
                                f"The name \"{name}\" is in the team already.")
            return
        self.folder.add_member(name, tf.CURATOR, by=self.me)
        self.fill()

    def _role(self) -> None:
        who = self.current()
        if who:
            now = self.folder.role(who)
            try:
                self.folder.set_role(who, tf.CURATOR if now == tf.MANAGER else tf.MANAGER,
                                     by=self.me)
            except ValueError as exc:
                QMessageBox.warning(self, "Curator names", str(exc))
            self.fill()

    def _remove(self) -> None:
        who = self.current()
        if who:
            try:
                self.folder.remove_member(who, by=self.me)
            except ValueError as exc:
                QMessageBox.warning(self, "Curator names", str(exc))
            self.fill()

    def _become(self) -> None:
        self.folder.add_member(self.me, tf.MANAGER, by=self.me)
        self.fill()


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


class TwoVersionsDialog(QDialog):
    """Genes two curators changed differently. Sync kept both: one is shown on the
    track, the other is kept beside it. The two curators (or a manager) choose which
    stays; the other one remains in the gene's history."""

    def __init__(self, team_menu: "TeamMenu", repo: Repository):
        super().__init__(team_menu.owner)
        self.team, self.repo = team_menu, repo
        self.setWindowTitle("Two versions")
        self.resize(900, 420)
        box = QVBoxLayout(self)
        self.note = QLabel("", self)
        self.note.setWordWrap(True)
        box.addWidget(self.note)
        self.table = QTableWidget(0, 5, self)
        self.table.setHorizontalHeaderLabels(["Gene", "Where", "Shown now", "Kept beside it",
                                              "Who settles"])
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(3, QHeaderView.ResizeMode.Stretch)
        self.table.itemSelectionChanged.connect(self._update)
        box.addWidget(self.table, 1)
        row = QHBoxLayout()
        self.go = QPushButton("Go to", self)
        self.go.clicked.connect(self._go)
        self.keep = QPushButton("Keep the shown version", self)
        self.keep.setToolTip("The gene as it is on the track now stays, with any edit you "
                             "made to it since (so: edit it first to combine the two).")
        self.keep.clicked.connect(lambda: self._settle("shown"))
        self.other = QPushButton("Use the other version", self)
        self.other.clicked.connect(lambda: self._settle("kept"))
        self.ask = QPushButton("Ask a manager", self)
        self.ask.clicked.connect(self._ask)
        close = QPushButton("Close", self)
        close.clicked.connect(self.accept)
        for b in (self.go, self.keep, self.other, self.ask):
            row.addWidget(b)
        row.addStretch(1)
        row.addWidget(close)
        box.addLayout(row)
        self.items: list = []
        self.fill()

    @staticmethod
    def _said(base, text) -> str:
        if text is None:
            return "deleted the gene"
        if base is None:
            return "added the gene"
        return "; ".join(vdiff.describe(base, text)) or "no change"

    def fill(self) -> None:
        keep = self.current().unit if self.current() else ""
        self.items = self.repo.two_versions()
        self.table.setRowCount(len(self.items))
        for r, x in enumerate(self.items):
            who = (f"a manager ({x.ask} asked)" if x.ask else
                   "a manager (open for a week)" if self.team.two_is_old(x) else
                   f"{x.shown_by} and {x.kept_by}")
            cells = (x.unit, _where(x.place),
                     f"{x.shown_by}: {self._said(x.base, x.shown)}",
                     f"{x.kept_by}: {self._said(x.base, x.kept)}", who)
            for col, text in enumerate(cells):
                item = QTableWidgetItem(text)
                item.setToolTip(text)
                self.table.setItem(r, col, item)
            if x.unit == keep:
                self.table.selectRow(r)
        if self.items and self.table.currentRow() < 0:
            self.table.selectRow(0)
        self._update()

    def current(self):
        r = self.table.currentRow()
        return self.items[r] if 0 <= r < len(self.items) else None

    def _update(self) -> None:
        x = self.current()
        mine = x is not None and self.team.two_is_mine(self.repo, x)
        self.note.setText(
            "No gene is kept in two versions." if not self.items else
            "These genes were changed differently by two curators. Nothing was lost: "
            "one version is shown on the track, the other is kept. Go to the gene, "
            "then choose which stays (edit the shown one first to combine them). "
            "The version not chosen stays in the gene's history."
            + ("" if mine or x is None else
               f"\n\nThis one is for {x.shown_by} and {x.kept_by} (or a manager) to settle."))
        self.go.setEnabled(x is not None)
        self.keep.setEnabled(mine)
        self.other.setEnabled(mine)
        self.ask.setEnabled(mine and not x.ask and not self.team.is_manager(self.repo))

    def _go(self) -> None:
        x = self.current()
        if x is not None:
            self.team._go_to(_where(x.place))

    def _settle(self, keep: str) -> None:
        x = self.current()
        if x is not None and self.team.settle_two(x.unit, keep):
            self.fill()

    def _ask(self) -> None:
        x = self.current()
        if x is not None and self.team.ask_manager(x.unit):
            self.fill()


class ReviewDialog(QDialog):
    """Approval. Curators check genes (Approved / Finished); a manager then confirms
    them, or returns one to its curator with a note. The confirmed genes are the
    team's official result."""

    VIEWS = (("Checked, waiting for a manager", "waiting"),
             ("Returned to the curator", "returned"),
             ("Confirmed", "confirmed"))

    def __init__(self, team_menu: "TeamMenu", t, repo: Repository):
        super().__init__(team_menu.owner)
        self.team, self.t, self.repo = team_menu, t, repo
        self.boss = team_menu.is_manager(repo)
        self.setWindowTitle("Approval")
        self.resize(900, 460)
        box = QVBoxLayout(self)
        self.note = QLabel("", self)
        self.note.setWordWrap(True)
        box.addWidget(self.note)
        top = QHBoxLayout()
        self.view = QComboBox(self)
        for text, key in self.VIEWS:
            self.view.addItem(text, key)
        self.view.currentIndexChanged.connect(self.fill)
        top.addWidget(self.view)
        top.addWidget(QLabel("Curator:", self))
        self.who = QComboBox(self)
        self.who.addItem("everyone", "")
        self.who.currentIndexChanged.connect(self.fill)
        top.addWidget(self.who)
        top.addStretch(1)
        self.count = QLabel("", self)
        top.addWidget(self.count)
        box.addLayout(top)
        self.table = QTableWidget(0, 4, self)
        self.table.setHorizontalHeaderLabels(["Gene", "Where", "Curator", "What"])
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(3, QHeaderView.ResizeMode.Stretch)
        self.table.itemSelectionChanged.connect(self._update)
        self.table.itemDoubleClicked.connect(lambda _i: self._go())
        box.addWidget(self.table, 1)
        row = QHBoxLayout()
        self.go = QPushButton("Go to", self)
        self.go.clicked.connect(self._go)
        self.confirm = QPushButton("Confirm", self)
        self.confirm.clicked.connect(lambda: self._word(vser.CONFIRMED, self.picked()))
        self.confirm_all = QPushButton("Confirm all listed", self)
        self.confirm_all.clicked.connect(lambda: self._word(vser.CONFIRMED, list(self.rows)))
        self.ret = QPushButton("Return to curator…", self)
        self.ret.clicked.connect(lambda: self._word(vser.RETURNED, self.picked()))
        self.back = QPushButton("Take back", self)
        self.back.setToolTip("Remove the manager's word from the genes selected")
        self.back.clicked.connect(lambda: self._word("", self.picked()))
        close = QPushButton("Close", self)
        close.clicked.connect(self.accept)
        for b in (self.go, self.confirm, self.confirm_all, self.ret, self.back):
            row.addWidget(b)
        row.addStretch(1)
        row.addWidget(close)
        box.addLayout(row)
        self.rows: list[str] = []
        if not self.boss and team_menu.approval(t, repo)["returned_mine"]:
            self.view.setCurrentIndex(1)
        self.fill()

    LIMIT = 2000

    def fill(self) -> None:
        data = self.team.approval(self.t, self.repo)
        key = self.view.currentData()
        units = data[key]
        names = sorted({data["curator"].get(u, "") for u in units} - {""}, key=str.lower)
        want = self.who.currentData() or ""
        self.who.blockSignals(True)
        self.who.clear()
        self.who.addItem("everyone", "")
        for n in names:
            self.who.addItem(n, n)
        self.who.setCurrentIndex(max(0, self.who.findData(want)))
        self.who.blockSignals(False)
        want = self.who.currentData() or ""
        units = [u for u in units if not want or data["curator"].get(u, "") == want]
        self.rows = units
        shown = units[:self.LIMIT]
        self.table.setRowCount(len(shown))
        reviews = data["reviews"]
        for r, u in enumerate(shown):
            g = self.t.doc.genes.get(u)
            where = f"{g.seqid}:{g.start + 1:,}-{g.end:,}" if g is not None else "deleted"
            rv = reviews.get(u)
            if key == "waiting":
                line, details = self.team.gene_note(self.t, g) if g is not None else ("", [])
                what = "; ".join([line] + details[:3])
                if rv is not None and not rv.current:
                    what = f"changed since {rv.by} {rv.state} it · " + what
            else:
                what = f"{rv.state} by {rv.by}, {_day(rv.at)}" + \
                    (f": {rv.note}" if rv.note else "")
            name = (g.name or u) if g is not None else u
            for col, text in enumerate((name, where, data["curator"].get(u, ""), what)):
                item = QTableWidgetItem(text)
                item.setToolTip(text)
                item.setData(Qt.ItemDataRole.UserRole, u)
                self.table.setItem(r, col, item)
        self.count.setText(f"{len(units):,} gene{'' if len(units) == 1 else 's'}"
                           + (f" (first {self.LIMIT:,} shown)" if len(units) > self.LIMIT
                              else ""))
        self.note.setText(
            ("You are a manager: confirm what the curators checked, or return a gene "
             "with a note. Confirmed genes are the team's official result (Team ⋯ > "
             "Export a version > Confirmed version).") if self.boss else
            ("A manager (" + (", ".join(self.team.folder(self.repo).managers())
                              if self.team.folder(self.repo) is not None else "") +
             ") confirms the genes you checked, or returns one with a note. Fix a "
             "returned gene and approve it again; it then waits for the manager again."))
        self._update()

    def picked(self) -> list[str]:
        rows = sorted({i.row() for i in self.table.selectedItems()})
        return [self.table.item(r, 0).data(Qt.ItemDataRole.UserRole) for r in rows]

    def _update(self) -> None:
        key = self.view.currentData()
        some = bool(self.picked())
        self.go.setEnabled(some)
        self.confirm.setEnabled(self.boss and some and key != "confirmed")
        self.confirm_all.setEnabled(self.boss and bool(self.rows) and key == "waiting")
        self.ret.setEnabled(self.boss and some)
        self.back.setEnabled(self.boss and some and key != "waiting")

    def _go(self) -> None:
        units = self.picked()
        g = self.t.doc.genes.get(units[0]) if units else None
        if g is not None:
            self.team._go_to(f"{g.seqid}:{g.start + 1}-{g.end}")

    def _word(self, state: str, units: list[str]) -> None:
        if units and self.team.review_genes(units, state):
            self.fill()


class ContributionsDialog(QDialog):
    """Who did what since the team started, from this copy (Sync first to count
    everyone's latest work): a row per curator, and the genes of the row selected."""

    HEAD = ["Curator", "Approved, unchanged", "Modified", "New genes", "Deleted",
            "What was modified"]

    def __init__(self, team_menu: "TeamMenu", data: dict, start: int, total: int):
        super().__init__(team_menu.owner)
        self.team, self.data = team_menu, data
        self.setWindowTitle("Contributions")
        self.resize(820, 520)
        box = QVBoxLayout(self)
        touched = sum(p["approved"] + p["modified"] + p["deleted"] + p["marked"]
                      for p in data.values())
        top = QLabel(f"The team started with {start:,} genes; there are {total:,} now. "
                     f"{max(0, start - touched):,} of the starting genes are untouched. "
                     "A gene is counted for the curator who edited it last.", self)
        top.setWordWrap(True)
        box.addWidget(top)
        self.names = sorted(data, key=lambda n: -sum(
            data[n][k] for k in ("approved", "modified", "new", "deleted")))
        self.table = QTableWidget(len(self.names), len(self.HEAD), self)
        self.table.setHorizontalHeaderLabels(self.HEAD)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(5, QHeaderView.ResizeMode.Stretch)
        for r, name in enumerate(self.names):
            for col, text in enumerate(self.row(name)):
                self.table.setItem(r, col, QTableWidgetItem(text))
        self.table.itemSelectionChanged.connect(self._show)
        box.addWidget(self.table, 1)
        self.details = QPlainTextEdit(self)
        self.details.setReadOnly(True)
        self.details.setPlaceholderText("Select a curator to list their genes.")
        box.addWidget(self.details, 2)
        row = QHBoxLayout()
        save = QPushButton("Save as table…", self)
        save.clicked.connect(self._save)
        close = QPushButton("Close", self)
        close.clicked.connect(self.accept)
        row.addWidget(save)
        row.addStretch(1)
        row.addWidget(close)
        box.addLayout(row)
        if self.names:
            self.table.selectRow(0)

    def row(self, name: str) -> list[str]:
        p = self.data[name]
        what = ", ".join(f"{k} {n:,}" for k, n in sorted(p["what"].items(),
                                                        key=lambda kv: -kv[1]))
        return [name, f"{p['approved']:,}", f"{p['modified']:,}", f"{p['new']:,}",
                f"{p['deleted']:,}", what]

    def _show(self) -> None:
        r = self.table.currentRow()
        if not 0 <= r < len(self.names):
            return self.details.setPlainText("")
        lines = []
        for gene, kind, details in self.data[self.names[r]]["genes"][:2000]:
            lines.append(f"{gene}  ({kind})")
            lines += [f"    {d}" for d in details]
        self.details.setPlainText("\n".join(lines))

    def table_text(self) -> str:
        """Two tables, tab-separated: the counts, then one line per gene."""
        out = ["\t".join(self.HEAD)]
        out += ["\t".join(self.row(n)) for n in self.names]
        out += ["", "\t".join(["Curator", "Gene", "Kind", "Changes"])]
        for n in self.names:
            for gene, kind, details in self.data[n]["genes"]:
                out.append("\t".join([n, gene, kind, "; ".join(details)]))
        return "\n".join(out) + "\n"

    def _save(self) -> None:
        path, _f = QFileDialog.getSaveFileName(self, "Save contributions", "contributions.tsv",
                                               "Table (*.tsv)")
        if path:
            Path(path).write_text(self.table_text(), encoding="utf-8")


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


# the team's photos (photos/<name>.png in the team folder), set by the Team panel
_PHOTOS: dict[str, Path] = {}
_PHOTO_CACHE: dict[tuple, QPixmap] = {}


def set_photos(photos: dict[str, Path]) -> None:
    _PHOTOS.clear()
    _PHOTOS.update(photos)


def _round_photo(path: Path, size: int, ratio: float) -> QPixmap | None:
    try:
        key = (str(path), path.stat().st_mtime_ns, size, ratio)
    except OSError:
        return None
    got = _PHOTO_CACHE.get(key)
    if got is not None:
        return got
    img = QImage(str(path))
    if img.isNull():
        return None
    px = round(size * ratio)
    img = img.scaled(px, px, Qt.AspectRatioMode.KeepAspectRatioByExpanding,
                     Qt.TransformationMode.SmoothTransformation)
    out = QPixmap(px, px)
    out.fill(Qt.GlobalColor.transparent)
    p = QPainter(out)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    clip = QPainterPath()
    clip.addEllipse(0, 0, px, px)
    p.setClipPath(clip)
    p.drawImage((px - img.width()) // 2, (px - img.height()) // 2, img)
    p.end()
    out.setDevicePixelRatio(ratio)
    _PHOTO_CACHE[key] = out
    return out


def avatar_pixmap(name: str, size: int, color: str, ratio: float = 2.0) -> QPixmap:
    """A person's round mark as a picture: their photo, else their first letter on
    their colour (drawn on tracks, where no widget can go)."""
    photo = _PHOTOS.get(tf.file_name(name).lower())
    if photo is not None:
        pm = _round_photo(photo, size, ratio)
        if pm is not None:
            return pm
    px = round(size * ratio)
    out = QPixmap(px, px)
    out.fill(Qt.GlobalColor.transparent)
    p = QPainter(out)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setPen(Qt.PenStyle.NoPen)
    p.setBrush(QColor(color))
    p.drawEllipse(0, 0, px, px)
    f = QFont()
    f.setPixelSize(round(px * 0.62))
    f.setWeight(QFont.Weight.DemiBold)
    p.setFont(f)
    p.setPen(QColor("white"))
    p.drawText(out.rect(), Qt.AlignmentFlag.AlignCenter, (name[:1] or "?").upper())
    p.end()
    out.setDevicePixelRatio(ratio)
    return out


def _avatar(name: str, parent, size: int = 22, color: str | None = None) -> QLabel:
    from genomebrowser.widgets.genome_navigator import BOOKMARK_COLORS

    photo = _PHOTOS.get(tf.file_name(name).lower())
    if photo is not None:
        ratio = parent.devicePixelRatioF() if parent is not None else 1.0
        pm = _round_photo(photo, size, max(ratio, 2.0))
        if pm is not None:
            a = QLabel(parent)
            a.setFixedSize(size, size)
            a.setPixmap(pm)
            return a
    color = color or BOOKMARK_COLORS[sum(map(ord, name)) % len(BOOKMARK_COLORS)]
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
        from genomebrowser.widgets.track_item_popup import HoverTipBinder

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
        from genomebrowser.widgets.genome_navigator import _ElidedLabel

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

        _c, self.role = line("Role:")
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
        # no shared copy yet: only you, not a team. One clear way to make it one.
        self.solo_box = QWidget(self)
        sb = QVBoxLayout(self.solo_box)
        sb.setContentsMargins(0, 0, 0, 0)
        sb.setSpacing(6)
        sb.addWidget(rs.note(
            "Only you so far: this is not a team yet. Choose a shared folder (Dropbox, "
            "Google Drive, a network drive) for the team's file. You become the team's "
            "manager, and you can then add your curators' names.", self))
        self.make_team_btn = rs.button("Make it a team…", self, primary=True)
        self.make_team_btn.clicked.connect(lambda: (self.team.make_team(), self.refresh()))
        sb.addWidget(self.make_team_btn)
        bb.addWidget(self.solo_box)
        self.evidence_btn = rs.button("Add the team's evidence tracks", self)
        self.evidence_btn.clicked.connect(lambda: (self.team.add_team_evidence(),
                                                   self.refresh()))
        bb.addWidget(self.evidence_btn)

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
                ("changes", "My changes", "What you changed since your last Sync"),
                ("history", "History", "Every save point, yours and merged ones; undo one "
                                       "or go back to one")):
            b = rs.button(text, self)
            self.hints.bind(b, tip)
            self.buttons[key] = b
            row.addWidget(b, 1)
        bb.addLayout(row)
        self.result = rs.note("", self)
        bb.addWidget(self.result)

        # blocks: who works where
        self.blocks_head = rs.subhead("MY REGION", self)
        bb.addWidget(self.blocks_head)
        self.blocks_text = rs.note("", self)
        bb.addWidget(self.blocks_text)
        brow = QHBoxLayout()
        brow.setSpacing(6)
        self.buttons["take"] = rs.button("Take next block", self)
        self.hints.bind(self.buttons["take"],
                        "Take the next free block of genes as yours and go there. Everyone "
                        "sees it within a minute, without a Sync")
        brow.addWidget(self.buttons["take"], 1)
        self.go_block = rs.button("Go to my block", self)
        self.go_block.clicked.connect(lambda: self.team.go_to_my_block())
        brow.addWidget(self.go_block, 1)
        bb.addLayout(brow)
        self.next_gene = rs.button("Next unchecked gene", self)
        self.hints.bind(self.next_gene, "The next gene of your blocks not approved yet "
                        "(⌥M)" if __import__("sys").platform == "darwin"
                        else "The next gene of your blocks not approved yet (Alt+M)")
        self.next_gene.clicked.connect(lambda: (self.team.next_unchecked_gene(),
                                                self.refresh()))
        bb.addWidget(self.next_gene)
        self._claims_timer = QTimer(self)
        self._claims_timer.setInterval(60_000)       # others' blocks: looked up each minute
        self._claims_timer.timeout.connect(self._tick)
        self._claims_timer.start()

        # people: everyone's numbers (live), click to go to their block
        mates_head = QHBoxLayout()
        self.people_head = rs.subhead("PEOPLE", self)
        mates_head.addWidget(self.people_head)
        mates_head.addStretch(1)
        self.progress_link = rs.link("Progress…", self, height=18)
        self.progress_link.setFont(rs.small_font(self))
        self.progress_link.clicked.connect(lambda: self.team.progress_dialog())
        mates_head.addWidget(self.progress_link)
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
        self.total = rs.note("", self)
        bb.addWidget(self.total)
        self.add_name = rs.button("Add a name…", self)
        self.add_name.clicked.connect(lambda: (self.team.add_name(), self.refresh()))
        bb.addWidget(self.add_name)

        # comments, both ways
        ch = QHBoxLayout()
        self.comments_head = rs.subhead("COMMENTS", self)
        ch.addWidget(self.comments_head)
        ch.addStretch(1)
        self.comment_new = rs.link("New comment…", self, height=18)
        self.comment_new.setFont(rs.small_font(self))
        self.comment_new.clicked.connect(lambda: (self.team.new_comment(), self.refresh()))
        ch.addWidget(self.comment_new)
        bb.addLayout(ch)
        self.comments = QVBoxLayout()
        self.comments.setSpacing(2)
        bb.addLayout(self.comments)
        self.comments_empty = rs.note("No open comments for you. Right-click a gene, a "
                                      "block or a person to write one.", self)
        bb.addWidget(self.comments_empty)

        # activity: what everyone did lately
        ah = QHBoxLayout()
        self.activity_head = rs.subhead("ACTIVITY", self)
        ah.addWidget(self.activity_head)
        ah.addStretch(1)
        self.activity_all = rs.link("Show all…", self, height=18)
        self.activity_all.setFont(rs.small_font(self))
        self.activity_all.clicked.connect(self._all_activity)
        ah.addWidget(self.activity_all)
        bb.addLayout(ah)
        self.activity = QVBoxLayout()
        self.activity.setSpacing(1)
        bb.addLayout(self.activity)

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
        for key in ("commit", "push", "get", "branch", "export", "stats", "names",
                    "relink", "take_here", "done_block", "give_back", "block_size",
                    "review", "confirm_gene", "return_gene", "progress", "comment",
                    "next_mine", "settings", "bring", "make_team", "add_name", "photo"):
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

    def _fill_comments(self, repo) -> None:
        self._clear(self.comments)
        on = bool(repo.remote)
        for w in (self.comments_head, self.comment_new):
            w.setVisible(on)
        threads = self.team.threads_for_me("me") if on else []
        for h in threads[:6]:
            text = h.get("text", "").replace("\n", " ")
            n = len(h.get("replies", []))
            row = tl.PersonRow(h.get("by", "?"), "", tl.comment_where(h) or
                               f"To {h.get('to', 'Everyone')}",
                               text[:160] + ("…" if len(text) > 160 else "")
                               + (f" ({n} repl{'y' if n == 1 else 'ies'})" if n else ""),
                               self.team.color_of(h.get("by", "?"), repo), self)
            row.on_click = lambda _pos, h=h: (self.team.open_thread(h), self.refresh())
            self.comments.addWidget(row)
        self.comments_empty.setVisible(on and not threads)
        if on and self.isVisible():
            self.team.comments_seen(threads[:6])

    def _fill_activity(self, repo) -> None:
        self._clear(self.activity)
        folder = self.team.folder(repo)
        try:
            events = folder.activity(6) if folder is not None else []
        except OSError:
            events = []
        for e in events:
            lab = rs.note(f"{e['name']} {e['text']} · {_ago(e.get('at', ''))}", self)
            lab.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
            self.activity.addWidget(lab)
        self.activity_all.setVisible(bool(events))
        if not events and repo.remote:
            self.activity.addWidget(rs.note("Nothing yet: taking a block, sharing work and "
                                            "comments show here within seconds.", self))

    def _all_activity(self) -> None:
        repo = self.team.repo()
        folder = self.team.folder(repo)
        if folder is None:
            return
        lines = [f"{_ago(e.get('at', ''))}\t{e['name']} {e['text']}"
                 for e in folder.activity(500)]
        self.team._text("Team activity", "\n".join(lines) or "Nothing yet.")

    def _tick(self) -> None:
        if self.isVisible() and self.team.repo() is not None:
            self.team.refresh_claims()
            self.refresh()

    def _shared_menu(self, pos) -> None:
        """Right-click on the shared copy: show it in Finder, or copy its path."""
        import platform as _platform

        from genomebrowser.ui.platform import reveal_in_file_manager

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

    def _my_avatar(self, me: str, repo, a: QLabel) -> QLabel:
        """The header's avatar: in a team, a click sets your photo."""
        if repo.remote:
            a.setCursor(Qt.CursorShape.PointingHandCursor)
            self.hints.bind(a, "Your photo", "Click: choose a photo of you; the team sees "
                            "it in People and comments. Right-click your name under People "
                            "to remove it")
            a.mousePressEvent = lambda _e: (self.team.my_photo(), self.refresh())
        return a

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
        solo = not repo.remote
        self.solo_box.setVisible(solo)
        self.role.setText("only you (no team yet)" if solo else
                          ("Manager" if self.team.is_manager(repo) else "Curator"))
        self.hints.bind(self.role, "Manager" if not solo and self.team.is_manager(repo)
                        else "Your role",
                        "Managers add names, make other managers and give the final "
                        "approval (✓✓)" if not solo else
                        "Make it a team to share the work and add curators")
        if repo.remote:
            self.hints.bind(self.where, Path(repo.remote).name, str(repo.remote))
        folder = self.team.folder(repo)
        try:
            set_photos(folder.photos() if folder is not None else {})
        except OSError:
            pass
        self._clear(self.avatar_host)
        self.avatar_host.addWidget(self._my_avatar(info["me"], repo, _avatar(info["me"], self, 28,
                                           self.team.color_of(info["me"], repo)
                                           if repo.remote else None)))
        n = state["conflicts"]
        two = state["two_mine"]
        self.conflict_box.setVisible(bool(n) or bool(two))
        self.buttons["sync"].setVisible(not n and not solo)
        if two and not n:
            k = len(two)
            others = sorted({w for x in two for w in (x.shown_by, x.kept_by)
                             if clean_name(w).lower() != clean_name(info["me"]).lower()})
            self.conflict_text.setText(
                f"<b>{k} gene{'' if k == 1 else 's'}</b> kept in two versions"
                + (f" (with {', '.join(others)})" if others else "")
                + ". Nothing is lost; look at them and choose which stays.")
            self.buttons["resolve"].setText(f"Settle {k} gene{'' if k == 1 else 's'}…")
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
            self._wait_line(rs.AMBER, f"{k} edit{'' if k == 1 else 's'} not shared yet")
        elif info["maybe_dirty"]:
            self._wait_line(rs.AMBER, "Saved edits not shared yet")
        elif info["unshared"]:
            self._wait_line(rs.ACCENT, "Your work is not shared yet")
        rest = len(state["two"]) - len(two)
        if rest:
            self._wait_line(rs.VIOLET, f"{rest} gene{'' if rest == 1 else 's'} in two "
                                       "versions, for their curators (⋯ > Two versions…)")
        new = sum(m["new"] for m in info["mates"])
        if new:
            names = ", ".join(m["name"] for m in info["mates"] if m["new"])
            self._wait_line(rs.VIOLET, f"New work from {names}")
        if not self.waiting.count() and info["remote"]:
            self._wait_line(rs.GREEN, "Up to date with the shared copy")
        ap = self.team.approval(self.team._track(), repo)
        if ap["returned_mine"]:
            k = len(ap["returned_mine"])
            self._wait_line(rs.AMBER, f"{k} gene{'' if k == 1 else 's'} returned to you by "
                                      "a manager (⋯ > Approval…)")
        if ap["waiting"] and repo.remote and self.team.is_manager(repo):
            k = len(ap["waiting"])
            self._wait_line(rs.ACCENT, f"{k:,} checked gene{'' if k == 1 else 's'} to "
                                       "confirm (⋯ > Approval…)")
        pc = self.team.two_pc_line()
        if pc:
            self._wait_line(rs.AMBER, pc)
        missing = self.team.missing_evidence(repo) if repo.remote else []
        if missing:
            self._wait_line(rs.ACCENT, "The team uses " + ", ".join(p.name for p in missing[:3])
                            + (" and more" if len(missing) > 3 else "") + " for gene checks")
        self.evidence_btn.setVisible(bool(missing))
        if repo.remote:
            self.team.live_start(repo)
        bl = self.team.block_info(repo)
        for w in (self.blocks_head, self.blocks_text, self.buttons["take"], self.go_block,
                  self.next_gene):
            w.setVisible(bl is not None)
        if bl is not None:
            self.team.show_blocks(self.team._track(), repo, self.team.blocks(repo),
                                  self.team.claims(repo))
            self.blocks_text.setText(bl["text"])
            self.buttons["take"].setEnabled(bl["free"] > 0)
            self.go_block.setEnabled(bool(bl["mine"]))
        self._clear(self.mates)
        people = self.team.people(repo) if repo.remote else []
        blocks = self.team.blocks(repo)
        for p in people:
            where = []
            if p["open"] and blocks is not None:
                b = blocks.get(p["open"][0])
                if b is not None:
                    where.append(f"block {b.number} · {b.where()}")
            elif p["blocks"]:
                where.append(f"{len(p['blocks'])} block{'' if len(p['blocks']) == 1 else 's'}"
                             " finished")
            if p["me"]:
                where.append("you")
            elif p["last"]:
                where.append(f"active {_ago(p['last'])}")
            elif not p["joined"]:
                where.append("has not joined yet")
            if p["new"]:
                where.append(f"{p['new']} new save point{'' if p['new'] == 1 else 's'}")
            r = tl.PersonRow(p["name"], p["role"], tl.progress_line(p["progress"]),
                             " · ".join(where), self.team.color_of(p["name"], repo), self)
            r.on_click = lambda pos, n=p["name"]: self.team.go_to_person(n)
            r.on_menu = lambda pos, p=p: (self.team.person_menu(p, pos, self), self.refresh())
            self.hints.bind(r, p["name"], "Click: go to their block. Right-click: comment, "
                            "their work" + (", role" if self.team.is_manager(repo) else ""))
            self.mates.addWidget(r)
        if not people:
            for m in info["mates"]:
                detail = (f"{m['new']} new save point{'' if m['new'] == 1 else 's'}"
                          if m["new"] else "nothing new for you") + \
                    (f" · {m['when']}" if m["when"] else "")
                r = _MateRow(m["name"], detail, m["new"], self)
                r.on_click = lambda pos, b=m["branch"]: self.team.mate_menu(b, pos, self)
                self.mates.addWidget(r)
        self.people_head.setVisible(not solo)
        self.activity_head.setVisible(not solo)
        self.mates_empty.setVisible(not solo and not info["mates"] and len(people) <= 1)
        self.mates_empty.setText(
            "No one else yet. Add your curators with Add a name…; they join with "
            "Team > Join a team… and the shared file." if self.team.is_manager(repo) else
            "No one else has shared work yet.")
        self.total.setText(self.team.team_total(repo) if repo.remote else "")
        self.total.setVisible(bool(self.total.text()))
        self.progress_link.setVisible(bool(repo.remote))
        self.add_name.setVisible(bool(repo.remote) and self.team.is_manager(repo))
        self._fill_comments(repo)
        self._fill_activity(repo)
        self.fetched.setText(f"checked {info['fetched']}" if info["fetched"] else "")
        gene = info["gene"]
        self.gene_head.setVisible(gene is not None)
        self.gene_line.setVisible(gene is not None)
        self.buttons["gene"].setVisible(gene is not None)
        if gene is not None:
            self.gene_line.setText(gene)
        self.result.setText(self.team.last_result)
        self.result.setVisible(bool(self.team.last_result))


class TeamMenu(TeamMore):
    """The Team commands, for the editing track of a ``GeneEditor``."""

    COMMANDS = (("setup", "Start a team project…", "setup"),
                ("join", "Join a team…", "join"),
                ("make_team", "Make it a team…", "make_team"),
                ("photo", "My photo…", "my_photo"),
                ("add_name", "Add a name…", "add_name"),
                ("sync", "Sync with team", "sync"),
                ("commit", "Make a save point…", "commit"),
                ("push", "Share my work only", "push"),
                ("get", "Get one teammate's work…", "get_work"),
                ("resolve", "Two versions…", "resolve"),
                ("changes", "What did I change?", "changes"),
                ("history", "History…", "history"),
                ("gene", "History of this gene…", "gene_history"),
                ("branch", "Switch branch…", "switch_branch"),
                ("export", "Export a version as GFF3…", "export_pick"),
                ("stats", "Contributions…", "contributions"),
                ("review", "Approval…", "approval_dialog"),
                ("confirm_gene", "Confirm this gene", "confirm_gene"),
                ("return_gene", "Return this gene to its curator…", "return_gene"),
                ("take", "Take next block", "take_block"),
                ("take_here", "Take the block in view", "take_block_here"),
                ("done_block", "Finished / not finished: my block in view", "finish_block"),
                ("give_back", "Give back my block in view", "give_back_block"),
                ("block_size", "Block size…", "set_block_size"),
                ("names", "Curator names…", "curator_names"),
                ("progress", "Progress…", "progress_dialog"),
                ("comment", "New comment…", "new_comment"),
                ("next_mine", "Next unchecked gene in my region", "next_unchecked_gene"),
                ("settings", "Team settings…", "team_settings"),
                ("bring", "Bring in my earlier work…", "bring_own_dialog"),
                ("relink", "Change shared copy…", "relink"))

    def __init__(self, editor) -> None:
        self.editor = editor
        self.last_result = ""          # one line under Sync: what the last step did
        self._overview_key = None
        self._overview = None
        self.more_init()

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
                t.doc.id_tag = clean_name(got.user)   # new genes: IDs of their own
            if got is not None and got.remote:
                QTimer.singleShot(0, self._safe(lambda: self.live_start()))
        return got

    @staticmethod
    def folder(repo: Repository | None) -> tf.TeamFolder | None:
        """The team's small files beside the shared copy (None: no shared copy)."""
        if repo is None or not repo.remote:
            return None
        return tf.TeamFolder(repo.remote)

    def is_manager(self, repo: Repository | None) -> bool:
        folder = self.folder(repo)
        if folder is None:
            return True
        try:
            return folder.is_manager(repo.user)
        except OSError:
            return False

    def _seen(self, repo: Repository) -> str:
        """Note in the shared folder that this name works from this computer; a line
        for the result when the same name is (newly) in use on another computer."""
        folder = self.folder(repo)
        if folder is None or not folder.exists() or not repo.user:
            return ""
        cid, host = this_computer()
        try:
            others = folder.seen(repo.user, cid, host)
        except OSError:
            return ""
        key = f"team/known_computers/{repo.path}"
        known = set(str(QSettings().value(key, "") or "").split(","))
        new = [o for o in others if o["id"] not in known]
        QSettings().setValue(key, ",".join(sorted(known | {o["id"] for o in others})))
        if not new:
            return ""
        return (f" {repo.user} also works from "
                + ", ".join(f"{o.get('host', '?')} (since {_day(o.get('first', ''))})"
                            for o in new)
                + ". If that is not you, tell a manager.")

    # what happened to a gene (the hover card of the editing track) ------------------

    def gene_note(self, t, g) -> tuple[str, list[str]]:
        """One line on a gene's curation, and what was changed: "Original, not
        changed", "Original, approved by Alice, 12 Nov", "Changed by Alice, 12 Nov"
        (+ the changes), "New gene by Bob". Compared with the version the team
        started from; outside a team, with the file as it was opened."""
        from genomebrowser.backends import gene_models as gm

        cache = t.__dict__.setdefault("_gene_notes", {})
        got = cache.get(g.id)
        if got is not None and got[0] is g:
            return got[1]
        who = gm.unescape(g.attrs.get("last_curator", ""))
        when = _day(gm.unescape(g.attrs.get("last_edited", "")))
        by = (f" by {who}" if who else "") + (f", {when}" if who and when else "")
        repo = self.repo(t)
        note: tuple[str, list[str]]
        if repo is None:
            edits = t.doc.gene_history(g.id)
            note = ((f"Changed here ({len(edits)} edit{'' if len(edits) == 1 else 's'})"
                     if edits else "Not changed"), [])
        else:
            start = t.__dict__.get("_start_state")
            if start is None:
                row = repo.db.execute("SELECT id FROM commits WHERE parent IS NULL "
                                      "ORDER BY time, id LIMIT 1").fetchone()
                start = t._start_state = dict(repo.state(row[0])) if row else {}
            h = start.get(g.id)
            now = "\n".join(g.raw if g.raw is not None else gm.gene_lines(g)) + "\n"
            if h is None:
                note = ("New gene" + by, [])
            else:
                before = repo.blob(h)
                if vser.semantic(before) == vser.semantic(now):
                    note = ("Original, not changed", [])
                else:
                    details = vdiff.describe(before, now)
                    kinds = {change_kind(d) for d in details}
                    if kinds <= {"status"}:
                        tags = {x.tag for x in g.transcripts if x.tag}
                        word = ("approved" if tags and tags <= set(DONE_TAGS)
                                else "marked " + ", ".join(sorted(tags)) if tags
                                else "status removed")
                        note = (f"Original, {word}" + by, [])
                    else:
                        note = ("Changed" + by,
                                [d for d in details if change_kind(d) != "status"])
        cache[g.id] = (g, note)
        if len(cache) > 4000:
            cache.clear()
        return note

    def hover_rows(self, t, item) -> list[tuple[str, str]] | None:
        """The hover card of a gene or transcript on the editing track."""
        info = getattr(item, "info", None) or {}
        if "_history" in info:
            return self.history_rows(t, item)
        gid = info.get("_gid")
        tid = info.get("_tid")
        doc = t.doc
        if tid and tid in doc.tx_gene:
            g, tr = doc.find(tid)
        elif gid and gid in doc.genes:
            g, tr = doc.genes[gid], None
        else:
            return None
        rows = [("Gene", g.name if g.name else g.id)]
        if tr is not None:
            rows.append(("Transcript", tr.name or tr.id))
            if tr.tag:
                rows.append(("Status", tr.tag))
        line, details = self.gene_note(t, g)
        rows.append(("Curation", line))
        repo = self.repo(t)
        x = next((x for x in self.two_versions(repo) if x.unit == g.id), None) \
            if repo is not None else None
        blocks = self.blocks(repo) if repo is not None else None
        if blocks is not None:
            k = blocks.of(g.id, (g.seqid, g.start + 1, g.end, g.strand))
            held = self.claims(repo).get(k)
            if k:
                rows.append(("Block", f"{k} · {held['name']}" if held else f"{k} · {BLOCK_FREE}"))
        rv = self.approval(t, repo)["reviews"].get(g.id) if repo is not None else None
        if rv is not None:
            rows.append(("Approval",
                         (f"{rv.state.capitalize()} by {rv.by}, {_day(rv.at)}"
                          + (f": {rv.note}" if rv.note else "")) if rv.current else
                         f"Changed since {rv.by} {rv.state} it: waits for a manager again"))
        note = g.attrs.get(NOTE_KEY, "")
        if note:
            from genomebrowser.backends import gene_models as gm
            rows.append(("Note", gm.unescape(note)))
        if x is not None:
            rows.append(("Two versions", f"{x.shown_by}'s is shown, {x.kept_by}'s is "
                                         "kept: settle in Team"))
        if repo is not None and repo.remote:
            word = self.gene_word(t, g, tr)
            if word is not None:
                rows.append(("Approval" if rv is None else "", word[0]))
            if tr is not None and tr.attrs.get(tl.APPROVED_BY):
                used = tl.unescape(tr.attrs.get(tl.APPROVED_WITH, ""))
                rows.append(("", f"Approved by {tl.unescape(tr.attrs[tl.APPROVED_BY])}"
                                 + (f" with {used.replace(',', ', ')}" if used else "")))
            rows += self.comment_rows(t, g.id)
        for k, d in enumerate(details[:4]):
            rows.append(("What" if k == 0 else "", d))
        if len(details) > 4:
            rows.append(("", f"and {len(details) - 4} more"))
        return rows

    def curator_names(self) -> None:
        """Team ⋯ > Curator names: the list of names, roles and computers."""
        t, repo = self._ready()
        if repo is None:
            return
        folder = self.folder(repo)
        if folder is None or not folder.reachable():
            return self._say("The shared copy cannot be reached right now, and the "
                             "list of names lives beside it.", True)
        if not folder.exists():
            # a team from before there were names lists: its curators, no manager yet
            for n in repo.branches() + [b[len(SHARED):] for b in repo.branches(shared=True)]:
                if n.startswith(BRANCH_PREFIX):
                    try:
                        folder.add_member(_who(n), tf.CURATOR)
                    except ValueError:
                        pass
            if repo.user and not folder.role(repo.user):
                folder.add_member(repo.user, tf.CURATOR)
        MembersDialog(self, folder, repo.user).exec()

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
        names, lower case) already used in the team. One of those is yours only when
        you say so (the same curator on a second computer, who carries on with their
        own branch); otherwise it is refused, since it names someone else's branch."""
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
            if clean_name(name).lower() not in taken or self._is_me(name):
                QSettings().setValue(_NAME_KEY, name)
                return name
            self._say(f"Someone in this team already uses the name \"{name}\". Each "
                      "curator needs a name of their own (it names their branch).", True)
            label, last = "Your name (one no one in the team uses yet):", ""

    def _is_me(self, name: str, computers: list[dict] | None = None) -> bool:
        box = QMessageBox(self.owner)
        box.setWindowTitle("Team")
        box.setIcon(QMessageBox.Icon.Question)
        box.setText(f"\"{name}\" is already in this team.")
        used = "".join(f"{name} works from {c.get('host', '?')}, last on "
                       f"{_day(c.get('last', ''))}.\n" for c in computers or [])
        box.setInformativeText(
            used + ("\n" if used else "") +
            "Is that you, on another computer? Then this copy carries on with your own "
            "branch and everything you shared from the other computer. Sync on each "
            "computer before you switch, so neither misses the other's work.\n\n"
            "If it is someone else, choose a different name.")
        me = box.addButton("Yes, that's me", QMessageBox.ButtonRole.AcceptRole)
        box.addButton("No, another name", QMessageBox.ButtonRole.RejectRole)
        box.setDefaultButton(me)
        box.exec()
        return box.clickedButton() is me

    def _pick_name(self, folder: tf.TeamFolder) -> str:
        """Join: your name from the manager's list (no typing, so no typos). A name
        already at work on another computer is yours only when you say so."""
        names = sorted(folder.members(), key=str.lower)
        if not names:
            return ""
        last = str(QSettings().value(_NAME_KEY, "") or "")
        cid, _host = this_computer()
        while True:
            name, ok = QInputDialog.getItem(
                self.owner, "Join a team",
                "Who are you? (Not in the list: ask a manager to add your name with "
                "Team ⋯ > Curator names…)",
                names, names.index(last) if last in names else 0, False)
            if not ok or not name:
                return ""
            others = [c for c in folder.computers(name) if c["id"] != cid]
            if not others or self._is_me(name, others):
                QSettings().setValue(_NAME_KEY, name)
                return name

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
        boss = on and bool(repo.remote) and self.is_manager(repo)
        enabled["confirm_gene"] = enabled["return_gene"] = \
            boss and bool(t.genes_sel or t.selected)
        enabled["block_size"] = boss
        enabled["make_team"] = on and not repo.remote
        enabled["photo"] = on and bool(repo.remote)
        enabled["add_name"] = boss
        has_blocks = on and self.blocks(repo) is not None
        for key in ("take", "take_here", "done_block", "give_back"):
            enabled[key] = has_blocks
        two = self.two_versions(repo) if on else []
        enabled["resolve"] = bool(n) or bool(two)
        enabled["gene"] = on and bool(t.genes_sel or t.selected)
        return {"label": label, "enabled": enabled, "conflicts": n,
                "two": two, "two_mine": [x for x in two if self.two_is_mine(repo, x)],
                "repo": repo if on else None}

    # two versions of a gene ---------------------------------------------------------

    def _prefer(self, repo: Repository):
        """Which of two versions is shown until its curators settle it."""
        return default_prefer(self.block_owner(repo))

    def block_owner(self, repo: Repository):
        """``unit -> name`` of the curator who holds the gene's block (None: no blocks)."""
        blocks = self.blocks(repo)
        if blocks is None:
            return None
        claims = self.claims(repo)

        def owner(unit: str) -> str:
            held = claims.get(blocks.of(unit))
            return held["name"] if held else ""
        return owner

    # history models: a gene's earlier versions on the track -------------------------------

    HISTORY_MAX = 8

    def gene_versions(self, t, gid: str) -> list[dict]:
        """A gene's earlier versions that differ from the one on the track, newest
        first: ``{"label", "who", "when", "text", "commit", "then", "now", "kept"}``
        (``then``: what was changed to make it; ``now``: how it differs from the
        gene as it is; ``kept``: the other of two versions, not settled yet)."""
        from genomebrowser.backends import gene_models as gm

        repo = self.repo(t)
        if repo is None:
            return []
        g = t.doc.genes.get(gid)
        current = ("\n".join(g.raw if g.raw is not None else gm.gene_lines(g)) + "\n"
                   if g is not None else None)
        out, seen = [], {vser.semantic(current)}
        x = next((x for x in self.two_versions(repo) if x.unit == gid), None)
        if x is not None and x.kept and vser.semantic(x.kept) not in seen:
            seen.add(vser.semantic(x.kept))
            out.append({"label": f"{x.kept_by}'s version (kept)", "who": x.kept_by,
                        "when": x.since, "text": x.kept, "commit": None, "kept": True,
                        "then": vdiff.describe(x.base, x.kept) if x.base else [],
                        "now": vdiff.describe(x.kept, current) if current else []})
        hist = repo.history(gid)                  # newest first
        for i, (c, text) in enumerate(hist):
            if text is None:
                continue
            sem = vser.semantic(text)
            # the same version reached again (a merge, a restore) is shown once, at
            # the save point that first made it
            older = [(c2, t2) for c2, t2 in hist[i + 1:] if t2 is not None
                     and vser.semantic(t2) == sem]
            if sem in seen:
                continue
            seen.add(sem)
            first_c = older[-1][0] if older else c
            j = next(n for n, (c2, _t2) in enumerate(hist) if c2.id == first_c.id)
            before = next((t2 for _c2, t2 in hist[j + 1:] if t2 is not None), None)
            original = first_c.parent is None
            who = vser.author_of(text) or first_c.author
            out.append({"label": "Original" if original else f"{_day(first_c.time)} · {who}",
                        "who": "" if original else who, "when": first_c.time,
                        "text": text, "commit": first_c.id, "kept": False,
                        "then": [] if original or before is None
                        else vdiff.describe(before, text),
                        "now": vdiff.describe(text, current) if current else []})
        return out[:self.HISTORY_MAX]

    def toggle_history_models(self, t, gid: str) -> None:
        """Right-click a gene > Show history models: its earlier versions drawn under
        it in grey, each named by its date and curator."""
        from genomebrowser.backends import genome_tracks as gt

        if gid in t.__dict__.get("history_models", {}):
            t.set_history_models(gid, None)
        else:
            self.editor.save_track(t)
            versions = self.gene_versions(t, gid)
            if not versions:
                return self._say("This gene has no earlier version: it is as it was "
                                 "when the team started.")
            items = []
            for k, v in enumerate(versions):
                st = vdiff.structure(v["text"])
                txs = list(st.transcripts.items()) if st is not None else []
                for tid, lines in txs:
                    head = lines[0]
                    exons = sorted((f.start - 1, f.end) for f in lines[1:]
                                   if f.type == "exon") or [(head.start - 1, head.end)]
                    cds = sorted((f.start - 1, f.end) for f in lines[1:] if f.type == "CDS")
                    name = v["label"] + (f" · {tid}" if len(txs) > 1 else "")
                    items.append(gt.TrackItem(
                        exons[0][0], exons[-1][1], head.strand, name, "history",
                        info={"ID": name, "Parent": gid, "_preview": f"history {k}",
                              "_history": k},
                        blocks=[(s, e, 0) for s, e in exons], thick=cds))
            t.__dict__.setdefault("_history_versions", {})[gid] = versions
            t.set_history_models(gid, items)
        self.editor.canvas.gene_track_changed(t)

    def history_rows(self, t, item) -> list[tuple[str, str]] | None:
        """The hover card of a history model."""
        gid = item.info.get("Parent")
        versions = t.__dict__.get("_history_versions", {}).get(gid, [])
        k = item.info.get("_history")
        if not isinstance(k, int) or k >= len(versions):
            return None
        v = versions[k]
        rows = [("Earlier version", v["label"]),
                ("Gene", gid)]
        if v["kept"]:
            rows.append(("", "the other of two versions: settle in Team"))
        for i, d in enumerate(v["then"][:3]):
            rows.append(("Changed then" if i == 0 else "", d))
        for i, d in enumerate(v["now"][:4]):
            rows.append(("To get to now" if i == 0 else "", d))
        rows.append(("", "Right-click: Restore this version"))
        return rows

    def fill_history_menu(self, menu: QMenu, t, item) -> None:
        gid = item.info.get("Parent")
        versions = t.__dict__.get("_history_versions", {}).get(gid, [])
        k = item.info.get("_history")
        if isinstance(k, int) and k < len(versions):
            v = versions[k]
            head = menu.addAction(f"{gid}: {v['label']}")
            head.setEnabled(False)
            menu.addAction("Restore this version",
                           lambda: self.restore_version(t, gid, k))
        menu.addAction("Hide history models", lambda: self.toggle_history_models(t, gid))

    def restore_version(self, t, gid: str, k: int) -> bool:
        """The gene becomes this earlier version again, as a new save point (so the
        version it replaces stays in the history too)."""
        versions = t.__dict__.get("_history_versions", {}).get(gid, [])
        if k >= len(versions):
            return False
        v = versions[k]
        if v["kept"]:
            return self.settle_two(gid, "kept")
        return self.restore(v["commit"], [gid])

    # approval: the managers' word -------------------------------------------------------

    def approval(self, t, repo: Repository) -> dict:
        """Where every gene stands: ``waiting`` (checked by a curator, no manager's word
        on this version yet), ``returned`` (and ``returned_mine``), ``confirmed``; the
        managers' words (``reviews``) and each gene's curator."""
        from genomebrowser.backends import gene_models as gm

        key = (str(repo.path), repo.head_commit(), id(t.doc), t.revision)
        if getattr(self, "_approval_key", None) == key:
            return self._approval
        try:
            reviews = repo.reviews()
        except VCSError:
            reviews = {}
        curator, waiting = {}, []
        for gid, g in t.doc.genes.items():
            who = gm.unescape(g.attrs.get("last_curator", ""))
            if who:
                curator[gid] = who
            rv = reviews.get(gid)
            if rv is not None and rv.current:
                continue
            if g.transcripts and all(x.tag in DONE_TAGS for x in g.transcripts):
                waiting.append(gid)
        returned = sorted(u for u, r in reviews.items()
                          if r.state == vser.RETURNED and r.current)
        confirmed = sorted(u for u, r in reviews.items()
                           if r.state == vser.CONFIRMED and r.current)
        me = clean_name(repo.user).lower()
        self._approval = {
            "reviews": reviews, "curator": curator, "waiting": waiting,
            "returned": returned, "confirmed": confirmed,
            "returned_mine": [u for u in returned
                              if clean_name(curator.get(u, "")).lower() == me]}
        self._approval_key = key
        return self._approval

    def confirmed_count(self, t=None) -> int:
        t = t or self.editor.track()
        repo = self.repo(t) if t is not None else None
        return len(self.approval(t, repo)["confirmed"]) if repo is not None else 0

    def review_genes(self, units: list[str], state: str, note: str | None = None) -> bool:
        """A manager confirms genes, returns them with a note, or takes the word back."""
        t, repo = self._ready()
        if repo is None or not units:
            return False
        if not self.is_manager(repo):
            folder = self.folder(repo)
            self._say("Only a manager confirms or returns genes ("
                      + (", ".join(folder.managers()) if folder is not None else "") + ").")
            return False
        if state == vser.RETURNED and note is None:
            n = len(units)
            note, ok = QInputDialog.getText(
                self.owner, "Return to curator",
                f"What should be looked at again in {units[0] if n == 1 else f'these {n} genes'}?")
            note = note.strip() if ok else ""
            if not note:
                return False
        _c, err = self._busy(lambda: (self._commit_pending(t, repo),
                                      repo.review(units, state, repo.user, note or ""))[1])
        self._overview_key = None
        if err:
            self._say(err, True)
            return False
        n = len(units)
        word = {vser.CONFIRMED: "Confirmed", vser.RETURNED: "Returned"}.get(state, "Took back")
        if state == vser.RETURNED and note:
            # the manager's note is a comment thread: the curator answers in it
            cur = self.approval(t, repo)["curator"]
            for u in units[:50]:
                g = t.doc.genes.get(u)
                self.comment_on("gene", u, f"{g.seqid}:{g.start + 1:,}" if g else "",
                                to=cur.get(u, "Everyone"), text=f"Returned: {note}")
        if state:
            names = ", ".join(units[:3]) + (", …" if n > 3 else "")
            self.event(f"{word.lower()} {n} gene{'' if n == 1 else 's'} ({names})", units[0],
                       state, self._blocks_of(units))
        self._share_due = True
        self.last_result = (f"{word} {n:,} gene{'' if n == 1 else 's'}. Sync shares it "
                            "with the team.")
        self.editor.refresh()
        return True

    def _picked_genes(self, t) -> list[str]:
        got = list(t.genes_sel)
        for tid in t.selected:
            if tid in t.doc.tx_gene:
                gid = t.doc.find(tid)[0].id
                if gid not in got:
                    got.append(gid)
        return got

    def confirm_gene(self) -> None:
        t = self._track()
        if t is not None:
            self.review_genes(self._picked_genes(t), vser.CONFIRMED)

    def return_gene(self) -> None:
        t = self._track()
        if t is not None:
            self.review_genes(self._picked_genes(t), vser.RETURNED)

    def approval_dialog(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        ReviewDialog(self, t, repo).exec()
        self._overview_key = None
        self.editor.refresh()

    # blocks: who works where ----------------------------------------------------------

    def blocks(self, repo: Repository | None) -> tf.Blocks | None:
        """The team's blocks (None: no shared copy, or the manager set no size)."""
        folder = self.folder(repo)
        if folder is None:
            return None
        try:
            size = folder.block_size()
        except OSError:
            size = getattr(self, "_blocks_key", ("", 0))[1]
        if not size:
            return None
        key = (str(repo.path), size)
        if getattr(self, "_blocks_key", None) != key:
            self._blocks = tf.Blocks(repo.start_places(), size)
            self._blocks_key = key
        return self._blocks

    def claims(self, repo: Repository | None, fresh: bool = False) -> dict[int, dict]:
        """Who holds which block: read from the shared folder (again when ``fresh``)."""
        folder = self.folder(repo)
        if folder is None:
            return {}
        key = str(repo.path)
        if fresh or getattr(self, "_claims_key", None) != key:
            try:
                self._claims = folder.claims()
            except OSError:
                self._claims = getattr(self, "_claims", {}) if \
                    getattr(self, "_claims_key", None) == key else {}
            self._claims_key = key
        return self._claims

    def _is_my_name(self, repo: Repository, name: str) -> bool:
        return clean_name(name).lower() == clean_name(repo.user).lower()

    def my_blocks(self, repo: Repository) -> list[int]:
        return sorted(k for k, c in self.claims(repo).items()
                      if self._is_my_name(repo, c["name"]))

    def refresh_claims(self) -> None:
        """Look at everyone's blocks again (each minute, and after every step here). A
        block someone took a moment before you is theirs: you are told once."""
        t = self._track()
        repo = self.repo(t) if t is not None else None
        blocks = self.blocks(repo) if repo is not None else None
        if blocks is None:
            return
        claims = self.claims(repo, fresh=True)
        folder = self.folder(repo)
        lost = [(k, c["name"]) for k, c in claims.items()
                if any(self._is_my_name(repo, n) for n in c["also"])]
        for k, who in lost:
            try:
                folder.give_back(repo.user, k)
            except OSError:
                continue
            self.last_result = (f"{who} took block {k} a moment before you, so it is "
                                f"{who}'s. Take next block gives you another one.")
        if lost:
            claims = self.claims(repo, fresh=True)
        self.show_blocks(t, repo, blocks, claims)

    SHOW_BLOCKS_KEY = "team/show_blocks"

    def blocks_shown(self) -> bool:
        return str(QSettings().value(self.SHOW_BLOCKS_KEY, "true")).lower() != "false"

    def set_blocks_shown(self, on: bool) -> None:
        QSettings().setValue(self.SHOW_BLOCKS_KEY, "true" if on else "false")
        self._blocks_sig = None
        t = self._track()
        repo = self.repo(t) if t is not None else None
        blocks = self.blocks(repo) if repo is not None else None
        if blocks is not None:
            self.show_blocks(t, repo, blocks, self.claims(repo))

    def ensure_blocks(self, t) -> None:
        """Put the blocks band on the edited track when it has none yet (or drop it
        when Show blocks is off): checked once per track, then kept by Sync, Take,
        the Team page and the right-click menu."""
        key = (id(t), self.blocks_shown())
        if getattr(self, "_blocks_checked", None) == key:
            return
        self._blocks_checked = key
        repo = self.repo(t)
        if repo is None or not repo.remote:
            return
        blocks = self.blocks(repo)
        if blocks is not None:
            self.show_blocks(t, repo, blocks, self.claims(repo))

    def show_blocks(self, t, repo, blocks, claims) -> None:
        """The blocks on the edited track itself: a band under its genes, one bar per
        block in its curator's colour (grey: Not assigned) with their photo or letter
        at its right end. Right-click on the track shows or hides it."""
        canvas = self.editor.canvas
        on = self.blocks_shown()
        sig = (id(t), on, len(blocks), tuple(sorted(
            (k, c["name"], bool(c["done"])) for k, c in claims.items())))
        if getattr(self, "_blocks_sig", None) == sig and \
                bool(getattr(t, "overlay_spans", None)) == on:
            return
        self._blocks_sig = sig
        # the separate Blocks track of before (and its file) give way to the band
        old = [i for i, x in enumerate(canvas.tracks) if getattr(x, "team_blocks", False)
               or str(x.path).endswith(".blocks.gff3")]
        if old:
            canvas.remove_tracks(old)
        Path(t.path.with_name(t.path.name.removesuffix(".gff3") + ".blocks.gff3")) \
            .unlink(missing_ok=True)
        t.overlay_spans = self.block_overlay(blocks, claims, repo) if on else None
        # the band takes the track's top row: the genes move one row down (or up)
        t.revision = getattr(t, "revision", 0) + 1
        canvas._tracks_changed()
        canvas.viewport().update()

    def block_overlay(self, blocks, claims, repo) -> dict:
        """{seqid: [(start, end, colour, mark, label)]} for the edited track's block
        band (the label goes under the bar: "Block 3 · Alice")."""
        from PySide6.QtGui import QPixmap

        marks: dict[str, QPixmap] = {}

        def mark(name: str) -> QPixmap:
            if name not in marks:
                marks[name] = avatar_pixmap(name, 14, self.color_of(name, repo))
            return marks[name]

        out: dict[str, list] = {}
        for k, spans in block_spans(blocks, self._seq_lengths()).items():
            held = claims.get(k)
            color = self.color_of(held["name"], repo) if held else "#c3c9d0"
            for seqid, start, end in spans:
                out.setdefault(seqid, []).append(
                    (start - 1, end, color, mark(held["name"]) if held else None,
                     _block_label(k, held)))
        for v in out.values():
            v.sort()
        return out

    def _seq_lengths(self) -> dict[str, int]:
        fai = getattr(self.owner, "_fai", None) or {}
        out = {}
        for name, e in fai.items():
            try:
                out[str(name)] = int(e.length)
            except (AttributeError, TypeError, ValueError):
                pass
        return out

    def block_info(self, repo: Repository) -> dict | None:
        """For the panel: my blocks in words, and how many are free."""
        blocks = self.blocks(repo)
        if blocks is None:
            return None
        claims = self.claims(repo)
        mine = self.my_blocks(repo)
        done = sum(1 for c in claims.values() if c["done"])
        lines = []
        for k in mine:
            b = blocks.get(k)
            if b is None:
                continue
            lines.append(f"Block {k}: {len(b.genes):,} genes, {b.where()}"
                         + (" (finished)" if claims[k]["done"] else ""))
        if not lines:
            lines.append("You hold no block yet.")
        free = len(blocks) - len(claims)
        lines.append(f"{len(claims)} of {len(blocks)} blocks taken, {done} finished, "
                     f"{free} free.")
        return {"text": "\n".join(lines), "mine": mine, "free": free}

    def _block_in_view(self, blocks: tf.Blocks) -> int:
        canvas = self.editor.canvas
        m = getattr(canvas, "model", None)
        span = canvas.visible_span() if m is not None else None
        if m is None or span is None:
            return 0
        return blocks.at(m.ref_id, (span[0] + span[1]) // 2 + 1)

    def go_to_block_of_mode(self, key: str) -> None:
        """After Show ▾ > Blocks > Block N: the view goes to that block."""
        repo = self.repo()
        blocks = self.blocks(repo) if repo is not None else None
        b = blocks.get(int(key[6:])) if blocks is not None and key[6:].isdigit() else None
        if b is not None and b.spans:
            self._go_to_block(b)

    def _go_to_block(self, b: tf.Block) -> None:
        seqid, start, end = b.spans[0]
        self._go_to(f"{seqid}:{start}-{end}")

    def go_to_my_block(self) -> None:
        repo = self.repo()
        blocks = self.blocks(repo) if repo is not None else None
        mine = self.my_blocks(repo) if blocks is not None else []
        if not mine:
            return
        claims = self.claims(repo)
        # the first one not finished yet, else the first
        k = next((k for k in mine if not claims[k]["done"]), mine[0])
        self._go_to_block(blocks.get(k))

    def _blocks_ready(self):
        """(track, repo, blocks, folder) with fresh claims; None when the team has no
        blocks or the shared folder is away."""
        t, repo = self._ready()
        if repo is None:
            return None
        blocks = self.blocks(repo)
        folder = self.folder(repo)
        if blocks is None:
            self._say("This team has no blocks yet. A manager sets how many genes make a "
                      "block with Team ⋯ > Block size…")
            return None
        if not folder.reachable():
            self._say("The shared folder cannot be reached right now, and the blocks "
                      "are kept there.", True)
            return None
        self.claims(repo, fresh=True)
        return t, repo, blocks, folder

    def _take(self, k: int) -> bool:
        got = self._blocks_ready()
        if got is None:
            return False
        t, repo, blocks, folder = got
        b = blocks.get(k)
        if b is None:
            return False
        try:
            ok = folder.take(repo.user, k)
        except OSError as exc:
            self._say(f"The block could not be taken: {exc}", True)
            return False
        claims = self.claims(repo, fresh=True)
        if not ok:
            self._say(f"Block {k} is {claims[k]['name']}'s already.")
            return False
        self.last_result = (f"Block {k} is yours: {len(b.genes):,} genes, {b.where()}. "
                            "Everyone sees it within seconds.")
        self.event(f"took block {k} ({b.where()})", b.where(), "block", [k])
        self._absorb()
        self.show_blocks(t, repo, blocks, claims)
        self._go_to_block(b)
        return True

    def take_block(self) -> None:
        """Take the next free block (each curator is offered them in an order of their
        own, so two rarely reach for the same one)."""
        got = self._blocks_ready()
        if got is None:
            return
        _t, repo, blocks, _folder = got
        k = blocks.next_free(repo.user, self.claims(repo))
        if not k:
            return self._say("Every block is taken.")
        self._take(k)

    def take_block_here(self) -> None:
        got = self._blocks_ready()
        if got is None:
            return
        _t, repo, blocks, _folder = got
        k = self._block_in_view(blocks)
        if not k:
            return self._say("There is no block at this place.")
        self._take(k)

    def _my_block_in_view(self):
        got = self._blocks_ready()
        if got is None:
            return None
        t, repo, blocks, folder = got
        k = self._block_in_view(blocks)
        if k not in self.my_blocks(repo):
            mine = self.my_blocks(repo)
            if len(mine) != 1:
                self._say("Go to one of your blocks first (the Blocks track shows them).")
                return None
            k = mine[0]
        return t, repo, blocks, folder, k

    def finish_block(self) -> None:
        got = self._my_block_in_view()
        if got is None:
            return
        t, repo, blocks, folder, k = got
        done = not self.claims(repo)[k]["done"]
        try:
            folder.set_done(repo.user, k, done)
        except OSError as exc:
            return self._say(str(exc), True)
        self.last_result = (f"Block {k} is marked finished." if done
                            else f"Block {k} is open again.")
        self.event(f"finished block {k}" if done else f"opened block {k} again", "",
                   "block", [k])
        self.show_blocks(t, repo, blocks, self.claims(repo, fresh=True))

    def give_back_block(self) -> None:
        got = self._my_block_in_view()
        if got is None:
            return
        t, repo, blocks, folder, k = got
        try:
            folder.give_back(repo.user, k)
        except OSError as exc:
            return self._say(str(exc), True)
        self.last_result = f"Block {k} is free again. Your edits in it stay."
        self.event(f"gave back block {k}", "", "block", [k])
        self.show_blocks(t, repo, blocks, self.claims(repo, fresh=True))

    def set_block_size(self) -> None:
        """Managers: how many genes make a block (set once, when the team starts)."""
        t, repo = self._ready()
        if repo is None:
            return
        folder = self.folder(repo)
        if folder is None or not folder.reachable():
            return self._say("The shared copy cannot be reached right now.", True)
        if not self.is_manager(repo):
            return self._say("A manager sets the block size ("
                             + (", ".join(folder.managers()) or "none yet") + ").")
        now = folder.block_size()
        if now and folder.claims():
            return self._say(f"Blocks are {now} genes, and some are taken already. A new "
                             "size would move every block, so it stays as it is.")
        size = self._ask_block_size(now or 300)
        if size is None:
            return
        folder.set_value("block_genes", size)
        self._blocks_key = None
        self._blocks_sig = None
        self.refresh_claims()

    def _ask_block_size(self, start: int = 300) -> int | None:
        size, ok = QInputDialog.getInt(
            self.owner, "Blocks",
            "Curators take the genome one block at a time, so no two work on the same "
            "genes.\nGenes in a block (0: no blocks):", start, 0, 100000, 50)
        return int(size) if ok else None

    def _outside_needs_note(self, t, repo: Repository) -> bool:
        """Would a Sync ask for a note (a change in someone else's block)?"""
        blocks = self.blocks(repo)
        if blocks is None:
            return False
        claims = self.claims(repo)
        try:
            changes = repo.status()
        except VCSError:
            return True
        for ch in changes:
            held = claims.get(blocks.of(ch.unit, ch.place))
            if held and not self._is_my_name(repo, held["name"]) and ch.unit in t.doc.genes \
                    and not ch.details[:1] == ["the two versions were settled"]:
                return True
        return False

    def _outside_note(self, t, repo: Repository) -> bool:
        """Before a Sync: genes changed in a block someone else holds get a short note,
        kept on the gene. False when the curator cancels (the Sync is not done)."""
        from genomebrowser.backends import gene_models as gm

        blocks = self.blocks(repo)
        if blocks is None:
            return True
        claims = self.claims(repo)
        mine = []
        for ch in repo.status():
            held = claims.get(blocks.of(ch.unit, ch.place))
            if held and not self._is_my_name(repo, held["name"]) and ch.unit in t.doc.genes \
                    and not ch.details[:1] == ["the two versions were settled"]:
                mine.append((ch.unit, held["name"], blocks.of(ch.unit, ch.place)))
        if not mine:
            return True
        listed = ", ".join(f"{u} ({w}'s block {k})" for u, w, k in mine[:6]) + \
            (f" and {len(mine) - 6} more" if len(mine) > 6 else "")
        text, ok = QInputDialog.getText(
            self.owner, "Sync with team",
            f"You changed {len(mine)} gene{'' if len(mine) == 1 else 's'} in blocks held "
            f"by others: {listed}.\nThat is fine. A short note why (it is kept on "
            f"{'the gene' if len(mine) == 1 else 'each gene'}):")
        text = text.strip() if ok else ""
        if not text:
            self._say("Sync was not done: the note is needed for changes in someone "
                      "else's block.")
            return False
        import time as _time

        note = f"{repo.user}, {_time.strftime('%Y-%m-%d')}: {text}"

        def run(work) -> None:
            for g in work.values():
                old = gm.unescape(g.attrs.get(NOTE_KEY, ""))
                g.attrs[NOTE_KEY] = gm.escape(f"{old} | {note}" if old else note)

        t.doc._edit("Note for the block's curator", [u for u, _w, _k in mine], run)
        t.sync()
        self.editor.save_track(t)
        return True

    def two_versions(self, repo: Repository) -> list:
        """The genes kept in two versions (read again only after a new save point)."""
        key = (str(repo.path), repo.head, repo.head_commit())
        if getattr(self, "_two_key", None) != key:
            try:
                self._two = repo.two_versions()
            except VCSError:
                self._two = []
            self._two_key = key
        return self._two

    @staticmethod
    def two_is_old(x) -> bool:
        """Open for a week: it goes on the managers' list."""
        import datetime as dt
        try:
            then = dt.datetime.fromisoformat(x.since)
        except ValueError:
            return False
        return (dt.datetime.now(dt.timezone.utc) - then).days >= 7

    def two_is_mine(self, repo: Repository, x) -> bool:
        """The two curators involved settle it; a manager has the last word (and gets
        the ones a curator asked about or that stayed open for a week)."""
        me = clean_name(repo.user).lower()
        return me in (clean_name(x.shown_by).lower(), clean_name(x.kept_by).lower()) \
            or self.is_manager(repo)

    def settle_two(self, unit: str, keep: str) -> bool:
        t, repo = self._ready()
        if repo is None:
            return False
        _c, err = self._busy(lambda: repo.settle(unit, keep))
        self._reload(t)
        if err:
            self._say(err, True)
            return False
        self.last_result = f"Settled {unit}. Sync shares it with the team."
        return True

    def ask_manager(self, unit: str) -> bool:
        t, repo = self._ready()
        if repo is None:
            return False
        _c, err = self._busy(lambda: repo.ask_manager(unit, repo.user))
        self._overview_key = None
        if err:
            self._say(err, True)
            return False
        self.last_result = f"A manager is asked about {unit}. Sync sends the question."
        self.editor.refresh()
        return True

    # what the panel shows ---------------------------------------------------------

    def start_count(self, t=None) -> int:
        """Genes the team started from (the first save point); 0 outside a team."""
        t = t or self.editor.track()
        if t is None:
            return 0
        got = t.__dict__.get("_start_count")
        if not got:
            repo = self.repo(t)
            try:
                got = repo.start_units() if repo is not None else 0
            except Exception:       # noqa: BLE001 — only the count is lost
                got = 0
            t._start_count = got
        return got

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
        solo = self.solo_to_team(t, repo) if shared else ""
        if shared:
            self.live_start(repo)
        self._say(f"The team project is set up ({repo.path.name}, next to the annotation). "
                  f"You work on the branch {repo.head}.\n\n"
                  + (solo + "\n\n" if solo else "")
                  + (f"You are the team's manager. Add your curators' names with "
                     f"Add a name… (Team tab, under People); they then join with "
                     f"Team > Join a team… and the shared file:\n{shared}"
                     if shared else "It is not a team yet (no shared folder chosen). "
                     "When you want one: Make it a team… on the Team tab."))

    def make_team(self) -> None:
        """A copy with no shared file yet becomes a team: choose the shared folder;
        whoever does this is the team's first manager."""
        t, repo = self._ready()
        if repo is None:
            return
        if repo.remote:
            return self._say(f"This is a team already; its shared file is\n{repo.remote}")
        shared = self._choose_shared(repo)
        if not shared:
            return
        solo = self.solo_to_team(t, repo)
        self.live_start(repo)
        self._overview_key = None
        self._say(f"It is a team now, and you are its manager.\n\n"
                  + (solo + "\n\n" if solo else "")
                  + "Add your curators' names with Add a name… (Team tab, under People). "
                  f"They join with Team > Join a team… and this shared file:\n{shared}")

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
        folder_ = tf.TeamFolder(got)
        try:
            if not folder_.exists() and repo.user:
                # whoever makes the shared copy is the team's first manager
                folder_.add_member(repo.user, tf.MANAGER, by=repo.user)
                size = self._ask_block_size()
                if size:
                    folder_.set_value("block_genes", size)
            self._seen(repo)
        except (OSError, ValueError):
            pass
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
        folder_ = tf.TeamFolder(shared)
        if folder_.exists() and folder_.members():
            name = self._pick_name(folder_)
        else:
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
        brought = ("\n\nCurated this annotation on your own before? Team ⋯ > Bring in my "
                   "earlier work… adds it to your branch, gene by gene.")
        path = repo.working
        genome = self.check_genome(path)
        self._seen(repo)
        QSettings().setValue(f"team/known_computers/{repo.path}", ",".join(
            c["id"] for c in (folder_.computers(name) if folder_.exists() else [])))
        repo.close()
        self.owner._load_tracks([path], [{"editable": True}])
        self._say(f"You joined the team: your copy is {path}, open for editing, on the "
                  f"branch {BRANCH_PREFIX + clean_name(name)}.\n\nEdit genes, then press Sync "
                  "with team to share yours and get everyone else's." + brought
                  + (f"\n\n{genome}" if genome else ""), bool(genome))

    @staticmethod
    def _note(repo: Repository):
        """The history note of a Sync, written from what changed: "Bob: 3 genes
        (g1, g2, g7)". Every save point also carries its author's name."""
        def say(units: list[str]) -> str:
            genes = [u for u in units if not u.startswith("#")]
            n = len(genes)
            if not n:
                return f"Curation by {repo.user}"
            names = ", ".join(genes[:3]) + (", …" if n > 3 else "")
            return f"{repo.user}: {n} gene{'' if n == 1 else 's'} ({names})"
        return say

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
        done, err = self._busy(lambda: repo.commit(msg.strip() or self._note(repo)))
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
                                       repo.merge(branch, prefer=self._prefer(repo),
                                                  tolerance=self.tolerance(repo)))[1])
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
        elif got.two:
            self._say(f"Merged {who}: {got.merged} gene(s) came in. {len(got.two)} "
                      "were changed differently by both of you: both versions are kept "
                      "(Team: Settle)." + warn)
        else:
            self._say(f"Merged {who}: {got.merged} gene(s) came in, no conflicts." + warn)
        return got

    def sync(self, quiet: bool = False) -> bool:
        self.flush_confirms()
        return self._sync(quiet)

    def _sync(self, quiet: bool = False) -> bool:
        """Sync with team: a save point of your edits, every teammate's new work merged
        in (gene by gene; conflicts stop here for you to settle), then yours shared.
        ``quiet`` (merging by itself when idle): no questions; when one would be
        needed (a merge waits, a note for a change in someone else's block) nothing
        is done. True when it went through."""
        if quiet:
            t = self.editor.track()
            repo = self.repo(t) if t is not None else None
            if repo is None or not repo.remote or not Path(repo.remote).is_file() \
                    or repo.merging():
                return False
            self.claims(repo, fresh=True)
            if self._outside_needs_note(t, repo):
                return False
            self.editor.save_track(t)
            say = lambda text, warn=False: setattr(self, "last_result", text)  # noqa: E731
        else:
            t, repo = self._ready()
            if repo is None or not self._remote_ok(repo):
                return False
            say = self._say
        if repo.merging():
            self.resolve()
            if repo.merging():
                return False
        if not repo.remote and not self._choose_shared(repo):
            return False
        self.claims(repo, fresh=True)
        if not quiet and not self._outside_note(t, repo):
            return False
        shared_units: list[str] = []
        note_of = self._note(repo)

        def note(changed):
            shared_units[:] = [u for u in changed if not u.startswith("#")]
            return note_of(changed)
        made, err = self._busy(lambda: repo.commit(note)
                               if not repo.merging() else None)
        if err:
            say(err, True)
            return False
        _n, err = self._busy(repo.fetch)
        if err:
            say(err, True)
            return False
        self._mark_clean(t)
        self._fetched(repo)
        graph = repo._graph()
        got_from = []
        prefer = self._prefer(repo)
        tol = self.tolerance(repo)
        two: set[str] = set()
        near: set[str] = set()
        # first the shared copy's version of the branch you are on: someone else (or
        # you on another computer) may have shared onto it; then every teammate
        sources = [(repo.head, repo.ref(SHARED + repo.head), SHARED + repo.head)]
        sources += [(n, *self._tip(repo, n)) for n in self.teammates(repo)]
        for name, tip, ref in sources:
            mine = repo.head_commit()
            if not tip or (mine and tip in repo.ancestors(mine, graph)):
                continue
            res, err = self._busy(lambda r=ref: repo.merge(r, prefer=prefer,
                                                           tolerance=tol))
            if err:
                self._reload(t)
                say(err, True)
                return False
            graph = repo._graph()
            if res.kind == "conflicts":
                self._reload(t)
                self.last_result = (f"Stopped at {_who(name)}'s work: settle the conflicts, "
                                    "then Sync again.")
                if quiet:
                    return False
                self.resolve()
                if repo.merging():
                    return False
                continue
            two.update(res.two or [])
            near.update(res.near or [])
            k = res.merged
            got_from.append(f"{k} gene{'' if k == 1 else 's'} from {_who(name)}" if k
                            else f"{_who(name)}'s save points")
        if got_from:
            self._reload(t)
        _b, err = self._busy(repo.push)
        if err:
            say(err, True)
            return False
        self._overview_key = None
        import time as _time

        parts = []
        if made:
            parts.append("saved your edits")
        if got_from:
            parts.append("got " + ", ".join(got_from))
        parts.append("shared")
        self.last_result = (
            f"Synced {_time.strftime('%H:%M')}: " + ", ".join(parts) + "."
            + (f" {len(two)} gene{'' if len(two) == 1 else 's'} changed differently by "
               "two curators: both versions are kept." if two else "")
            + (f" {len(near)} gene{'' if len(near) == 1 else 's'} curated the same by two "
               f"people (only the ends ≤ {tol} bp apart): the first curator's stays."
               if near else "")
            + self._seen(repo))
        if shared_units:
            self.share_event(repo, shared_units)
        self._remote_new = False
        self._absorb()
        self.refresh_claims()
        return True

    def resolve(self) -> None:
        t, repo = self._ready()
        if repo is None:
            return
        items = repo.conflicts()
        if not items:
            if not repo.two_versions():
                return self._say("No gene is kept in two versions.")
            TwoVersionsDialog(self, repo).exec()
            self._overview_key = None
            self.editor.refresh()
            return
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

    def contributions(self) -> None:
        """Team ⋯ > Contributions: who approved, modified, created and deleted what."""
        t, repo = self._ready()
        if repo is None:
            return
        got, err = self._busy(lambda: repo.contributions(working=True))
        if err:
            return self._say(err, True)
        ContributionsDialog(self, got, repo.start_units(), len(t.doc.genes)).exec()

    def export_pick(self) -> None:
        """Team ⋯ > Export a version: yours, a teammate's, or the shared copy's."""
        t, repo = self._ready()
        if repo is None:
            return
        names = [CONFIRMED_VERSION, repo.head] + self.teammates(repo)
        branch, ok = QInputDialog.getItem(self.owner, "Export a version as GFF3",
                                          "Which version:", names, 1, False)
        if ok and branch == CONFIRMED_VERSION:
            self.export_confirmed()
        elif ok:
            self.export_version(branch, _who(branch))

    def export_confirmed(self) -> bool:
        """The official result: the genes a manager confirmed, as confirmed; every
        other gene as it was when the team started."""
        t, repo = self._ready()
        if repo is None:
            return False
        stem = t.path.name.removesuffix(".gff3")
        path, _f = QFileDialog.getSaveFileName(
            self.owner, "Export the confirmed version",
            str(t.path.with_name(f"{stem}.confirmed.gff3")), "GFF3 (*.gff3 *.gff)")
        if not path:
            return False

        def work():
            self._commit_pending(t, repo)
            state, n = repo.confirmed_state()
            Path(path).write_text(
                vser.join_units({k: repo.blob(h) for k, h in state.items()}),
                encoding="utf-8")
            return n, sum(1 for k in state if not k.startswith("#"))

        got, err = self._busy(work)
        if err:
            self._say(err, True)
            return False
        self._say(f"Exported the confirmed version to {path}: {got[1]:,} genes, "
                  f"{got[0]:,} of them confirmed by a manager; the others are as they "
                  "were when the team started.")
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
            if key == "resolve" and state["conflicts"]:  # a merge from before
                text = f"Resolve conflicts ({state['conflicts']})…"
            menu.addAction(text, getattr(self, slot)).setEnabled(state["enabled"][key])
            if key in ("join", "sync", "resolve", "gene"):
                menu.addSeparator()
