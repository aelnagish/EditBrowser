"""Editing gene models from the genome browser: the commands (context menu, Genes menu,
shortcuts) and the Gene editor section of the side panel.

``GeneEditor`` belongs to the ``ContigViewPanel``. The edits themselves are in
``backends/gene_models.py``; the drawing and the exon-edge drag are in
``genome_tracks_view.py``.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QObject, QSettings, Qt, Signal
from PySide6.QtGui import QAction, QBrush, QColor, QGuiApplication, QKeySequence
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QMessageBox,
    QComboBox,
    QFormLayout,
    QGroupBox,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QTabWidget,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from genomeflow.backends import gene_models as gm
from genomeflow.backends import genome_tracks as gt

SPLIT_MIN_INTRON = 40  # Split exon here: no shorter intron is proposed
NEW_GENE_BP = 300     # New gene here: this long, centred on the mouse
EXON_PX = 30          # Add exon here: an exon this wide on screen, to be dragged next
GAP_PX = 6            # an exon split at a point: an intron this wide, to be dragged next
VIEW_PAD = 0.15       # room around a gene jumped to, as a part of its length


def _is_editable(t) -> bool:
    return bool(getattr(t, "editable", False))


class TextDialog(QDialog):
    """A box to paste text into."""

    def __init__(self, title: str, label: str, parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(560, 340)
        box = QVBoxLayout(self)
        box.addWidget(QLabel(label, self))
        self.text = QPlainTextEdit(self)
        box.addWidget(self.text)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                                   | QDialogButtonBox.StandardButton.Cancel, self)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        box.addWidget(buttons)


class InfoDialog(QDialog):
    """The Information editor, as in Apollo: name, symbol and description of the gene;
    name, status, comments, cross-references, GO terms and other attributes of the
    transcript."""

    def __init__(self, gene, transcript, parent=None) -> None:
        super().__init__(parent)
        self.setWindowTitle(f"Information: {transcript.id}")
        self.resize(560, 620)
        box = QVBoxLayout(self)
        self.gene_fields = self._form(box, f"Gene {gene.id}", gene.attrs, with_lists=False)
        self.tx_fields = self._form(box, f"Transcript {transcript.id}", transcript.attrs,
                                    with_lists=True)
        used = {k for k, _l in gm.INFO_FIELDS} | {k for k, _l in gm.LIST_FIELDS} \
            | {gm.TAG_KEY}
        rest = {k: v for k, v in transcript.attrs.items() if k not in used}
        box.addWidget(QLabel("Other attributes of the transcript", self))
        self.table = QTableWidget(len(rest) + 1, 2, self)
        self.table.setHorizontalHeaderLabels(["Attribute", "Value"])
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setVisible(False)
        for r, (k, v) in enumerate(rest.items()):
            self.table.setItem(r, 0, QTableWidgetItem(k))
            self.table.setItem(r, 1, QTableWidgetItem(gm.unescape(v)))
        self.table.cellChanged.connect(self._keep_free_row)
        box.addWidget(self.table, 1)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                                   | QDialogButtonBox.StandardButton.Cancel, self)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        box.addWidget(buttons)

    def _form(self, box, title: str, attrs: dict, *, with_lists: bool) -> dict:
        group = QGroupBox(title, self)
        form = QFormLayout(group)
        fields: dict = {}
        for key, label in gm.INFO_FIELDS:
            w = QLineEdit(gm.unescape(attrs.get(key, "")), group)
            form.addRow(label, w)
            fields[key] = w
        if with_lists:
            status = QComboBox(group)
            status.addItems(["", *gm.TAGS])
            status.setEditable(True)
            status.setCurrentText(gm.unescape(attrs.get(gm.TAG_KEY, "")))
            form.addRow("Status", status)
            fields[gm.TAG_KEY] = status
            for key, label in gm.LIST_FIELDS:
                w = QPlainTextEdit(group)
                w.setPlaceholderText("One per line")
                w.setFixedHeight(64 if key == "Note" else 44)
                w.setPlainText("\n".join(gm.unescape(x) for x in attrs.get(key, "").split(",")
                                         if x))
                form.addRow(label, w)
                fields[key] = w
            canned = QComboBox(group)
            canned.addItem("Add a standard comment…")
            canned.addItems(gm.CANNED_COMMENTS)
            canned.activated.connect(lambda i: self._add_comment(canned, i))
            form.addRow("", canned)
        box.addWidget(group)
        return fields

    def _add_comment(self, combo: QComboBox, i: int) -> None:
        if i > 0:
            note = self.tx_fields["Note"]
            text = note.toPlainText().rstrip()
            note.setPlainText((text + "\n" if text else "") + combo.itemText(i))
        combo.setCurrentIndex(0)

    def _keep_free_row(self, row: int, _col: int) -> None:
        if row == self.table.rowCount() - 1:
            self.table.setRowCount(row + 2)

    @staticmethod
    def _value(w):
        if isinstance(w, QComboBox):
            return w.currentText().strip()
        if isinstance(w, QPlainTextEdit):
            return [x.strip() for x in w.toPlainText().splitlines() if x.strip()]
        return w.text().strip()

    def values(self) -> tuple[dict, dict]:
        gene = {k: self._value(w) for k, w in self.gene_fields.items()}
        tx = {k: self._value(w) for k, w in self.tx_fields.items()}
        for r in range(self.table.rowCount()):
            k, v = self.table.item(r, 0), self.table.item(r, 1)
            if k is not None and k.text().strip():
                tx[k.text().strip()] = v.text() if v is not None else ""
        return gene, tx


class AnnotationList(QWidget):
    """Every gene of the editing track in a table, as Apollo's Annotations tab: filter by
    name or status, click to go there."""

    COLUMNS = ("Name", "Location", "Type", "Status")

    def __init__(self, editor: "GeneEditor") -> None:
        super().__init__()
        self.editor = editor
        self.stale = True
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 4, 0, 0)
        box.setSpacing(4)
        self.search = QLineEdit(self)
        self.search.setPlaceholderText("Filter by name, ID or note…")
        self.search.setClearButtonEnabled(True)
        self.search.textChanged.connect(self.fill)
        box.addWidget(self.search)
        self.status = QComboBox(self)
        self.status.addItems(["Any status", "No status", *gm.TAGS])
        self.status.currentIndexChanged.connect(self.fill)
        box.addWidget(self.status)
        self.table = QTableWidget(0, len(self.COLUMNS), self)
        self.table.setHorizontalHeaderLabels(self.COLUMNS)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(20)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.cellClicked.connect(self._picked)
        box.addWidget(self.table, 1)
        self.count = QLabel("", self)
        box.addWidget(self.count)

    LIMIT = 5000           # rows listed at once; filter for the rest

    def fill(self, *_a) -> None:
        self.stale = False
        track = self.editor.track()
        rows = []
        if track is not None:
            q = self.search.text().strip().lower()
            want = self.status.currentText()
            for g in track.doc.genes.values():
                for t in g.transcripts:
                    status = t.tag
                    if want == "No status" and status or want in gm.TAGS and status != want:
                        continue
                    if q and q not in t.id.lower() and q not in g.id.lower() and \
                            q not in t.name.lower() and q not in g.name.lower() and \
                            not any(q in gm.unescape(v).lower() for v in t.attrs.values()):
                        continue
                    rows.append((g, t))
        rows.sort(key=lambda gt_: (gt_[0].seqid, gt_[1].start))
        if track is not None:
            done = sum(1 for g in track.doc.genes.values() for t in g.transcripts
                       if t.tag in ("Approved", "Finished"))
            total = sum(len(g.transcripts) for g in track.doc.genes.values())
            self.progress = f" · {done:,} of {total:,} approved or finished"
        else:
            self.progress = ""
        shown = rows[:self.LIMIT]
        self.table.setSortingEnabled(False)
        self.table.setRowCount(len(shown))
        for r, (g, t) in enumerate(shown):
            values = (t.name if t.name != t.id else g.name, f"{g.seqid}:{t.start + 1:,}",
                      t.kind, t.tag)
            for c, v in enumerate(values):
                item = QTableWidgetItem(v)
                item.setData(Qt.ItemDataRole.UserRole, t.id)
                self.table.setItem(r, c, item)
        self.table.setSortingEnabled(True)
        n = len(rows)
        self.count.setText(f"{n:,} listed" + (f" (first {self.LIMIT:,} shown)"
                                              if n > self.LIMIT else "") + self.progress)
        self.count.setWordWrap(True)

    def _picked(self, row: int, _col: int) -> None:
        item = self.table.item(row, 0)
        if item is not None:
            self.editor.go_to_transcript(item.data(Qt.ItemDataRole.UserRole))


class GenePanel(QWidget):
    """The selected transcript: what it is, what looks wrong, and its exons."""

    def __init__(self, editor: "GeneEditor") -> None:
        super().__init__()
        self.editor = editor
        self._filling = False
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        self.tabs = QTabWidget(self)
        self.tabs.setDocumentMode(True)
        outer.addWidget(self.tabs)
        page = QWidget(self)
        self.tabs.addTab(page, "Selected")
        self.annotations = AnnotationList(editor)
        self.tabs.addTab(self.annotations, "Annotations")
        self.tabs.currentChanged.connect(
            lambda i: self.annotations.fill() if i == 1 and self.annotations.stale else None)
        box = QVBoxLayout(page)
        box.setContentsMargins(4, 6, 4, 4)
        box.setSpacing(6)
        self.title = QLabel("Click a transcript on the editing track", self)
        self.title.setWordWrap(True)
        self.title.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        box.addWidget(self.title)
        self.sub = QLabel("", self)
        self.sub.setWordWrap(True)
        box.addWidget(self.sub)
        self.issues = QListWidget(self)
        self.issues.setMaximumHeight(84)
        self.issues.setToolTip("Click one to go there")
        self.issues.itemClicked.connect(self._go_to_issue)
        box.addWidget(self.issues)
        self.evidence = QLabel("", self)
        self.evidence.setWordWrap(True)
        self.evidence.setToolTip("Introns: read alignments that splice exactly there. "
                                 "Edges: exon edges that other tracks or read introns share")
        box.addWidget(self.evidence)
        self.fixes = QListWidget(self)
        self.fixes.setMaximumHeight(70)
        self.fixes.setToolTip("Suggested by the reads. Click to look, double-click to apply")
        self.fixes.itemClicked.connect(self._go_to_issue)
        self.fixes.itemDoubleClicked.connect(self._apply_fix)
        box.addWidget(self.fixes)
        approve = QHBoxLayout()
        self.approve = QPushButton("Approve and next", self)
        self.approve.setToolTip("Status Approved, then the next transcript (Alt+A)")
        self.approve.clicked.connect(lambda: editor.approve_and_next())
        self.review = QPushButton("Review later", self)
        self.review.setToolTip("Status Needs review")
        self.review.clicked.connect(lambda: editor.set_tag("Needs review"))
        approve.addWidget(self.approve)
        approve.addWidget(self.review)
        box.addLayout(approve)
        self.exons = QTableWidget(0, 4, self)
        self.exons.setHorizontalHeaderLabels(["Start", "End", "bp", "Intron"])
        self.exons.verticalHeader().setDefaultSectionSize(20)
        self.exons.verticalHeader().setMinimumWidth(18)
        head = self.exons.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setStretchLastSection(True)
        self.exons.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.exons.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.exons.setFixedHeight(150)
        self.exons.setToolTip("Exons, 5' to 3', with the intron after each and the reads "
                              "that span it. Double-click a start or end to type it")
        self.exons.cellChanged.connect(self._exon_typed)
        self.exons.itemSelectionChanged.connect(self._exon_picked)
        box.addWidget(self.exons)
        self.history_label = QLabel("History of this gene", self)
        box.addWidget(self.history_label)
        self.history = QListWidget(self)
        self.history.setMaximumHeight(90)
        self.history.setToolTip("Select an edit, then Revert to put the gene back to how it "
                                "was before it")
        box.addWidget(self.history)
        self.revert = QPushButton("Revert to before it", self)
        self.revert.clicked.connect(self._revert)
        box.addWidget(self.revert)
        row = QHBoxLayout()
        row.setSpacing(4)
        self.undo = QPushButton("Undo", self)
        self.undo.clicked.connect(editor.undo)
        self.redo = QPushButton("Redo", self)
        self.redo.clicked.connect(editor.redo)
        self.save = QPushButton("Save", self)
        self.save.setToolTip("Write the curated GFF3")
        self.save.clicked.connect(lambda: editor.save_all(tell=True))
        self.copy = QToolButton(self)
        self.copy.setText("Copy ▾")
        self.copy.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QMenu(self.copy)
        for label, kind in (("mRNA", "exon"), ("CDS", "cds"), ("Protein", "protein")):
            menu.addAction(label, lambda k=kind: editor.copy_sequence(k))
        self.copy.setMenu(menu)
        for w in (self.undo, self.redo, self.save, self.copy):
            row.addWidget(w)
        box.addLayout(row)
        self.status = QLabel("", self)
        self.status.setWordWrap(True)
        box.addWidget(self.status)
        splice = QHBoxLayout()
        splice.setSpacing(8)
        splice_lbl = QLabel("Also accept:", self)
        splice_lbl.setToolTip("GT–AG is always treated as a right splice site. Tick the "
                              "rarer pairs to accept them too.")
        splice.addWidget(splice_lbl)
        self.accept_gc = QCheckBox("GC–AG", self)
        self.accept_gc.setToolTip("U2-type GC–AG (~0.5–0.9% of human sites)")
        self.accept_at = QCheckBox("AT–AC", self)
        self.accept_at.setToolTip("U12-type AT–AC (~0.05–0.1% of human sites)")
        s = QSettings()
        self.accept_gc.setChecked(bool(s.value(_SPLICE_GC_KEY, False, type=bool)))
        self.accept_at.setChecked(bool(s.value(_SPLICE_AT_KEY, False, type=bool)))
        self.accept_gc.toggled.connect(lambda _on: self._splice_options_changed())
        self.accept_at.toggled.connect(lambda _on: self._splice_options_changed())
        splice.addWidget(self.accept_gc)
        splice.addWidget(self.accept_at)
        splice.addStretch(1)
        box.addLayout(splice)
        self.legend = QLabel("", self)
        self.legend.setWordWrap(True)
        self.legend.setStyleSheet("color: palette(mid); font-size: 11px;")
        box.addWidget(self.legend)
        self._update_legend()

    def _update_legend(self) -> None:
        pairs = gm.format_splice_pairs(allowed_canonical_sites()).replace("…", "-")
        self.legend.setText(
            f"<span style='color:#d6452f'>▌</span> splice site not {pairs}"
            "<br><span style='color:#d6452f'>─</span> intron that no read spans"
            " (shown when reads are loaded)"
            f"<br><span style='color:#1e9e5a'>▌</span> right splice edge ({pairs})"
            "<br><span style='color:#1e9e5a'>─</span> intron supported by reads"
            " (even if the splice site is wrong)"
            "<br><span style='color:#1e9e5a'>▌</span> drag: green with junction reads or a"
            " sharp coverage step; <span style='color:#c77700'>amber</span> = annotation /"
            " isoform"
            "<br><span style='color:#d6452f'>name</span> turns red when any of these"
            " (or CDS start/stop/frame) fails")

    def _splice_options_changed(self) -> None:
        QSettings().setValue(_SPLICE_GC_KEY, self.accept_gc.isChecked())
        QSettings().setValue(_SPLICE_AT_KEY, self.accept_at.isChecked())
        self.editor.apply_canonical_sites()
        self._update_legend()
        self.editor.refresh()

    def _apply_fix(self, item: QListWidgetItem) -> None:
        fix = item.data(Qt.ItemDataRole.UserRole + 1)
        track = self.editor.track()
        if fix is None or track is None or track.primary() is None:
            return
        tid = track.primary()[1].id
        fetch = self.editor._fetch()
        if fix.kind == "move":
            self.editor.run(lambda: track.doc.set_intron(
                tid, fix.k, fix.start, fix.end, "Intron from reads", fetch=fetch), track)
        else:
            new = self.editor.run(lambda: track.doc.add_isoform_with_intron(
                tid, fix.start, fix.end, fetch=fetch), track)
            self.editor._select(track, new)

    def show_state(self, track, fetch, support) -> None:
        self._filling = True
        try:
            self._fill(track, fetch, support)
        finally:
            self._filling = False

    def _fill(self, track, fetch, support) -> None:
        got = track.primary() if track is not None else None
        self.undo.setEnabled(bool(track and track.doc.can_undo()))
        self.redo.setEnabled(bool(track and track.doc.can_redo()))
        self.save.setEnabled(bool(track and track.doc.unsaved))
        self.copy.setEnabled(got is not None)
        if track is not None:
            n = track.doc.unsaved
            self.status.setText(f"{n} change{'' if n == 1 else 's'} not in the file yet"
                                if n else f"Saved in {track.path.name}")
        self.issues.clear()
        self.exons.setRowCount(0)
        self.history.clear()
        self.fixes.clear()
        self.evidence.clear()
        if track is not None:
            if self.tabs.currentIndex() == 1:
                self.annotations.fill()
            else:
                self.annotations.stale = True
        if got is not None:
            for k, edit in reversed(track.doc.gene_history(got[0].id)):
                item = QListWidgetItem(f"{edit.time[11:16] or '—'}  {edit.label}")
                item.setToolTip(edit.time)
                item.setData(Qt.ItemDataRole.UserRole, k)
                self.history.addItem(item)
        for w in (self.history_label, self.history, self.revert):
            w.setVisible(bool(self.history.count()))
        for w in (self.exons, self.approve, self.review, self.copy, self.evidence):
            w.setVisible(got is not None)
        gsel = track.doc.genes.get(track.genes_sel[0]) \
            if got is None and track is not None and track.genes_sel else None
        if gsel is not None:
            self.issues.hide()
            self.fixes.hide()
            self.approve.setEnabled(False)
            self.review.setEnabled(False)
            self.title.setText(f"<b>{gsel.name}</b> (gene)")
            n = len(gsel.transcripts)
            self.sub.setText(f"{gsel.seqid}:{gsel.start + 1:,}–{gsel.end:,} ({gsel.strand}) · "
                             f"{gsel.kind} · {n} transcript{'' if n == 1 else 's'}: "
                             + ", ".join(x.name for x in gsel.transcripts))
            for k, edit in reversed(track.doc.gene_history(gsel.id)):
                item = QListWidgetItem(f"{edit.time[11:16] or '—'}  {edit.label}")
                item.setData(Qt.ItemDataRole.UserRole, k)
                self.history.addItem(item)
            for w in (self.history_label, self.history, self.revert):
                w.setVisible(bool(self.history.count()))
            return
        if got is None:
            self.title.setText("Click a transcript on the editing track")
            self.sub.setText("Alt+drag an exon edge to move it. Right-click for the rest.")
            self.issues.hide()
            self.fixes.hide()
            self.approve.setEnabled(False)
            self.review.setEnabled(False)
            return
        self.approve.setEnabled(True)
        self.review.setEnabled(True)
        g, t = got
        tag = f" · {t.tag}" if t.tag else ""
        n = sum(e - s for s, e in t.cds)
        self.sub.setText(f"{g.name} · {g.seqid}:{t.start + 1:,}–{t.end:,} ({t.strand}) · "
                         f"{len(t.exons)} exon{'' if len(t.exons) == 1 else 's'} · "
                         + (f"CDS {n:,} bp" if t.cds else "no CDS") + tag)
        others = [x for x in g.transcripts if x.id != t.id]
        span = (t.start, t.end)
        edges = self.editor.canvas.evidence_edges(*span, strand=t.strand)
        ev = gm.review(t, others, support, edges)
        self.evidence.setText(ev.text())
        for fix in ev.suggestions:
            item = QListWidgetItem(fix.text)
            item.setData(Qt.ItemDataRole.UserRole, fix.start)
            item.setData(Qt.ItemDataRole.UserRole + 1, fix)
            self.fixes.addItem(item)
        self.fixes.setVisible(bool(ev.suggestions))
        want = allowed_canonical_sites()
        found = gm.check_transcript(t, fetch, support, allowed=want)
        self.issues.setVisible(bool(found))
        for issue in found:
            item = QListWidgetItem(issue.text)
            item.setData(Qt.ItemDataRole.UserRole, issue.pos)
            self.issues.addItem(item)
        # track name is red on any failing check; mirror that in the panel title
        self.title.setText(
            f"<b style='color:#d6452f'>{t.name}</b>" if found else f"<b>{t.name}</b>")
        sites = ({(x.start, x.end): x for x in gm.splice_sites(t, fetch, allowed=want)}
                 if fetch else {})
        parts = t.parts()
        self.exons.setRowCount(len(parts))
        for r, (s, e) in enumerate(parts):
            intron = None
            if r + 1 < len(parts):
                nxt = parts[r + 1]
                intron = (nxt[1], s) if t.strand == "-" else (e, nxt[0])
            text = ""
            if intron is not None:
                site = sites.get(intron)
                text = f"{site.donor}–{site.acceptor}" if site else f"{intron[1] - intron[0]:,}"
                if support is not None:
                    text += f" · {support.get(intron, 0):,}"
            for c, value in enumerate((f"{s + 1}", f"{e}", f"{e - s:,}", text)):
                item = QTableWidgetItem(value)
                if c >= 2:
                    item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                self.exons.setItem(r, c, item)
        if track.exon is not None:
            self.exons.selectRow(self._row_of(t, track.exon))

    @staticmethod
    def _row_of(t, index: int) -> int:
        """Rows run 5'→3'; exon indices along the genome."""
        return len(t.exons) - 1 - index if t.strand == "-" else index

    def _revert(self) -> None:
        item = self.history.currentItem()
        track = self.editor.track()
        if item is None or track is None:
            return
        if track.genes_sel:
            gene = track.genes_sel[0]
        elif track.primary() is not None:
            gene = track.primary()[0].id
        else:
            return
        k = item.data(Qt.ItemDataRole.UserRole)
        self.editor.run(lambda: track.doc.revert_gene(gene, k), track)

    def _go_to_issue(self, item: QListWidgetItem) -> None:
        pos = item.data(Qt.ItemDataRole.UserRole)
        if pos is not None:
            self.editor.canvas.show_base(int(pos))

    def _exon_typed(self, row: int, col: int) -> None:
        if self._filling or col > 1:
            return
        track = self.editor.track()
        if track is None or track.primary() is None:
            return
        _g, t = track.primary()
        text = self.exons.item(row, col).text().replace(",", "").strip()
        index = self._row_of(t, row)
        try:
            value = int(text)
        except ValueError:
            self.editor.refresh()
            return
        model = self.editor.canvas.model
        if model is not None and value > model.length:
            self.editor.refresh()
            return
        side = "start" if col == 0 else "end"
        fetch = self.editor._fetch()
        self.editor.run(lambda: track.doc.set_exon_edge(
            t.id, index, side, value - 1 if side == "start" else value,
            fetch=fetch), track)

    def _exon_picked(self) -> None:
        if self._filling:
            return
        track = self.editor.track()
        rows = self.exons.selectionModel().selectedRows()
        if track is None or track.primary() is None or not rows:
            return
        track.exon = self._row_of(track.primary()[1], rows[0].row())
        self.editor.canvas.viewport().update()


_ISO_SKIP_KEY = "genes/isoform_reads_left_out"   # mapping files unticked in "Reads from"
_SPLICE_GC_KEY = "gene_editor/accept_gc_ag"
_SPLICE_AT_KEY = "gene_editor/accept_at_ac"


def allowed_canonical_sites() -> frozenset:
    """GT–AG plus any optional pairs ticked in the Gene editor."""
    s = QSettings()
    return gm.resolve_canonical_sites(
        accept_gc_ag=bool(s.value(_SPLICE_GC_KEY, False, type=bool)),
        accept_at_ac=bool(s.value(_SPLICE_AT_KEY, False, type=bool)))


class IsoformDialog(QDialog):
    """Whole isoforms assembled from the reads (no existing transcript to start from).
    The mapping tracks to read them from are chosen at the top (the list is worked out
    again on a change). Hovering a row lights its isoform up on the track; a click ticks
    it (again: unticks); the ticked ones are drawn in the normal colours and added."""

    hovered = Signal(object)        # row index, or None
    ticked = Signal(object)         # set of ticked row indexes
    refound = Signal(object)        # the new list, after the tracks changed

    def __init__(self, gene, found, parent=None, sources=(), compute=None,
                 chosen=None) -> None:
        super().__init__(parent)
        self.gene = gene
        self.compute = compute
        name = getattr(gene, "name", None) or gene.id
        self.setWindowTitle(f"Isoforms of {name} from the reads")
        box = QVBoxLayout(self)
        self.sources: list = []
        src_box = QVBoxLayout()
        src_box.setSpacing(0)
        src_list = QVBoxLayout()
        src_list.setSpacing(0)               # the track names close together
        src_list.setContentsMargins(0, 0, 0, 0)
        if len(sources) > 1:
            # one line per mapping track; a long file name is cut in the middle, so the
            # window keeps its width (at the bottom, over the buttons)
            src_box.addWidget(QLabel("Reads from:", self))
            for x in sources:
                name = self.fontMetrics().elidedText(x.name, Qt.TextElideMode.ElideMiddle,
                                                     640)
                b = QCheckBox(name, self)
                b.setChecked(chosen is None or x in chosen)
                b.setToolTip(str(getattr(x, "path", x.name)))
                b.toggled.connect(lambda _on: self._recompute())
                src_list.addWidget(b)
                self.sources.append((b, x))
        self.empty = QLabel("", self)
        box.addWidget(self.empty)
        self.table = QTableWidget(0, 6, self)
        self.table.setHorizontalHeaderLabels(["Add", "Type", "Event", "Reads", "%",
                                              "Exons"])
        self.table.horizontalHeaderItem(3).setToolTip(
            "Reads behind the event: those splicing its junction; for intron retention, "
            "the mean read depth through the intron")
        self.table.horizontalHeaderItem(4).setToolTip(
            "Its share: for a splice, its reads out of all reads spliced at the same "
            "donor or acceptor; for intron retention, the depth through the intron out "
            "of that depth plus the reads splicing it out")
        self.table.horizontalHeaderItem(5).setToolTip(
            "Exons of the whole predicted isoform")
        self.table.verticalHeader().setVisible(False)
        # no cell or row lights up blue: a row's state is its tick, and the track
        self.table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setMouseTracking(True)
        self.table.cellEntered.connect(lambda r, _c: self._hover(r))
        self.table.viewport().installEventFilter(self)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(0, QHeaderView.ResizeMode.Fixed)
        self.table.setColumnWidth(0, 44)
        self.rh = self.table.fontMetrics().height() + 6
        self.table.verticalHeader().setDefaultSectionSize(self.rh)
        # a click on a row ticks it, a second click unticks it
        self.table.cellClicked.connect(self._toggle)
        box.addWidget(self.table, 1)
        if self.sources:
            # many mapping tracks: their list scrolls, the window stays a sane height
            from PySide6.QtWidgets import QFrame, QScrollArea

            inner = QWidget(self)
            inner.setLayout(src_list)
            area = QScrollArea(self)
            area.setWidget(inner)
            area.setWidgetResizable(True)
            area.setFrameShape(QFrame.Shape.NoFrame)
            area.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            row_h = self.sources[0][0].sizeHint().height()
            area.setMaximumHeight(row_h * min(4, len(self.sources)) + 4)
            area.setMinimumHeight(row_h * min(4, len(self.sources)) + 4)
            src_box.addWidget(area)
        box.addLayout(src_box)
        buttons = QDialogButtonBox(self)
        buttons.addButton("Add isoform", QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        box.addWidget(buttons)
        self._fill(found)
        extra = (24 + 22 * min(4, len(self.sources))) if self.sources else 0
        # at most this tall: the table scrolls (a vertical scroll bar) beyond it
        self.resize(760, min(460, 130 + extra + self.rh * max(1, len(found))))
        self.table.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)

    def _fill(self, found) -> None:
        self.found = list(found)
        self.ticks: list = []
        self._row = None
        self.table.setRowCount(0)
        self.table.setRowCount(len(self.found))
        for r, cand in enumerate(self.found):
            # the tick box in the middle of its column (a cell widget, so it centres)
            holder = QWidget(self)
            lay = QHBoxLayout(holder)
            lay.setContentsMargins(0, 0, 0, 0)
            lay.setAlignment(Qt.AlignmentFlag.AlignCenter)
            tick = QCheckBox(holder)
            tick.setFocusPolicy(Qt.FocusPolicy.NoFocus)
            lay.addWidget(tick)
            self.ticks.append(tick)
            # ticked to start with: a junction many reads splice; intron retention never
            # (the depth counts reads of both strands, an antisense gene's too)
            tick.setChecked((cand.junction is not None or cand.kind == "read-based")
                            and cand.reads >= 5 and cand.share >= 0.2)
            tick.toggled.connect(lambda _on: self.ticked.emit(self.ticked_rows()))
            self.table.setCellWidget(r, 0, holder)
            detail = cand.text.split(": ", 1)[1] if ": " in cand.text else ""
            self.table.setItem(r, 1, QTableWidgetItem(cand.kind))
            event = QTableWidgetItem(detail)
            # which exon: numbered 5' to 3' along the transcript the event changes
            where = (f"junction {cand.junction[0] + 1:,}–{cand.junction[1]:,}"
                     if cand.junction else "")
            event.setToolTip(
                (f"{detail} — exons numbered 5'→3' in {cand.based_on}" if cand.based_on
                 else f"{detail} — built from the reads alone")
                + (f"\n{where}" if where else ""))
            self.table.setItem(r, 2, event)
            self.table.setItem(r, 3, QTableWidgetItem(f"{cand.reads:,}"))
            self.table.setItem(r, 4, QTableWidgetItem(f"{cand.share * 100:.0f}%"))
            self.table.setItem(r, 5, QTableWidgetItem(str(len(gm.merge_intervals(cand.exons)))))
            self.table.setRowHeight(r, self.rh)
        if self.sources and not self.chosen_sources():
            text = "Choose at least one mapping track."
        elif not self.found:
            text = "No other isoform in these reads."
        else:
            text = ""
        self.empty.setText(text)
        self.empty.setVisible(bool(text))

    def chosen_sources(self) -> list:
        return [x for b, x in self.sources if b.isChecked()]

    def _recompute(self) -> None:
        if self.compute is None:
            return
        QGuiApplication.setOverrideCursor(Qt.CursorShape.BusyCursor)
        try:
            found = self.compute(self.chosen_sources())
        finally:
            QGuiApplication.restoreOverrideCursor()
        self._fill(found)
        self.refound.emit(self.found)

    def eventFilter(self, obj, event) -> bool:
        from PySide6.QtCore import QEvent

        if obj is self.table.viewport() and event.type() == QEvent.Type.Leave:
            self._hover(None)
        return False

    HOVER = QColor("#cfe2fa")        # the row under the mouse: a blue background

    def _hover(self, row) -> None:
        if row != self._row:
            for r, on in ((self._row, False), (row, True)):
                if r is None or not 0 <= r < len(self.found):
                    continue
                for col in range(1, 6):
                    item = self.table.item(r, col)
                    if item is not None:
                        item.setBackground(self.HOVER if on else QBrush())
                holder = self.table.cellWidget(r, 0)
                if holder is not None:
                    holder.setStyleSheet("background: #cfe2fa;" if on else "")
            self._row = row
            self.hovered.emit(row)

    def _toggle(self, row: int, col: int, shift: bool | None = None) -> None:
        """A click ticks a row (again: unticks it); Shift-click sets every row from the
        last one clicked to this one the same way."""
        if col == 0:                        # the box itself toggles by itself
            return
        if shift is None:
            shift = bool(QGuiApplication.keyboardModifiers() & Qt.KeyboardModifier.ShiftModifier)
        on = not self.ticks[row].isChecked()
        last = getattr(self, "_last_click", None)
        rows = [row]
        if shift and last is not None and 0 <= last < len(self.ticks):
            lo, hi = sorted((last, row))
            rows = list(range(lo, hi + 1))
        for r in rows:
            self.ticks[r].setChecked(on)
        self._last_click = row

    def ticked_rows(self) -> set:
        return {r for r, b in enumerate(self.ticks) if b.isChecked()}

    def chosen(self) -> list:
        return [c for r, c in enumerate(self.found) if self.ticks[r].isChecked()]


class GeneEditor(QObject):
    def __init__(self, owner) -> None:
        super().__init__(owner)
        self.owner = owner
        self.canvas = owner.canvas
        self.panel = GenePanel(self)
        self.section = None
        self.actions: dict[str, QAction] = {}
        self._make_actions()
        self.apply_canonical_sites()
        self.canvas.geneSelectionChanged.connect(self.refresh)
        from genomeflow.widgets.team_ui import TeamMenu

        self.team = TeamMenu(self)
        self.canvas.geneEdgeMoved.connect(self._edge_moved)

    def attach_team(self, section) -> None:
        """The Team buttons in their own rail section, shown with an editing track."""
        from genomeflow.widgets.team_ui import TeamPanel

        self.team_section = section
        self.team_panel = TeamPanel(self.team)
        section.content.addWidget(self.team_panel)

    def attach(self, section) -> None:
        """Show the editor in a section of the navigator rail. It takes the rail's width
        and never asks for more (the tables scroll instead)."""
        from PySide6.QtWidgets import QSizePolicy

        self.section = section
        ignored = QSizePolicy.Policy.Ignored
        for w in (self.panel, self.panel.tabs, self.panel.exons, self.panel.issues,
                  self.panel.fixes, self.panel.history, self.panel.annotations,
                  self.panel.annotations.table, self.panel.title, self.panel.sub,
                  self.panel.evidence, self.panel.status):
            w.setSizePolicy(ignored, w.sizePolicy().verticalPolicy())
            w.setMinimumWidth(0)
        for b in (self.panel.approve, self.panel.review, self.panel.undo, self.panel.redo,
                  self.panel.save, self.panel.revert):
            b.setMinimumWidth(0)
            b.setSizePolicy(ignored, b.sizePolicy().verticalPolicy())
        section.content.addWidget(self.panel)

    # state ------------------------------------------------------------------

    def tracks(self) -> list:
        return [t for t in self.canvas.tracks if _is_editable(t)]

    def track(self):
        """The curated track the commands go to: the one with a selection, else the first."""
        tracks = self.tracks()
        return next((t for t in tracks if t.selected or t.genes_sel),
                    tracks[0] if tracks else None)

    def _fetch(self):
        return self.owner._reference_fetcher()

    def apply_canonical_sites(self) -> None:
        """Push the Gene editor's allowed splice pairs onto the canvas and clear
        cached site / flag checks so green / red marks update."""
        want = allowed_canonical_sites()
        self.canvas.canonical_sites = want
        for t in self.tracks():
            t.__dict__.pop("_site_cache", None)
            t.__dict__.pop("_flag_cache", None)
        self.canvas._tracks_changed()

    def _here(self) -> int | None:
        """Where a command acts: the right-click, the marked region, or the view's middle."""
        c = self.canvas
        if getattr(c, "track_menu_bp", None) is not None:
            return c.track_menu_bp
        if c.region_sel is not None:
            return c.region_sel[0]
        span = c.visible_span() if c.model is not None else None
        return (span[0] + span[1]) // 2 if span else None

    def refresh(self) -> None:
        track = self.track()
        if self.section is not None:
            self.section.holder.setVisible(track is not None)
        team_section = getattr(self, "team_section", None)
        if team_section is not None:
            # always there in the genome browser: Join a team needs no editing track yet
            team_section.holder.setVisible(True)
            if team_section.body.isVisible():
                self.team_panel.refresh()
        support = None
        got = track.primary() if track is not None else None
        if got is not None and self.canvas.model is not None:
            support = self.canvas.read_introns(got[1].start, got[1].end,
                                              strand=got[1].strand)
        self.panel.show_state(track, self._fetch(), support)
        self._update_actions()

    def run(self, change, track=None):
        """Do an edit; a refused one is explained and changes nothing."""
        track = track or self.track()
        try:
            result = change()
        except gm.EditError as exc:
            QMessageBox.information(self.owner, "Gene editor", str(exc))
            self.refresh()
            return None
        track.sync()
        self.canvas.gene_track_changed(track)
        self.refresh()
        return result

    def run_quiet(self, change, track):
        """Like ``run``, but a refused edit is raised, not shown (the caller tries
        another way)."""
        result = change()
        track.sync()
        self.canvas.gene_track_changed(track)
        self.refresh()
        return result

    def _edge_moved(self, i: int, tid: str, index: int, side: str, pos: int) -> None:
        t = self.canvas.tracks[i]
        fetch = self._fetch()
        self.run(lambda: t.doc.set_exon_edge(tid, index, side, pos, fetch=fetch), t)

    # starting and saving ------------------------------------------------------

    def start_editing(self, i: int) -> None:
        """Edit gene models: a working copy of the annotation opens as a new track, and
        the annotation stays as it is, to compare with."""
        target = self._working_copy(self.canvas.tracks[i].path)
        if target is not None:
            self.owner._load_tracks([target], [{"editable": True}])

    def add_files(self, paths: list[Path]) -> None:
        """Files the user adds. A gene annotation can also open for editing: the normal
        track and, under it, the one to edit. Paths already present as a main track
        (not only as a splice-junction overlay) are skipped with a warning."""
        fresh, dup = self.owner._partition_new_tracks(list(paths))
        if dup:
            self.owner._warn_tracks_already_added(dup)
        if not fresh:
            return
        settings: list[dict] = []
        out: list[Path] = []
        for p in fresh:
            out.append(p)
            settings.append({})
            if gm.has_gene_models(p) and self.ask_mode(p):
                target = self._working_copy(p)
                if target is not None:
                    out.append(target)
                    settings.append({"editable": True})
        self.owner._load_tracks(out, settings)

    def ask_mode(self, path: Path) -> bool:
        box = QMessageBox(self.owner)
        box.setWindowTitle("Load annotation")
        box.setText(f"Also open {path.name} for editing its gene models?")
        box.setInformativeText("The file stays as it is: edits go to a copy, "
                               f"{gm.curated_path(path).name}.")
        yes = box.addButton("View and edit", QMessageBox.ButtonRole.AcceptRole)
        box.addButton("View only", QMessageBox.ButtonRole.RejectRole)
        box.exec()
        return box.clickedButton() is yes

    def _working_copy(self, source: Path) -> Path | None:
        target = gm.curated_path(source)
        if any(t.path == target for t in self.tracks()):
            return None
        try:
            try:
                gm.start_curation(source, target)
            except OSError:
                name, _f = QFileDialog.getSaveFileName(
                    self.owner, "Where to keep the curated annotation", target.name,
                    "GFF3 (*.gff3)")
                if not name:
                    return None
                target = Path(name)
                gm.start_curation(source, target)
        except (gt.TrackError, OSError) as exc:
            QMessageBox.warning(self.owner, "Gene editor", str(exc))
            return None
        return target

    def save_track(self, t) -> None:
        if not _is_editable(t) or not t.doc.unsaved:
            return
        try:
            t.doc.save()
            self.owner.fileWritten.emit(t.path)
        except OSError as exc:
            QMessageBox.warning(self.owner, "Gene editor",
                                f"Could not write {t.path.name}: {exc}\n\nThe edits are "
                                f"kept in {t.path.name}{gm.JOURNAL_SUFFIX}.")

    def save_all(self, tell: bool = False) -> None:
        for t in self.tracks():
            self.save_track(t)
        if tell:
            self.refresh()

    def save_as(self) -> None:
        t = self.track()
        if t is None:
            return
        name, _f = QFileDialog.getSaveFileName(self.owner, "Export curated annotation",
                                               str(t.path), "GFF3 (*.gff3)")
        if name:
            try:
                t.doc.save(Path(name))
            except OSError as exc:
                QMessageBox.warning(self.owner, "Gene editor", str(exc))

    def undo(self) -> None:
        t = self._track_with(lambda d: d.can_undo())
        if t is not None:
            self.run(t.doc.undo, t)

    def redo(self) -> None:
        t = self._track_with(lambda d: d.can_redo())
        if t is not None:
            self.run(t.doc.redo, t)

    def _track_with(self, test):
        t = self.track()
        if t is not None and test(t.doc):
            return t
        return next((x for x in self.tracks() if test(x.doc)), None)

    # commands -----------------------------------------------------------------

    def _selected(self):
        """(track, gene, transcript), or None after saying what is needed."""
        t = self.track()
        got = t.primary() if t is not None else None
        if got is None:
            QMessageBox.information(self.owner, "Gene editor",
                                    "Click a transcript on the editing track first.")
            return None
        return t, got[0], got[1]

    def _ask_range(self, title: str, around: int | None) -> tuple[int, int] | None:
        """The marked region, or a range typed in (1-based, as shown)."""
        c = self.canvas
        if c.region_sel is not None and c.region_sel[1] - c.region_sel[0] > 1:
            return c.region_sel
        bp = around if around is not None else 0
        text, ok = QInputDialog.getText(
            self.owner, title, "Start-end (or mark a region on the ruler first):",
            text=f"{bp + 1}-{bp + 100}")
        if not ok:
            return None
        try:
            a, b = (int(x.replace(",", "")) for x in text.replace("–", "-").split("-"))
        except ValueError:
            QMessageBox.information(self.owner, title, "Write it as start-end.")
            return None
        length = c.model.length if c.model is not None else max(a, b)
        return max(0, min(a, b) - 1), min(length, max(a, b))

    def _exon_index(self, t, tr) -> int | None:
        bp = getattr(self.canvas, "track_menu_bp", None)
        if bp is not None:
            hit = next((k for k, (s, e) in enumerate(tr.exons) if s <= bp < e), None)
            if hit is not None:
                return hit
        return t.exon

    def new_gene(self) -> None:
        t, m = self.track(), self.canvas.model
        if t is None or m is None:
            return
        c = self.canvas
        if c.region_sel is not None and c.region_sel[1] - c.region_sel[0] > 1:
            span = c.region_sel                       # a marked region: exactly that
        else:
            # no dialog: a gene of NEW_GENE_BP centred where the mouse is, to be shaped
            # by dragging (rename it from the menu)
            bp = self._here()
            if bp is None:
                return
            half = NEW_GENE_BP // 2
            a = max(0, bp - half)
            span = (a, min(m.length, a + NEW_GENE_BP))
        fetch = self._fetch()
        tid = self.run(lambda: t.doc.new_gene(t.seqid_for(m.ref_id), ".", [span],
                                              fetch=fetch), t)
        self._select(t, tid)

    def new_transcript(self) -> None:
        got = self._gene_target()
        if got is None:
            return
        t, g = got
        c = self.canvas
        if c.region_sel is not None and c.region_sel[1] - c.region_sel[0] > 1:
            span = c.region_sel                 # a marked region: exactly that
        else:
            span = (g.start, g.end)             # no dialog: the gene's whole span
        fetch = self._fetch()
        tid = self.run(lambda: t.doc.add_transcript(g.id, g.strand, [span],
                                                    label="New transcript", fetch=fetch), t)
        self._select(t, tid)

    def _gene_target(self):
        """(track, gene) the gene commands act on: a gene picked by its bar, or the gene
        of the selected transcript. None after saying what is needed."""
        t = self.track()
        if t is not None and t.genes_sel:
            g = t.doc.genes.get(t.genes_sel[0])
            if g is not None:
                return t, g
        got = t.primary() if t is not None else None
        if got is None:
            QMessageBox.information(self.owner, "Gene editor",
                                    "Click a gene or a transcript on the editing track first.")
            return None
        return t, got[0]

    def duplicate_gene(self) -> None:
        got = self._gene_target()
        if got is not None:
            t, g = got
            self._select(t, self.run(lambda: t.doc.duplicate_gene(g.id), t))

    def assemble_isoforms(self) -> None:
        """Whole isoforms of the gene from the reads alone (no transcript to start
        from): the paths of a splice graph of the expressed stretches and the well
        supported junctions; the curator ticks the ones to add."""
        got = self._gene_target()
        if got is None:
            return
        t, g = got
        c = self.canvas

        def make(chosen) -> list:
            junctions = c.read_introns(g.start, g.end, only=chosen, strand=g.strand) or {}
            cov = c.depth_profile(g.start, g.end, only=chosen)
            if cov is None:
                return []
            return gm.assemble_isoforms(g, junctions, cov, g.start)

        self._isoform_window(t, g, g, make)

    def _isoform_window(self, t, g, named, make) -> None:
        """The review window for isoforms assembled from reads for gene ``g``
        (``make(tracks)`` lists them), with the previews on the track."""
        c = self.canvas
        sources = [x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT
                   and not x.settings.get("hidden") and x.reads_visible(g.start, g.end)]
        if not sources:
            QMessageBox.information(
                self.owner, "Assemble isoforms",
                "No reads are shown over this gene: load a BAM / CRAM track and zoom in "
                "until its reads show, then try again.")
            return
        fetch = self._fetch()

        def compute(chosen) -> list:
            """The isoforms the reads of the ``chosen`` mapping tracks point to."""
            if not chosen:
                return []
            found = make(chosen)
            if fetch is not None:              # the CDS each would get, shown on the track
                for cand in found:
                    best = gm.best_orf(gm.merge_intervals(cand.exons), cand.strand, fetch)
                    cand.cds = best[1] if best is not None else []
            return found

        # the mapping tracks ticked last time (by file); none of them here: all
        left_out = set(QSettings().value(_ISO_SKIP_KEY, []) or [])
        chosen = [x for x in sources if str(x.path) not in left_out] or sources
        found = compute(chosen)
        if not found and len(sources) == 1:
            QMessageBox.information(self.owner, "Assemble isoforms",
                                    f"The reads show no isoform of {named.name}.")
            return
        dialog = IsoformDialog(named, found, self.owner, sources=sources, compute=compute,
                               chosen=chosen)

        def show(found) -> None:
            c.set_isoform_preview(t, g.id, found)
            c.set_isoform_ticked(t, dialog.ticked_rows())

        show(found)
        dialog.refound.connect(show)
        dialog.hovered.connect(lambda row: c.set_isoform_current(t, row))
        dialog.ticked.connect(lambda rows: c.set_isoform_ticked(t, rows))
        try:
            ok = dialog.exec() == QDialog.DialogCode.Accepted
        finally:
            c.set_isoform_preview(None)
            if dialog.sources:                 # remembered for the next assembly
                kept = dialog.chosen_sources()
                skip = (left_out - {str(x.path) for x in sources}) | {
                    str(x.path) for x in sources if x not in kept}
                QSettings().setValue(_ISO_SKIP_KEY, sorted(skip))
        if not ok:
            return
        fetch = self._fetch()
        last = None
        for cand in dialog.chosen():
            note = f"Isoform from reads - {cand.kind} ({cand.reads:,} reads)"
            last = self.run(lambda cand=cand, note=note: t.doc.add_transcript(
                g.id, cand.strand, cand.exons, label="Isoform from reads", fetch=fetch,
                attrs={"Note": note}), t) or last
        self._select(t, last)

    def copy_transcript(self) -> None:
        got = self._selected()
        if got is not None:
            t, _g, tr = got
            self._select(t, self.run(lambda: t.doc.copy_transcript(tr.id), t))

    def _select(self, t, tid) -> None:
        if tid:
            t.select(tid)
            self.reveal(t, tid)
            self.canvas.viewport().update()
            self.refresh()

    def reveal(self, t, tid: str) -> None:
        """A new transcript can land in a row below the track's height (a new isoform
        gets a row of its own): then the track opens to show every row here."""
        c = self.canvas
        if c.model is None or t not in c.tracks:
            return
        row = next((r for it, r in t.fetch(c.model.ref_id, 0, c.model.length)
                    if it.info.get("_tid") == tid), None)
        if row is not None and row >= c._shown_rows(t):
            c.expand_here(c.tracks.index(t))

    def rename_transcript(self) -> None:
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        name, ok = QInputDialog.getText(self.owner, "Rename transcript", "Transcript ID:",
                                        text=tr.id)
        if not ok or not name.strip() or name.strip() == tr.id:
            return

        def change() -> None:
            t.doc.rename_transcript(tr.id, name)
            t.selected[0] = gm.clean_id(name)

        self.run(change, t)

    def rename_gene(self) -> None:
        got = self._gene_target()
        if got is None:
            return
        t, g = got
        name, ok = QInputDialog.getText(self.owner, "Rename gene", "Gene ID:", text=g.id)
        if ok and name.strip() and name.strip() != g.id:
            def change() -> None:
                t.doc.rename_gene(g.id, name)
                if t.genes_sel:
                    t.genes_sel = [gm.clean_id(name)]

            self.run(change, t)

    def edit_attributes(self) -> None:
        """The Information editor (for a gene picked by its bar: with its first
        transcript)."""
        t = self.track()
        if t is not None and t.genes_sel and t.genes_sel[0] in t.doc.genes:
            g = t.doc.genes[t.genes_sel[0]]
            tr = g.transcripts[0]
        else:
            got = self._selected()
            if got is None:
                return
            t, g, tr = got
        dialog = InfoDialog(g, tr, self.owner)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            gene, tx = dialog.values()
            self.run(lambda: t.doc.set_info(tr.id, gene, tx), t)

    def set_type(self, label: str) -> None:
        got = self._gene_target()
        if got is not None:
            t, g = got
            self.run(lambda: t.doc.set_type(g.id, label), t)

    def match_exon(self, item, which: str) -> None:
        """Apollo's edge matching: the selected exon takes the 5' end, the 3' end or both
        ends of the evidence exon under the right-click."""
        got = self._selected()
        bp = getattr(self.canvas, "track_menu_bp", None)
        if got is None or bp is None:
            return
        t, _g, tr = got
        block = next(((s, e) for s, e, *_q in item.ref_blocks if s <= bp < e), None)
        if block is None or t.exon is None:
            return
        s, e = tr.exons[t.exon]
        five_is_start = tr.strand != "-"
        if which == "both":
            s, e = block
        elif (which == "5") == five_is_start:
            s = block[0]
        else:
            e = block[1]
        fetch = self._fetch()
        self.run(lambda: t.doc.set_exon(
            tr.id, t.exon, s, e, "Match exon to evidence", fetch=fetch), t)

    def approve_and_next(self) -> None:
        """The quick review loop: mark Approved, move on to the next transcript."""
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        self.run(lambda: t.doc.set_tag(tr.id, "Approved"), t)
        self.jump_transcript(1)

    def restore_original(self, gene_id: str) -> None:
        t = self.track()
        if t is not None:
            self.run(lambda: t.doc.restore_original(gene_id), t)

    def go_to_transcript(self, tid: str) -> None:
        t = self.track()
        if t is None or tid not in t.doc.tx_gene:
            return
        g, tr = t.doc.find(tid)
        c = self.canvas
        if c.model is None or t.seqid_for(c.model.ref_id) != g.seqid:
            self.owner._goto.setText(f"{g.seqid}:{tr.start + 1}-{tr.end}")
            self.owner._go_to()
        pad = max(200, int((tr.end - tr.start) * VIEW_PAD))
        c.show_range(max(0, tr.start - pad), tr.end + pad)
        t.select(tid)
        c.viewport().update()
        self.refresh()

    def jump_edge(self, step: int) -> None:
        """[ and ]: the view centres on the next exon edge of the selected transcript."""
        t = self.track()
        got = t.primary() if t is not None else None
        span = self.canvas.visible_span()
        if got is None or span is None:
            return
        mid = (span[0] + span[1]) // 2
        edges = sorted({x for s, e in got[1].exons for x in (s, e)})
        nxt = [x for x in edges if x > mid + 1] if step > 0 else \
            [x for x in edges if x < mid - 1]
        if nxt:
            self.canvas.show_base(nxt[0] if step > 0 else nxt[-1])

    def jump_transcript(self, step: int) -> None:
        """{ and }: the next transcript along the sequence."""
        t, m = self.track(), self.canvas.model
        if t is None or m is None:
            return
        txs = sorted(((x.start, x.id) for g in t.doc.genes_on(t.seqid_for(m.ref_id))
                      for x in g.transcripts))
        got = t.primary()
        here = (got[1].start, got[1].id) if got else (self._anchor(t), "")
        later = [x for x in txs if x > here] if step > 0 else [x for x in txs if x < here]
        if later:
            self.go_to_transcript((later[0] if step > 0 else later[-1])[1])

    def set_tag(self, tag: str | None = None) -> None:
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        if tag is None:
            tag, ok = QInputDialog.getText(self.owner, "Tag", "Tag:", text=tr.tag)
            if not ok:
                return
        self.run(lambda: t.doc.set_tag(tr.id, tag.strip()), t)

    def delete_transcript(self) -> None:
        """Delete the selected transcript, or all of them when several are selected."""
        got = self._selected()
        if got is not None:
            t, _g, tr = got
            tids = [x for x in t.selected if x in t.doc.tx_gene] or [tr.id]
            self.run(lambda: t.doc.delete_transcripts(tids), t)

    def delete_gene(self) -> None:
        """Delete the gene, or every selected gene."""
        got = self._gene_target()
        if got is not None:
            t, g = got
            ids = [x for x in t.genes_sel if x in t.doc.genes] or [g.id]
            self.run(lambda: t.doc.delete_genes(ids), t)

    def flip_strand(self) -> None:
        got = self._selected()
        if got is not None:
            t, _g, tr = got
            fetch = self._fetch()
            self.run(lambda: t.doc.flip_strand(tr.id, fetch=fetch), t)

    def add_exon(self) -> None:
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        c = self.canvas
        if c.region_sel is not None and c.region_sel[1] - c.region_sel[0] > 1:
            span = c.region_sel                  # a marked region: exactly that
        else:
            bp = self._here()
            if bp is None:
                return
            if any(s <= bp < e for s, e in tr.exons):
                QMessageBox.information(self.owner, "Gene editor",
                                        "There is an exon here already. Right-click in an "
                                        "intron or outside the transcript.")
                return
            # a short exon at the mouse, kept clear of its neighbours; its edges are
            # then dragged into place
            half = max(5, int(EXON_PX / 2 / max(c.ppb, 1e-9)))
            lo = max([e + 1 for _s, e in tr.exons if e <= bp] + [0])
            hi = min([s - 1 for s, _e in tr.exons if s > bp]
                     + [c.model.length if c.model is not None else bp + half])
            span = (max(lo, bp - half), min(hi, bp + half))
            if span[1] <= span[0]:
                QMessageBox.information(self.owner, "Gene editor",
                                        "No room for an exon here.")
                return
        fetch = self._fetch()
        self.run(lambda: t.doc.add_exon(tr.id, *span, fetch=fetch), t)
        t.exon = next((k for k, (s, e) in enumerate(t.doc.find(tr.id)[1].exons)
                       if s <= span[0] < e), None)
        c.viewport().update()

    def delete_exon(self) -> None:
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        k = self._exon_index(t, tr)
        if k is None:
            QMessageBox.information(self.owner, "Gene editor", "Click an exon first.")
            return
        fetch = self._fetch()
        self.run(lambda: t.doc.delete_exon(tr.id, k, fetch=fetch), t)

    SPLIT_WINDOW = 300     # Split exon here looks this far for its splice sites

    def split_exon(self) -> None:
        """Split the exon, never beyond it. No region marked: an intron near the click,
        within 300 bp (one the reads show first, else the best GT…AG; with neither, a
        short cut at the click to drag). A region marked: the intron is that region,
        its ends moved to splice sites within 50 bp of the region's ends (reads first,
        then GT…AG); with none there, exactly the region."""
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        c = self.canvas
        marked = c.region_sel if c.region_sel is not None and \
            c.region_sel[1] - c.region_sel[0] > 1 else None
        bp = self._here()
        if marked is not None and (bp is None or not marked[0] <= bp < marked[1]):
            bp = (marked[0] + marked[1]) // 2
        fetch = self._fetch()
        if bp is None:
            return
        if fetch is not None:
            w = self.SPLIT_WINDOW
            lo, hi = (marked[0] - w, marked[1] + w) if marked else (bp - w, bp + w)
            reads = c.read_introns(max(0, lo), hi, strand=tr.strand)
            try:
                self.run_quiet(lambda: t.doc.make_intron(
                    tr.id, bp, fetch, min_intron=SPLIT_MIN_INTRON, window=w, reads=reads,
                    span=marked), t)
                t.doc.done[-1].label = "Split exon"
                return
            except gm.EditError:
                pass                    # no splice sites near: a plain cut instead
        a, b = marked if marked is not None else (
            bp, bp + max(1, int(GAP_PX / max(c.ppb, 1e-9))))
        fetch = self._fetch()
        self.run(lambda: t.doc.split_exon(tr.id, a, b, fetch=fetch), t)

    def merge_exons(self) -> None:
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        k = self._exon_index(t, tr)
        if k is None:
            QMessageBox.information(self.owner, "Gene editor", "Click an exon first.")
            return
        fetch = self._fetch()
        self.run(lambda: t.doc.merge_exons(tr.id, k, fetch=fetch), t)

    IMPROVE_WINDOW = 50     # Improve intron looks this far from each current end

    def _intron_index(self, t, tr) -> int | None:
        """Intron under the click, or the one after the selected exon (before it if
        that exon is the last)."""
        bp = getattr(self.canvas, "track_menu_bp", None)
        if bp is not None:
            for k, (s, e) in enumerate(tr.introns()):
                if s <= bp < e:
                    return k
        k = self._exon_index(t, tr)
        if k is None:
            return None
        if k < len(tr.exons) - 1:
            return k
        return k - 1 if k > 0 else None

    def improve_intron(self) -> None:
        """Move the intron under the click (or after the selected exon) to strong
        nearby evidence — same idea as Split exon: reads first, else the best
        GT…AG within 50 bp of each end."""
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        k = self._intron_index(t, tr)
        if k is None:
            QMessageBox.information(self.owner, "Gene editor",
                                    "Click an intron or an exon next to one first.")
            return
        fetch = self._fetch()
        if fetch is None:
            QMessageBox.information(self.owner, "Gene editor",
                                    "The reference sequence is not available.")
            return
        a, b = tr.introns()[k]
        w = self.IMPROVE_WINDOW
        reads = self.canvas.read_introns(max(0, a - w), b + w, strand=tr.strand)
        self.run(lambda: t.doc.improve_intron(
            tr.id, k, fetch, reads=reads, edge_window=w), t)

    def predict_cds(self) -> None:
        got = self._selected()
        fetch = self._fetch()
        if got is None:
            return
        if fetch is None:
            QMessageBox.information(self.owner, "Gene editor",
                                    "The reference sequence is not available.")
            return
        t, _g, tr = got
        self.run(lambda: t.doc.predict_cds(tr.id, fetch), t)

    def set_cds_bound(self, which: str) -> None:
        got = self._selected()
        bp = self._here()
        if got is not None and bp is not None:
            t, _g, tr = got
            self.run(lambda: t.doc.set_cds_bound(tr.id, bp, which), t)

    def clear_cds(self) -> None:
        got = self._selected()
        if got is not None:
            t, _g, tr = got
            self.run(lambda: t.doc.clear_cds(tr.id), t)

    def split_transcript(self) -> None:
        got = self._selected()
        bp = self._here()
        if got is not None and bp is not None:
            t, _g, tr = got
            self.run(lambda: t.doc.split_transcript(tr.id, bp), t)

    def merge_transcripts(self) -> None:
        t = self.track()
        if t is not None:
            self.run(lambda: t.doc.merge_transcripts(list(t.selected)), t)

    def merge_genes(self) -> None:
        t = self.track()
        if t is not None:
            genes = list(t.genes_sel) or [t.doc.tx_gene[x] for x in t.selected]
            self.run(lambda: t.doc.merge_genes(genes), t)

    def copy_sequence(self, kind: str) -> None:
        got = self._selected()
        fetch = self._fetch()
        if got is None or fetch is None:
            return
        _t, _g, tr = got
        if kind == "genomic":
            seq = fetch(tr.start, tr.end)
            seq = gm.reverse_complement(seq) if tr.strand == "-" else seq
        else:
            seq = tr.protein(fetch) if kind == "protein" else tr.sequence(fetch, kind)
        QGuiApplication.clipboard().setText(f">{tr.id}\n{seq}\n")

    def _go_to_gene(self, t, g) -> None:
        pad = max(200, int((g.end - g.start) * VIEW_PAD))
        self.canvas.show_range(max(0, g.start - pad), g.end + pad)
        t.select(g.transcripts[0].id)
        self.canvas.viewport().update()
        self.refresh()

    def _anchor(self, t) -> int:
        got = t.primary()
        if got is not None:
            return got[0].start
        span = self.canvas.visible_span()
        return span[0] if span else 0

    def next_gene(self, step: int = 1) -> None:
        t, m = self.track(), self.canvas.model
        if t is None or m is None:
            return
        g = t.neighbour_gene(m.ref_id, self._anchor(t), step)
        if g is not None:
            self._go_to_gene(t, g)

    def next_problem(self) -> None:
        """The next gene along the sequence with something to look at."""
        t, m = self.track(), self.canvas.model
        fetch = self._fetch()
        if t is None or m is None:
            return
        at = self._anchor(t)
        for g in t.doc.genes_on(t.seqid_for(m.ref_id)):
            if g.start > at and any(gm.check_transcript(x, fetch, allowed=allowed_canonical_sites())
                                    for x in g.transcripts):
                self._go_to_gene(t, g)
                return
        QMessageBox.information(self.owner, "Gene editor",
                                f"Nothing to flag after here on {m.ref_id}.")

    # outside programs and sharing

    def _view_range(self) -> tuple[int, int] | None:
        c = self.canvas
        if c.region_sel is not None and c.region_sel[1] - c.region_sel[0] > 1:
            return c.region_sel
        return c.visible_span() if c.model is not None else None

    def paste_annotation(self) -> None:
        t = self.track()
        if t is None:
            return
        dialog = TextDialog("Paste GFF3 / GTF", "Gene models to add to the track:", self.owner)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            tids = self.run(lambda: t.doc.import_genes(dialog.text.toPlainText()), t)
            if tids:
                self._select(t, tids[0])

    def export_region(self) -> None:
        """The gene models of the view or the marked region, as a GFF3 to share."""
        t, m, span = self.track(), self.canvas.model, self._view_range()
        if t is None or m is None or span is None:
            return
        name, _f = QFileDialog.getSaveFileName(
            self.owner, "Export this region", f"{m.ref_id}_{span[0] + 1}-{span[1]}.gff3",
            "GFF3 (*.gff3)")
        if name:
            try:
                Path(name).write_text(t.doc.region_text(t.seqid_for(m.ref_id), *span),
                                      encoding="utf-8")
            except OSError as exc:
                QMessageBox.warning(self.owner, "Gene editor", str(exc))

    def split_for_team(self) -> None:
        """Parts with about as many genes, for several people to curate."""
        t = self.track()
        if t is None:
            return
        self.save_track(t)
        n, ok = QInputDialog.getInt(self.owner, "Split for a team", "Number of parts:", 4, 2,
                                    max(2, min(500, len(t.doc.genes))))
        if not ok:
            return
        try:
            plan = gm.split_annotation(t.path, n)
        except (OSError, gt.TrackError) as exc:
            QMessageBox.warning(self.owner, "Gene editor", str(exc))
            return
        QMessageBox.information(self.owner, "Split for a team",
                                f"Wrote {n} parts next to {t.path.name}, and {plan.name}, "
                                "which Merge team parts reads.")

    def merge_team_parts(self) -> None:
        plan, _f = QFileDialog.getOpenFileName(self.owner, "The split plan", "",
                                               f"Split plan (*{gm.SPLIT_SUFFIX})")
        if not plan:
            return
        files, _f = QFileDialog.getOpenFileNames(self.owner, "The curated parts",
                                                 str(Path(plan).parent),
                                                 "GFF3 / GTF (*.gff3 *.gff *.gtf)")
        if not files:
            return
        stem = Path(plan).name.removesuffix(gm.SPLIT_SUFFIX)
        target, _f = QFileDialog.getSaveFileName(
            self.owner, "Merged annotation", str(Path(plan).with_name(f"{stem}.merged.gff3")),
            "GFF3 (*.gff3)")
        if not target:
            return
        try:
            out, clashes = gm.merge_annotations(Path(plan), [Path(f) for f in files],
                                                Path(target))
        except (OSError, ValueError, KeyError, gt.TrackError) as exc:
            QMessageBox.warning(self.owner, "Gene editor", str(exc))
            return
        more = (f"\n\n{clashes} place(s) were changed in two parts: see {out.name}.conflict."
                if clashes else "")
        QMessageBox.information(self.owner, "Merge team parts", f"Wrote {out.name}.{more}")

    def add_evidence(self, item, as_isoform: bool) -> None:
        """A read or feature of another track as a transcript of the curated track."""
        t, m = self.track(), self.canvas.model
        if t is None or m is None:
            return
        blocks = gm.blocks_of(item)
        strand = item.strand if item.strand in ("+", "-") else "."
        got = t.primary()
        if as_isoform and got is not None:
            fetch = self._fetch()
            tid = self.run(lambda: t.doc.add_transcript(got[0].id, strand, blocks,
                                                        label="Transcript from evidence",
                                                        fetch=fetch), t)
        else:
            fetch = self._fetch()
            tid = self.run(lambda: t.doc.new_gene(t.seqid_for(m.ref_id), strand, blocks,
                                                  fetch=fetch,
                                                  label="Gene from evidence"), t)
        self._select(t, tid)

    # menus --------------------------------------------------------------------

    def _make_actions(self) -> None:
        def act(key: str, text: str, slot, *keys) -> None:
            a = QAction(text, self.owner)
            a.triggered.connect(lambda _on=False: slot())
            if keys:
                a.setShortcuts([QKeySequence(k) for k in keys])
                a.setShortcutContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
                self.owner.addAction(a)
            self.actions[key] = a

        std = QKeySequence.StandardKey
        act("undo", "Undo", self.undo, std.Undo, "Alt+Z")
        act("redo", "Redo", self.redo, std.Redo)
        act("save", "Save curated annotation", lambda: self.save_all(tell=True), std.Save)
        act("save_as", "Export curated annotation…", self.save_as)
        act("next", "Next gene", self.next_gene, "Alt+J")
        act("prev", "Previous gene", lambda: self.next_gene(-1), "Alt+Shift+J")
        act("problem", "Next gene to look at", self.next_problem, "Alt+K")
        act("new_gene", "New gene here", self.new_gene, "Alt+G")
        act("new", "New transcript in this gene", self.new_transcript, "Alt+N")
        act("copy", "Duplicate transcript", self.copy_transcript, "Alt+C")
        act("dup_gene", "Duplicate gene", self.duplicate_gene, "Alt+Shift+C")
        act("assemble", "Assemble isoforms from reads…", self.assemble_isoforms, "Alt+Shift+I")
        act("rename", "Rename transcript…", self.rename_transcript, "Alt+R")
        act("rename_gene", "Rename gene…", self.rename_gene)
        act("attrs", "Information editor…", self.edit_attributes, "Alt+E")
        act("approve", "Approve and next", self.approve_and_next, "Alt+A")
        act("edge_next", "Next exon edge", lambda: self.jump_edge(1), "]")
        act("edge_prev", "Previous exon edge", lambda: self.jump_edge(-1), "[")
        act("tx_next", "Next transcript", lambda: self.jump_transcript(1), "}")
        act("tx_prev", "Previous transcript", lambda: self.jump_transcript(-1), "{")
        act("flip", "Switch strand", self.flip_strand)
        act("delete", "Delete transcript", self.delete_transcript, "Del")
        act("delete_gene", "Delete gene", self.delete_gene)
        act("split_t", "Split into two genes here", self.split_transcript)
        act("merge_t", "Merge selected transcripts", self.merge_transcripts)
        act("merge_g", "Put selected in one gene", self.merge_genes)
        act("add_exon", "Add exon here", self.add_exon, "Alt+X")
        act("del_exon", "Delete exon", self.delete_exon, "Alt+D")
        act("split_e", "Split exon here", self.split_exon, "Alt+I")
        act("merge_e", "Merge exon with the next", self.merge_exons)
        act("improve_i", "Improve intron", self.improve_intron, "Alt+Shift+N")
        act("predict", "Predict CDS (longest ORF)", self.predict_cds, "Alt+P")
        act("cds_start", "CDS starts here", lambda: self.set_cds_bound("start"))
        act("cds_stop", "CDS ends here", lambda: self.set_cds_bound("stop"))
        act("cds_clear", "Remove CDS", self.clear_cds)
        act("paste", "Paste GFF3 / GTF…", self.paste_annotation)
        act("export", "Export this region…", self.export_region)
        act("split", "Split for a team…", self.split_for_team)
        act("merge", "Merge team parts…", self.merge_team_parts)
        self._update_actions()

    def _update_actions(self) -> None:
        t = self.track()
        doc = t.doc if t is not None else None
        picked = bool(t and t.selected)
        gene = bool(t and (t.selected or t.genes_sel))
        two = bool(t and len(t.selected) > 1)
        two_genes = bool(t and (len(t.genes_sel) > 1 or len(
            {t.doc.tx_gene.get(x) for x in t.selected}) > 1))
        a = self.actions
        undo = doc.done[-1].label if doc and doc.done else ""
        redo = doc.undone[-1].label if doc and doc.undone else ""
        a["undo"].setText(f"Undo {undo}" if undo else "Undo")
        a["redo"].setText(f"Redo {redo}" if redo else "Redo")
        a["undo"].setEnabled(bool(undo))
        a["redo"].setEnabled(bool(redo))
        a["save"].setEnabled(bool(doc and doc.unsaved))
        for key in ("save_as", "next", "prev", "problem", "new_gene",
                    "paste", "export", "split"):
            a[key].setEnabled(doc is not None)
        for key in ("edge_next", "edge_prev", "approve"):
            a[key].setEnabled(picked)
        for key in ("tx_next", "tx_prev"):
            a[key].setEnabled(doc is not None)
        for key in ("copy", "rename", "flip", "delete", "split_t", "add_exon",
                    "del_exon",
                    "split_e", "merge_e", "improve_i", "predict", "cds_start", "cds_stop",
                    "cds_clear"):
            a[key].setEnabled(picked)
        for key in ("new", "dup_gene", "rename_gene", "attrs", "delete_gene", "assemble"):
            a[key].setEnabled(gene)
        a["merge_t"].setEnabled(two)
        n_tx = len(t.selected) if t else 0
        a["delete"].setText(f"Delete {n_tx} transcripts" if n_tx > 1 else "Delete transcript")
        n_g = len(t.genes_sel) if t else 0
        a["delete_gene"].setText(f"Delete {n_g} genes" if n_g > 1 else "Delete gene")
        a["merge_g"].setEnabled(two_genes)

    _proxy = False      # True while a right-click menu is filled

    def _add(self, menu: QMenu, *keys: str) -> None:
        """The commands into a menu. The window's Genes menu gets the actions themselves
        (their shortcuts work there); a right-click menu gets plain copies that run them,
        so its submenus hold actions of their own (on macOS an action that is also in
        the native menu bar may not show in a pop-up submenu)."""
        from PySide6.QtGui import QKeySequence as _K

        for k in keys:
            if not k:
                menu.addSeparator()
                continue
            a = self.actions[k]
            if not self._proxy:
                menu.addAction(a)
                continue
            keys_text = a.shortcut().toString(_K.SequenceFormat.NativeText)
            b = menu.addAction(f"{a.text()}\t{keys_text}" if keys_text else a.text())
            b.setEnabled(a.isEnabled())
            b.setToolTip(a.toolTip())
            b.triggered.connect(lambda _on=False, a=a: a.trigger())

    def _fill_commands(self, menu: QMenu) -> None:
        self._add(menu, "attrs", "copy", "dup_gene")
        exon = menu.addMenu("Exon")
        self._add(exon, "add_exon", "del_exon", "split_e", "merge_e", "improve_i")
        cds = menu.addMenu("CDS")
        self._add(cds, "predict", "", "cds_start", "cds_stop", "cds_clear")
        tr = menu.addMenu("Transcript")
        self._add(tr, "new", "copy", "rename", "flip", "", "split_t", "merge_t",
                  "", "delete")
        gene = menu.addMenu("Gene")
        self._add(gene, "new_gene", "assemble", "dup_gene", "rename_gene", "merge_g", "", "delete_gene")
        self._types_menu(gene)
        tags = menu.addMenu("Status")
        self._add(tags, "approve", "")
        for name in gm.TAGS:
            tags.addAction(name, lambda n=name: self.set_tag(n))
        tags.addAction("Other…", lambda: self.set_tag(None))
        tags.addSeparator()
        tags.addAction("Clear status", lambda: self.set_tag(""))
        copy = menu.addMenu("Get sequence")
        for label, kind in (("Genomic", "genomic"), ("cDNA (spliced)", "exon"),
                            ("CDS", "cds"), ("Protein", "protein")):
            copy.addAction(label, lambda k=kind: self.copy_sequence(k))
        go = menu.addMenu("Go to")
        self._add(go, "edge_prev", "edge_next", "", "tx_prev", "tx_next", "", "prev", "next",
                  "problem")
        menu.addSeparator()
        self._add(menu, "paste")

    def _types_menu(self, menu: QMenu) -> None:
        """Change annotation type: the gene's type and its transcripts', ticked as now."""
        kinds = menu.addMenu("Change annotation type")
        t = self.track()
        got = None
        if t is not None:
            got = t.doc.genes.get(t.genes_sel[0]) if t.genes_sel else (
                t.primary()[0] if t.primary() else None)
        now = None
        if got is not None and got.transcripts:
            now = next((x[0] for x in gm.ANNOTATION_TYPES if x[1] == got.kind
                        and x[2] == got.transcripts[0].kind), None)
        for label, *_rest in gm.ANNOTATION_TYPES:
            act = kinds.addAction(label, lambda n=label: self.set_type(n))
            act.setCheckable(True)
            act.setChecked(label == now)
        kinds.setEnabled(got is not None)

    def _status_menu(self, menu: QMenu) -> None:
        tags = menu.addMenu("Status")
        self._add(tags, "approve", "")
        for name in gm.TAGS:
            tags.addAction(name, lambda n=name: self.set_tag(n))
        tags.addAction("Other…", lambda: self.set_tag(None))
        tags.addSeparator()
        tags.addAction("Clear status", lambda: self.set_tag(""))

    def _go_menu(self, menu: QMenu) -> None:
        go = menu.addMenu("Go to")
        self._add(go, "edge_prev", "edge_next", "", "tx_prev", "tx_next", "", "prev", "next",
                  "problem")

    def _fill_gene_menu(self, menu: QMenu) -> None:
        """Right-click on a gene's bar: what one does to a gene."""
        self._add(menu, "new", "assemble", "dup_gene", "rename_gene", "merge_g")
        self._types_menu(menu)
        menu.addSeparator()
        menu.addAction("Get genomic sequence", lambda: self.copy_gene_sequence())
        self._add(menu, "", "prev", "next")
        self._add(menu, "", "delete_gene")

    def _fill_transcript_menu(self, menu: QMenu) -> None:
        """Right-click on a transcript: what one does to a transcript."""
        self._add(menu, "copy", "assemble")
        # Exon and CDS commands straight in the menu, under a heading each (no submenus)
        menu.addSection("Exon")
        self._add(menu, "add_exon", "del_exon", "split_e", "merge_e", "improve_i")
        menu.addSection("CDS")
        self._add(menu, "predict", "cds_start", "cds_stop", "cds_clear")
        menu.addSection("Transcript")
        self._add(menu, "rename", "flip", "split_t", "merge_t")
        self._types_menu(menu)
        self._status_menu(menu)
        copy = menu.addMenu("Get sequence")
        for label, kind in (("Genomic", "genomic"), ("cDNA (spliced)", "exon"),
                            ("CDS", "cds"), ("Protein", "protein")):
            copy.addAction(label, lambda k=kind: self.copy_sequence(k))
        self._add(menu, "", "prev", "next")
        self._add(menu, "", "delete")

    def copy_gene_sequence(self) -> None:
        got = self._gene_target()
        fetch = self._fetch()
        if got is None or fetch is None:
            return
        _t, g = got
        seq = fetch(g.start, g.end)
        seq = gm.reverse_complement(seq) if g.strand == "-" else seq
        QGuiApplication.clipboard().setText(f">{g.id}\n{seq}\n")

    def fill_menu(self, menu: QMenu) -> None:
        """The Genes menu of the window."""
        self.canvas.track_menu_bp = None
        self._update_actions()
        menu.clear()
        self._add(menu, "undo", "redo", "")
        self._fill_commands(menu)
        self._add(menu, "", "next", "prev", "problem", "", "save", "save_as", "export", "",
                  "split", "merge")

    def fill_track_entries(self, menu: QMenu, i: int) -> None:
        """The entries of a track's own menu."""
        t = self.canvas.tracks[i]
        if _is_editable(t):
            self._add(menu, "save", "")
        elif t.kind == gt.KIND_ANNOTATION and gm.can_edit(t.path):
            menu.addAction("Edit gene models", lambda: self.start_editing(i))
            menu.addSeparator()

    def fill_context_menu(self, menu: QMenu, i: int) -> bool:
        """A right-click in a track body. On a curated track the gene commands, with the
        track's own menu under them (True: the menu is complete); on another track, a
        read or feature with a curated track open can become a transcript."""
        self._proxy = True
        try:
            return self._fill_context_menu(menu, i)
        finally:
            self._proxy = False

    def _fill_context_menu(self, menu: QMenu, i: int) -> bool:
        c = self.canvas
        t = c.tracks[i]
        pos = getattr(c, "track_menu_pos", None)
        if getattr(c, "track_menu_bp", None) is None or pos is None:
            return False
        found = c.track_items_at(pos)
        hits = found[1] if found is not None else []
        if _is_editable(t):
            it = hits[0] if hits else None
            on_gene = it is not None and "_gid" in it.info
            if on_gene:
                if it.info["_gid"] not in t.genes_sel:
                    t.select_gene(it.info["_gid"])
            elif it is not None:
                tid = it.info.get("_tid")
                if tid is None:
                    return False               # a predicted isoform: no commands
                if tid not in t.selected:
                    exon = next((k for k, (s, e, _q) in enumerate(it.blocks)
                                 if s <= c.track_menu_bp < e), None)
                    t.select(tid, exon=exon)
            c.viewport().update()
            self.refresh()
            self._update_actions()
            if it is not None:
                menu.addAction("Details…", lambda: self._details(i, it))
                gid = it.info["_gid"] if on_gene else it.info.get("Parent")
                act = menu.addAction("Restore to original",
                                     lambda g=gid: self.restore_original(g))
                changed = bool(gid and t.doc.gene_history(gid))
                act.setEnabled(changed)
                act.setToolTip("The gene and its transcripts as the annotation had them "
                               "(a gene added since is removed)" if changed
                               else "Not changed since the annotation was opened")
                menu.addSeparator()
            if on_gene:
                self._fill_gene_menu(menu)
            elif it is not None:
                self._fill_transcript_menu(menu)
            else:
                # empty space: what starts something new here
                self._add(menu, "new_gene", "", "paste")
                self._add(menu, "", "prev", "next")
            menu.addSeparator()
            self.owner._fill_track_menu(menu.addMenu("Track"), i)
            return True
        if hits and self.tracks():
            it = hits[0]
            label = it.name or "this"
            menu.addAction(f"New gene from {label}", lambda: self.add_evidence(it, False))
            got = self.track().primary()
            if got is not None:
                menu.addAction(f"Add {label} to {got[0].name}",
                               lambda: self.add_evidence(it, True))
                on_block = any(s <= c.track_menu_bp < e for s, e, *_q in it.ref_blocks)
                if self.track().exon is not None and on_block:
                    match = menu.addMenu("Selected exon takes this exon's")
                    match.addAction("5′ end", lambda: self.match_exon(it, "5"))
                    match.addAction("3′ end", lambda: self.match_exon(it, "3"))
                    match.addAction("Both ends", lambda: self.match_exon(it, "both"))
            menu.addSeparator()
        return False

    def _details(self, i: int, item) -> None:
        from PySide6.QtGui import QCursor

        self.owner._show_track_item(i, item, QCursor.pos())
