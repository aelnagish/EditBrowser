"""Editing gene models from the genome browser: the commands (context menu, Genes menu,
shortcuts) and the Gene editor section of the side panel.

``GeneEditor`` belongs to the ``ContigViewPanel``. The edits themselves are in
``backends/gene_models.py``; the drawing and the exon-edge drag are in
``genome_tracks_view.py``.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QObject, QSettings, Qt, Signal
from PySide6.QtGui import (
    QAction,
    QBrush,
    QColor,
    QFont,
    QGuiApplication,
    QIcon,
    QKeySequence,
    QPainter,
    QPixmap,
)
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
    QFrame,
    QGroupBox,
    QLineEdit,
    QPlainTextEdit,
    QSizePolicy,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from genomeflow.backends import gene_models as gm
from genomeflow.backends import genome_tracks as gt
from genomeflow.widgets import rail_style as rs
from genomeflow.widgets.genome_navigator import RAIL_FIELD_H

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
        box.setContentsMargins(0, 2, 0, 0)
        box.setSpacing(6)
        row = QHBoxLayout()
        row.setSpacing(6)
        self.search = QLineEdit(self)
        self.search.setPlaceholderText("Filter by name, ID or note…")
        self.search.setClearButtonEnabled(True)
        self.search.setFixedHeight(RAIL_FIELD_H)
        self.search.setFont(rs.small_font(self))
        self.search.textChanged.connect(self.fill)
        row.addWidget(self.search, 3)
        self.status = rs.combo(self)
        self.status.addItems(["Any status", "No status", *gm.TAGS])
        self.status.currentIndexChanged.connect(self.fill)
        row.addWidget(self.status, 2)
        box.addLayout(row)
        self.table = QTableWidget(0, len(self.COLUMNS), self)
        self.table.setHorizontalHeaderLabels(self.COLUMNS)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        rs.flat_table(self.table)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setMinimumHeight(220)
        self.table.cellClicked.connect(self._picked)
        box.addWidget(self.table, 1)
        self.count = rs.note("", self)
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
                if c == 3 and v:
                    item.setForeground(QBrush(QColor(_tag_color(v))))
                self.table.setItem(r, c, item)
        self.table.setSortingEnabled(True)
        n = len(rows)
        self.count.setText(f"{n:,} listed" + (f" (first {self.LIMIT:,} shown)"
                                              if n > self.LIMIT else "") + self.progress)

    def _picked(self, row: int, _col: int) -> None:
        item = self.table.item(row, 0)
        if item is not None:
            self.editor.go_to_transcript(item.data(Qt.ItemDataRole.UserRole))


def _tag_color(tag: str) -> str:
    return {"Approved": rs.GREEN, "Finished": rs.GREEN, "Needs review": rs.AMBER,
            "TBD": rs.VIOLET}.get(tag, "#6b7480")


_KIND_COLOR = {"splice": rs.RED, "reads": rs.VIOLET, "cds": rs.AMBER}


def _dot_icon(color: str, size: int = 8) -> QIcon:
    pm = QPixmap(size * 2, size * 2)
    pm.fill(QColor(0, 0, 0, 0))
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setPen(Qt.PenStyle.NoPen)
    p.setBrush(QColor(color))
    p.drawEllipse(size // 2, size // 2, size, size)
    p.end()
    return QIcon(pm)


class _Pages(QWidget):
    """Pages one above the other with only one shown: as tall as that page (a
    QStackedWidget keeps the height of its tallest page)."""

    currentChanged = Signal(int)

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._lay = QVBoxLayout(self)
        self._lay.setContentsMargins(0, 0, 0, 0)
        self._pages: list[QWidget] = []
        self._current = -1

    def addWidget(self, w: QWidget) -> None:  # noqa: N802 (Qt name)
        self._pages.append(w)
        self._lay.addWidget(w)
        w.setVisible(len(self._pages) == 1)
        if self._current < 0:
            self._current = 0

    def count(self) -> int:
        return len(self._pages)

    def widget(self, i: int) -> QWidget:
        return self._pages[i]

    def currentIndex(self) -> int:  # noqa: N802
        return self._current

    def setCurrentIndex(self, i: int) -> None:  # noqa: N802
        if i == self._current or not 0 <= i < len(self._pages):
            return
        self._current = i
        for k, w in enumerate(self._pages):
            w.setVisible(k == i)
        self.currentChanged.emit(i)


def _fit_list(w: QListWidget, most: int = 110) -> None:
    """A short list is as tall as its rows; a long one scrolls."""
    h = sum(w.sizeHintForRow(i) for i in range(w.count())) + 4
    w.setFixedHeight(max(0, min(most, h)))


class CheckList(QWidget):
    """The "To check" page: every transcript that fails a check, along the genome.
    Click one to go there; the ‹ › buttons then step through this list."""

    LIMIT = 300            # rows built at once (the count says how many there are)

    def __init__(self, editor: "GeneEditor") -> None:
        super().__init__()
        from genomeflow.widgets.gene_review import KINDS
        from genomeflow.widgets.genome_navigator import _PixelScrollArea

        self.editor = editor
        self.stale = True
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 2, 0, 0)
        box.setSpacing(6)
        row = QHBoxLayout()
        row.setSpacing(6)
        self.kind = rs.combo(self)
        for text, key in KINDS:
            self.kind.addItem(text, key)
        self.kind.currentIndexChanged.connect(lambda _i: self.fill())
        row.addWidget(self.kind, 1)
        self.progress = rs.note("", self, wrap=False)
        self.progress.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        row.addWidget(self.progress)
        box.addLayout(row)
        self.rows_host = QWidget(self)
        self.rows = QVBoxLayout(self.rows_host)
        self.rows.setContentsMargins(0, 0, 0, 0)
        self.rows.setSpacing(2)
        self.rows.addStretch(1)
        self.scroll = _PixelScrollArea(self)
        self.scroll.setWidget(self.rows_host)
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scroll.viewport().setAutoFillBackground(False)
        self.scroll.setFixedHeight(10 * 40 + 6)
        box.addWidget(self.scroll)
        self.empty = rs.note("", self)
        box.addWidget(self.empty)
        self.flags: list = []

    def fill(self) -> None:
        from genomeflow.widgets.genome_navigator import _ListRow

        self.stale = False
        review = self.editor.review
        key = self.kind.currentData() or ""
        self.flags = review.ordered(key)
        while self.rows.count() > 1:
            w = self.rows.takeAt(0).widget()
            if w is not None:
                w.hide()
                w.setParent(None)
                w.deleteLater()
        for k, f in enumerate(self.flags[:self.LIMIT]):
            kind = next((x for x in ("splice", "reads", "cds") if x in f.kinds), "cds")
            r = _ListRow(f.name, f"{f.seqid}:{f.start + 1:,}", f.first(),
                         _KIND_COLOR[kind], parent=self.rows_host,
                         tip_lines=[f.name] + [i.text for i in f.issues])
            r.note.setFont(rs.small_font(r)) if r.note is not None else None
            r.clicked.connect(lambda tid=f.tid: self.editor.check_picked(tid))
            self.rows.insertWidget(k, r)
        n = len(self.flags)
        self.scroll.setVisible(n > 0)
        self.scroll.setFixedHeight(min(n, 8) * 46 + 6 if n else 0)
        self.update_progress()

    def update_progress(self) -> None:
        review = self.editor.review
        n = len(self.flags)
        if review.busy:
            pct = 100 * review.done // max(1, review.total)
            self.progress.setText(f"checking… {pct}%")
        else:
            shown = f"first {self.LIMIT} of {n:,}" if n > self.LIMIT else f"{n:,}"
            self.progress.setText(shown if n else "")
        if review.busy and not n:
            self.empty.setText("Checking every gene…")
        elif not n:
            what = self.kind.currentText().lower()
            self.empty.setText("Every gene passes the checks." if not self.kind.currentData()
                               else f"No gene fails on {what}.")
        else:
            self.empty.setText("" if review.with_reads else
                               "Read support is checked here when a BAM has a junction "
                               "cache (.rvcov.npz); the track shows it for the view.")
        self.empty.setVisible(bool(self.empty.text()))



class ProgressBar(QWidget):
    """"Checked 1,234 of 30,112 genes · 4%" over a thin bar; a click steps through the
    genes not approved yet."""

    clicked = Signal()

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.done = 0
        self.total = 0
        self.confirmed = 0           # of the checked ones: confirmed by a manager
        self.text = ""
        self.setFont(rs.small_font(self))
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        fm = self.fontMetrics()
        self.setFixedHeight(fm.height() + 7)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)

    def set_counts(self, done: int, total: int, confirmed: int | None = None) -> None:
        """``confirmed`` (in a team): how many a manager confirmed; the bar then has two
        levels, checked (light) and confirmed (full)."""
        pct = (100 * done / total) if total else 0
        shown = f"{pct:.0f}%" if pct >= 1 or not done else "<1%"
        text = f"Checked {done:,} of {total:,} genes · {shown}" if total else ""
        if text and confirmed is not None:
            text += f" · {confirmed:,} confirmed"
        confirmed = confirmed or 0
        if (done, total, text, confirmed) != (self.done, self.total, self.text,
                                              self.confirmed):
            self.done, self.total, self.text, self.confirmed = done, total, text, confirmed
            self.update()

    def mousePressEvent(self, e) -> None:          # noqa: N802
        if e.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit()

    def paintEvent(self, _e) -> None:              # noqa: N802
        if not self.total:
            return
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        fm = self.fontMetrics()
        p.setPen(QColor(rs.muted(self)))
        p.drawText(0, fm.ascent(), fm.elidedText(self.text, Qt.TextElideMode.ElideRight,
                                                  self.width()))
        y, h, w = fm.height() + 2, 4, self.width()
        track = QColor(rs.muted(self))
        track.setAlpha(60)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(track)
        p.drawRoundedRect(0, y, w, h, 2, 2)
        if self.done:
            green = QColor(rs.GREEN)
            if self.confirmed:
                green.setAlpha(110)        # checked, not confirmed yet: lighter
            p.setBrush(green)
            p.drawRoundedRect(0, y, max(h, int(w * self.done / self.total)), h, 2, 2)
        if self.confirmed:
            p.setBrush(QColor(rs.GREEN))
            p.drawRoundedRect(0, y, max(h, int(w * min(self.confirmed, self.total)
                                               / self.total)), h, 2, 2)
        p.end()

QUEUES = (("All genes", "all"), ("To check", "check"), ("Not approved", "open"))


class GenePanel(QWidget):
    """The Gene editor section: step through genes, see what is wrong with the one
    selected, fix it, and approve it. Three views: Gene, To check, All genes."""

    PAGE_GENE, PAGE_CHECK, PAGE_ALL = 0, 1, 2

    def __init__(self, editor: "GeneEditor") -> None:
        super().__init__()
        from genomeflow.widgets.track_item_popup import HoverTipBinder

        self.editor = editor
        self._filling = False
        self.hints = HoverTipBinder(self)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(8)

        # header (put into the section's title row by GeneEditor.attach)
        self.unsaved = QLabel("", self)
        self.unsaved.setStyleSheet(f"color: {rs.muted(self)};")
        self.more = rs.more_button(self)
        more = QMenu(self.more)
        more.aboutToShow.connect(lambda: self._fill_more(more))
        self.more.setMenu(more)
        self.hints.bind(self.more, "Export, copy the sequence, splice rules")

        # step through genes: ‹ › and what they step through
        step = QHBoxLayout()
        step.setSpacing(4)
        self.prev_btn = rs.icon_button("‹", self)
        self.next_btn = rs.icon_button("›", self)
        for b in (self.prev_btn, self.next_btn):
            f = QFont(b.font())
            f.setPointSizeF((f.pointSizeF() or 12.0) + 3)
            b.setFont(f)
        self.prev_btn.clicked.connect(lambda: editor.step_queue(-1))
        self.next_btn.clicked.connect(lambda: editor.step_queue(1))
        self.hints.bind(self.prev_btn, "Previous gene in the list chosen beside",
                        "Alt+Shift+J: previous of all genes")
        self.hints.bind(self.next_btn, "Next gene in the list chosen beside",
                        "Alt+J: next of all genes · Alt+K: next to check")
        self.queue = rs.combo(self)
        for text, key in QUEUES:
            self.queue.addItem(text, key)
        self.queue.setCurrentIndex(max(0, self.queue.findData(
            str(QSettings().value(_QUEUE_KEY, "all") or "all"))))
        self.queue.currentIndexChanged.connect(self._queue_changed)
        self.hints.bind(self.queue, "What ‹ › step through: every gene, the genes that "
                        "fail a check, or the ones not approved yet")
        self.position = QLabel("", self)
        self.position.setFont(rs.small_font(self))
        self.position.setStyleSheet(f"color: {rs.muted(self)};")
        self.position.setMinimumWidth(0)
        step.addWidget(self.prev_btn)
        step.addWidget(self.next_btn)
        step.addWidget(self.queue, 1)
        step.addWidget(self.position)
        outer.addLayout(step)
        self.progress = ProgressBar(self)
        self.progress.clicked.connect(lambda: (self.set_queue("open"),
                                               editor.step_queue(1, "open")))
        outer.addWidget(self.progress)

        self.seg = rs.Segmented(["Gene", "To check", "All genes"], self)
        outer.addWidget(self.seg)
        self.pages = _Pages(self)
        outer.addWidget(self.pages)
        self.tabs = self.pages          # the page shown: currentIndex / setCurrentIndex
        page = QWidget(self)
        self.pages.addWidget(page)
        self.checks = CheckList(editor)
        self.pages.addWidget(self.checks)
        self.annotations = AnnotationList(editor)
        self.pages.addWidget(self.annotations)
        self.seg.changed.connect(self._page)
        self.pages.currentChanged.connect(self._page_shown)
        self._page_shown(self.PAGE_GENE)

        # ---- the Gene page
        box = QVBoxLayout(page)
        box.setContentsMargins(0, 2, 0, 0)
        box.setSpacing(6)
        head = QHBoxLayout()
        head.setSpacing(6)
        self.title = QLabel("", self)
        self.title.setWordWrap(True)
        self.title.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        tf = QFont(self.title.font())
        tf.setPointSizeF((tf.pointSizeF() or 12.0) + 1)
        self.title.setFont(tf)
        head.addWidget(self.title, 1)
        self.state_chip = rs.chip(self)
        head.addWidget(self.state_chip, 0, Qt.AlignmentFlag.AlignTop)
        box.addLayout(head)
        self.sub = rs.note("", self)
        self.sub.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        box.addWidget(self.sub)
        self.issues = QListWidget(self)
        rs.flat_list(self.issues)
        self.issues.setMaximumHeight(96)
        self.issues.itemClicked.connect(self._go_to_issue)
        self.hints.bind(self.issues, "What fails the checks. Click one to go there")
        box.addWidget(self.issues)
        self.evidence = rs.note("", self)
        self.hints.bind(self.evidence, "Introns: read alignments that splice exactly "
                        "there. Edges: exon edges that other tracks or read introns share")
        box.addWidget(self.evidence)
        self.fixes = QListWidget(self)
        rs.flat_list(self.fixes)
        self.fixes.setMaximumHeight(70)
        self.hints.bind(self.fixes, "Suggested by the reads",
                        "Click to look, double-click to apply")
        self.fixes.itemClicked.connect(self._go_to_issue)
        self.fixes.itemDoubleClicked.connect(self._apply_fix)
        box.addWidget(self.fixes)
        approve = QHBoxLayout()
        approve.setSpacing(6)
        self.approve = rs.button("Approve and next", self, primary=True)
        self.hints.bind(self.approve, "Status Approved, then the next one (Alt+A)")
        self.approve.clicked.connect(lambda: editor.approve_and_next())
        self.review = rs.button("Review later", self)
        self.review.setFixedHeight(self.approve.height())
        self.hints.bind(self.review, "Status Needs review")
        self.review.clicked.connect(lambda: editor.set_tag("Needs review"))
        approve.addWidget(self.approve, 3)
        approve.addWidget(self.review, 2)
        box.addLayout(approve)
        self.exons = QTableWidget(0, 4, self)
        self.exons.setHorizontalHeaderLabels(["Start", "End", "bp", "Intron · reads"])
        rs.flat_table(self.exons)
        self.exons.verticalHeader().setMinimumWidth(18)
        self.exons.horizontalHeader().setStretchLastSection(True)
        self.exons.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.exons.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.exons.setFixedHeight(150)
        self.hints.bind(self.exons, "Exons, 5' to 3', with the intron after each and the "
                        "reads that span it", "Double-click a start or end to type it")
        self.exons.cellChanged.connect(self._exon_typed)
        self.exons.itemSelectionChanged.connect(self._exon_picked)
        box.addWidget(self.exons)
        hist = QHBoxLayout()
        hist.setSpacing(4)
        self.history_label = rs.subhead("History of this gene", self)
        hist.addWidget(self.history_label)
        hist.addStretch(1)
        self.revert = rs.link("Revert to before it", self, height=18)
        self.revert.setFont(rs.small_font(self))
        self.revert.clicked.connect(self._revert)
        self.hints.bind(self.revert, "Put the gene back to how it was before the edit "
                        "selected below")
        hist.addWidget(self.revert)
        box.addLayout(hist)
        self.history = QListWidget(self)
        rs.flat_list(self.history)
        self.history.setMaximumHeight(90)
        box.addWidget(self.history)
        box.addStretch(1)

        # ---- always: undo / redo / save, then where it is saved
        row = QHBoxLayout()
        row.setSpacing(6)
        self.undo = rs.button("Undo", self)
        self.undo.clicked.connect(editor.undo)
        self.redo = rs.button("Redo", self)
        self.redo.clicked.connect(editor.redo)
        self.save = rs.button("Save", self)
        self.save.clicked.connect(lambda: editor.save_all(tell=True))
        self.hints.bind(self.save, "Write the curated GFF3 (Ctrl+S)")
        self.copy = rs.icon_button("Copy ▾", self, width=64)
        self.copy.setFont(rs.small_font(self))
        self.copy.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QMenu(self.copy)
        for label, kind in (("mRNA", "exon"), ("CDS", "cds"), ("Protein", "protein")):
            menu.addAction(label, lambda k=kind: editor.copy_sequence(k))
        self.copy.setMenu(menu)
        self.hints.bind(self.copy, "Copy the selected transcript's sequence as FASTA")
        for w in (self.undo, self.redo, self.save):
            row.addWidget(w, 1)
        row.addWidget(self.copy)
        outer.addLayout(row)
        self.status = rs.note("", self)
        outer.addWidget(self.status)

        # ---- splice rules and the colour key, folded away
        self.key_toggle = QToolButton(self)
        self.key_toggle.setCheckable(True)
        self.key_toggle.setAutoRaise(True)
        self.key_toggle.setFont(rs.small_font(self))
        self.key_toggle.setCursor(Qt.CursorShape.PointingHandCursor)
        self.key_toggle.setStyleSheet(
            f"QToolButton {{ border: none; padding: 0px; color: {rs.muted(self)}; }}")
        self.key_toggle.toggled.connect(self._show_key)
        outer.addWidget(self.key_toggle)
        self.key_box = QWidget(self)
        kb = QVBoxLayout(self.key_box)
        kb.setContentsMargins(0, 0, 0, 0)
        kb.setSpacing(4)
        splice = QHBoxLayout()
        splice.setSpacing(8)
        splice_lbl = rs.note("Also accept", self, wrap=False)
        self.hints.bind(splice_lbl, "GT–AG is always treated as a right splice site. "
                        "Tick the rarer pairs to accept them too.")
        splice.addWidget(splice_lbl)
        self.accept_gc = QCheckBox("GC–AG", self)
        self.accept_gc.setFont(rs.small_font(self))
        self.hints.bind(self.accept_gc, "U2-type GC–AG (~0.5–0.9% of human sites)")
        self.accept_at = QCheckBox("AT–AC", self)
        self.accept_at.setFont(rs.small_font(self))
        self.hints.bind(self.accept_at, "U12-type AT–AC (~0.05–0.1% of human sites)")
        s = QSettings()
        self.accept_gc.setChecked(bool(s.value(_SPLICE_GC_KEY, False, type=bool)))
        self.accept_at.setChecked(bool(s.value(_SPLICE_AT_KEY, False, type=bool)))
        self.accept_gc.toggled.connect(lambda _on: self._splice_options_changed())
        self.accept_at.toggled.connect(lambda _on: self._splice_options_changed())
        splice.addWidget(self.accept_gc)
        splice.addWidget(self.accept_at)
        splice.addStretch(1)
        kb.addLayout(splice)
        self.legend = QLabel("", self)
        self.legend.setWordWrap(True)
        self.legend.setFont(rs.small_font(self, 2.0))
        self.legend.setStyleSheet(f"color: {rs.muted(self)};")
        kb.addWidget(self.legend)
        outer.addWidget(self.key_box)
        self.key_toggle.setChecked(bool(s.value(_KEY_OPEN_KEY, False, type=bool)))
        self._show_key(self.key_toggle.isChecked())
        self._update_legend()
        self.setStyleSheet(rs.RAIL_QSS)

    # ---- pages and the step list ------------------------------------------------

    def _page(self, i: int) -> None:
        self.pages.setCurrentIndex(i)

    def _page_shown(self, i: int) -> None:
        if self.seg.current() != i:
            self.seg.set_current(i)
        if i == self.PAGE_ALL and self.annotations.stale:
            self.annotations.fill()
        if i == self.PAGE_CHECK and self.checks.stale:
            self.checks.fill()

    def _queue_changed(self, _i: int) -> None:
        QSettings().setValue(_QUEUE_KEY, self.queue.currentData())
        self.editor.update_position()

    def set_queue(self, key: str) -> None:
        k = self.queue.findData(key)
        if k >= 0 and k != self.queue.currentIndex():
            self.queue.setCurrentIndex(k)

    def review_changed(self) -> None:
        """The To check list moved on (checked more genes, or after an edit)."""
        review = self.editor.review
        n = review.count()
        self.seg.set_text(self.PAGE_CHECK, f"To check · {n:,}" if n else "To check")
        if self.pages.currentIndex() == self.PAGE_CHECK:
            if review.busy:
                self.checks.update_progress()
                self.checks.stale = True
            else:
                self.checks.fill()
        else:
            self.checks.stale = True
        if not review.busy:
            self.editor.update_position()

    def _fill_more(self, menu: QMenu) -> None:
        menu.clear()
        e = self.editor
        e._update_actions()
        e._add(menu, "save", "save_as", "export", "", "paste", "", "problem", "")
        copy = menu.addMenu("Copy sequence")
        for label, kind in (("Genomic", "genomic"), ("cDNA (spliced)", "exon"),
                            ("CDS", "cds"), ("Protein", "protein")):
            copy.addAction(label, lambda k=kind: e.copy_sequence(k))
        copy.setEnabled(self.copy.isEnabled())
        menu.addSeparator()
        act = menu.addAction("Check every gene again", e.recheck)
        act.setEnabled(e.track() is not None)

    def _show_key(self, on: bool) -> None:
        self.key_toggle.setText(("▾ " if on else "▸ ") + "Splice rules and colour key")
        self.key_box.setVisible(on)
        QSettings().setValue(_KEY_OPEN_KEY, bool(on))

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

    def _history_rows(self, track, gene_id: str) -> None:
        for k, edit in reversed(track.doc.gene_history(gene_id)):
            item = QListWidgetItem(f"{edit.time[11:16] or '—'}  {edit.label}")
            item.setToolTip(edit.time)
            item.setData(Qt.ItemDataRole.UserRole, k)
            self.history.addItem(item)

    def _fill(self, track, fetch, support) -> None:
        got = track.primary() if track is not None else None
        self.undo.setEnabled(bool(track and track.doc.can_undo()))
        self.redo.setEnabled(bool(track and track.doc.can_redo()))
        self.save.setEnabled(bool(track and track.doc.unsaved))
        self.copy.setEnabled(got is not None)
        n = track.doc.unsaved if track is not None else 0
        self.unsaved.setText(f"{n} unsaved" if n else "")
        if track is not None:
            self.status.setText(f"{n} change{'' if n == 1 else 's'} not in the file yet"
                                if n else f"Saved in {track.path.name}")
        self.issues.clear()
        self.exons.setRowCount(0)
        self.history.clear()
        self.fixes.clear()
        self.evidence.clear()
        rs.set_chip(self.state_chip, "", "")
        if track is not None:
            if self.pages.currentIndex() == self.PAGE_ALL:
                self.annotations.fill()
            else:
                self.annotations.stale = True
        gsel = track.doc.genes.get(track.genes_sel[0]) \
            if got is None and track is not None and track.genes_sel else None
        show = got is not None
        for w in (self.exons, self.approve, self.review, self.evidence):
            w.setVisible(show)
        if got is not None:
            self._history_rows(track, got[0].id)
        elif gsel is not None:
            self._history_rows(track, gsel.id)
        _fit_list(self.history, 90)
        for w in (self.history_label, self.history, self.revert):
            w.setVisible(bool(self.history.count()))
        if gsel is not None:
            self.issues.hide()
            self.fixes.hide()
            self.approve.setEnabled(False)
            self.review.setEnabled(False)
            self.title.setText(f"<b>{gsel.name}</b> (gene)")
            k = len(gsel.transcripts)
            self.sub.setText(f"{gsel.seqid}:{gsel.start + 1:,}–{gsel.end:,} ({gsel.strand})"
                             f" · {gsel.kind} · {k} transcript{'' if k == 1 else 's'}: "
                             + ", ".join(x.name for x in gsel.transcripts))
            return
        if got is None:
            self.title.setText("No gene selected")
            self.sub.setText("Click a transcript on the editing track, or step with ‹ ›. "
                             "Alt+drag an exon edge to move it; right-click for the rest.")
            self.issues.hide()
            self.fixes.hide()
            self.approve.setEnabled(False)
            self.review.setEnabled(False)
            return
        self.approve.setEnabled(True)
        self.review.setEnabled(True)
        g, t = got
        if t.tag:
            rs.set_chip(self.state_chip, t.tag, _tag_color(t.tag))
        n = sum(e - s for s, e in t.cds)
        gene = g.name if t.name == g.name else f"{g.name} · "
        who = gm.unescape(g.attrs.get("last_curator", ""))
        when = gm.unescape(g.attrs.get("last_edited", ""))
        self.sub.setText((f"{g.name} · " if gene.endswith("· ") else "")
                         + f"{g.seqid}:{t.start + 1:,}–{t.end:,} ({t.strand}) · "
                         f"{len(t.exons)} exon{'' if len(t.exons) == 1 else 's'} · "
                         + (f"CDS {n:,} bp" if t.cds else "no CDS")
                         + (f"\nLast changed by {who}" + (f", {when}" if when else "")
                            if who else ""))
        others = [x for x in g.transcripts if x.id != t.id]
        span = (t.start, t.end)
        edges = self.editor.canvas.evidence_edges(*span, strand=t.strand)
        ev = gm.review(t, others, support, edges)
        self.evidence.setText(ev.text())
        blue = _dot_icon(rs.ACCENT)
        for fix in ev.suggestions:
            item = QListWidgetItem(blue, fix.text)
            item.setData(Qt.ItemDataRole.UserRole, fix.start)
            item.setData(Qt.ItemDataRole.UserRole + 1, fix)
            self.fixes.addItem(item)
        self.fixes.setVisible(bool(ev.suggestions))
        want = allowed_canonical_sites()
        found = gm.check_transcript(t, fetch, support, allowed=want)
        self.issues.setVisible(bool(found))
        from genomeflow.widgets.gene_review import issue_kind

        for issue in found:
            item = QListWidgetItem(_dot_icon(_KIND_COLOR[issue_kind(issue.text)]),
                                   issue.text)
            item.setData(Qt.ItemDataRole.UserRole, issue.pos)
            self.issues.addItem(item)
        # track name is red on any failing check; mirror that in the panel title
        mark = (f" <span style='color:{rs.RED}; font-size:small'>· {len(found)} to fix</span>"
                if found else f" <span style='color:{rs.GREEN}'>✓</span>")
        self.title.setText((f"<b style='color:{rs.RED}'>{t.name}</b>" if found
                            else f"<b>{t.name}</b>") + mark)
        sites = ({(x.start, x.end): x for x in gm.splice_sites(t, fetch, allowed=want)}
                 if fetch else {})
        parts = t.parts()
        self.exons.setRowCount(len(parts))
        red = QBrush(QColor(rs.RED))
        for r, (s, e) in enumerate(parts):
            intron = None
            if r + 1 < len(parts):
                nxt = parts[r + 1]
                intron = (nxt[1], s) if t.strand == "-" else (e, nxt[0])
            text = ""
            bad = False
            if intron is not None:
                site = sites.get(intron)
                text = f"{site.donor}–{site.acceptor}" if site else f"{intron[1] - intron[0]:,}"
                bad = bool(site and not site.canonical)
                if support is not None:
                    reads = support.get(intron, 0)
                    text += f" · {reads:,}"
                    bad = bad or not reads
            for c, value in enumerate((f"{s + 1}", f"{e}", f"{e - s:,}", text)):
                item = QTableWidgetItem(value)
                if c >= 2:
                    item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                if c == 3 and bad:
                    item.setForeground(red)
                self.exons.setItem(r, c, item)
        self.exons.setFixedHeight(min(150, 26 + 20 * max(1, len(parts))))
        for w in (self.issues, self.fixes):
            _fit_list(w)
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


_QUEUE_KEY = "gene_editor/step_through"
_KEY_OPEN_KEY = "gene_editor/colour_key_open"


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
        from genomeflow.widgets.gene_review import GeneReview

        self.review = GeneReview(self)
        self.panel = GenePanel(self)
        self.review.changed.connect(self.panel.review_changed)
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
        section.right.addWidget(self.team_panel.more)
        section.content.addWidget(self.team_panel)

    def attach(self, section) -> None:
        """Show the editor in a section of the navigator rail. It takes the rail's width
        and never asks for more (the tables scroll instead)."""
        from PySide6.QtWidgets import QSizePolicy

        self.section = section
        p = self.panel
        ignored = QSizePolicy.Policy.Ignored
        for w in (p, p.pages, p.exons, p.issues, p.fixes, p.history, p.annotations,
                  p.annotations.table, p.checks, p.title, p.sub, p.evidence, p.status,
                  p.seg, p.queue):
            w.setSizePolicy(ignored, w.sizePolicy().verticalPolicy())
            w.setMinimumWidth(0)
        for b in (p.approve, p.review, p.undo, p.redo, p.save):
            b.setMinimumWidth(0)
            b.setSizePolicy(ignored, b.sizePolicy().verticalPolicy())
        p.unsaved.setFont(section.head.font())
        p.unsaved.setFixedHeight(section.HEAD_H)
        section.right.addWidget(p.unsaved)
        section.right.addWidget(p.more)
        section.content.addWidget(p)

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
        if track is not None and getattr(track, "hover_rows", None) is None:
            # the hover card of the editing track: who changed what in the gene
            track.hover_rows = lambda item, t=track: self.team.hover_rows(t, item)
        self._update_actions()
        self.review.schedule()
        self.update_position()
        self.update_progress()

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
        mode = str(self.panel.queue.currentData() or "all")
        if mode == "all":
            self.jump_transcript(1)
        else:
            self.step_queue(1, mode)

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
        if not self._show_sequence_of(t, g.seqid):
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

    def copy_track_item_sequence(self, item, kind: str) -> None:
        """Clipboard FASTA for a normal GFF/BED feature (same kinds as Copy sequence)."""
        fetch = self._fetch()
        if fetch is None or item is None:
            return
        name = item.name or item.info.get("ID") or item.info.get("_tid") or "feature"
        if kind == "genomic":
            seq = fetch(item.start, item.end)
            seq = gm.reverse_complement(seq) if item.strand == "-" else seq
        else:
            parts = ([(s, e) for s, e in item.thick] if kind in ("cds", "protein")
                     else [(s, e) for s, e, *_q in (item.blocks or [])])
            if not parts and kind in ("cds", "protein"):
                return
            if not parts:
                parts = [(item.start, item.end)]
            seq = "".join(fetch(s, e) for s, e in sorted(parts))
            seq = gm.reverse_complement(seq) if item.strand == "-" else seq
            if kind == "protein":
                seq = gm.translate(seq)
        QGuiApplication.clipboard().setText(f">{name}\n{seq}\n")

    def _add_get_sequence_menu(self, menu: QMenu, item) -> None:
        """Copy sequence submenu on a normal GFF feature (mirrors the editing track)."""
        copy = menu.addMenu("Copy sequence")
        copy.addAction("Genomic",
                       lambda: self.copy_track_item_sequence(item, "genomic"))
        # Gene bars have no exons; transcripts get the same four options as editing
        if item.blocks or item.thick:
            for label, kind in (("cDNA (spliced)", "exon"), ("CDS", "cds"),
                                ("Protein", "protein")):
                copy.addAction(label,
                               lambda k=kind: self.copy_track_item_sequence(item, k))

    def _seq_rank(self, t) -> dict:
        """Sequence -> its place in the genome (the order of the sequence list), for
        stepping from one sequence to the next."""
        names = [str(self.owner._contig.itemData(i)) for i in range(self.owner._contig.count())] \
            if hasattr(self.owner, "_contig") else []
        rank = {n: i for i, n in enumerate(names)}
        out = {}
        for k, s in enumerate(t.doc.seqids()):
            r = rank.get(s)
            if r is None and names:
                m = gt.match_chrom(names, s)
                r = rank.get(m) if m else None
            out[s] = r if r is not None else len(names) + k
        return out

    def _gene_order(self, t) -> list:
        """Every gene of the track along the genome, sequence by sequence."""
        key = (id(t), id(t.doc), t.revision)
        if getattr(self, "_order_key", None) != key:
            rank = self._seq_rank(t)
            seqs = sorted(t.doc.seqids(), key=lambda s: rank.get(s, 1 << 30))
            self._order = [g for s in seqs for g in t.doc.genes_on(s)]
            self._order_index = {g.id: i for i, g in enumerate(self._order)}
            self._order_keys = [(rank.get(g.seqid, 1 << 30), g.start) for g in self._order]
            self._rank = rank
            self._order_key = key
            self._queues = {}
        return self._order

    def _queue(self, t, mode: str) -> list[int]:
        """Places in ``_gene_order`` of the genes ‹ › step through."""
        order = self._gene_order(t)
        key = (mode, self.review.version if mode == "check" else 0)
        got = self._queues.get(key)
        if got is None:
            if mode == "check":
                flagged = self.review.flags
                got = [i for i, g in enumerate(order) if g.id in flagged]
            elif mode == "open":
                done = ("Approved", "Finished")
                got = [i for i, g in enumerate(order)
                       if any(x.tag not in done for x in g.transcripts)]
            else:
                got = list(range(len(order)))
            self._queues = {k: v for k, v in self._queues.items() if k[0] != mode}
            self._queues[key] = got
        return got

    def _current_place(self, t) -> float | None:
        """Where stepping starts: the selected gene, else the middle of the view."""
        order = self._gene_order(t)
        gid = t.genes_sel[0] if t.genes_sel else (t.primary()[0].id if t.primary() else None)
        if gid in self._order_index:
            return float(self._order_index[gid])
        m = self.canvas.model
        span = self.canvas.visible_span() if m is not None else None
        if m is None or span is None or not order:
            return None
        from bisect import bisect_left

        here = (self._rank.get(t.seqid_for(m.ref_id), -1), (span[0] + span[1]) // 2)
        return bisect_left(self._order_keys, here) - 0.5

    def step_queue(self, step: int, mode: str | None = None) -> bool:
        """‹ / ›: the previous or next gene of the list chosen in the panel (all genes,
        the ones to check, the ones not approved), across sequences."""
        from bisect import bisect_left, bisect_right

        t = self.track()
        if t is None:
            return False
        mode = mode or str(self.panel.queue.currentData() or "all")
        if mode == "check":
            self.review.schedule()
            self.review.finish_now()
        order = self._gene_order(t)
        queue = self._queue(t, mode)
        here = self._current_place(t)
        if here is None:
            k = 0 if step > 0 else len(queue) - 1
        elif step > 0:
            k = bisect_right(queue, here)
        else:
            k = bisect_left(queue, here) - 1
        if not queue or not 0 <= k < len(queue):
            last = {"check": "to check", "open": "not approved"}.get(mode, "")
            self.panel.position.setText(
                ("No more " + (last + " " if last else "") + "genes") if step > 0
                else "This is the first")
            return False
        g = order[queue[k]]
        tid = None
        if mode == "check":
            flags = self.review.flags.get(g.id) or []
            tid = flags[0].tid if flags else None
        elif mode == "open":
            tid = next((x.id for x in g.transcripts
                        if x.tag not in ("Approved", "Finished")), None)
        self._show_gene(t, g, tid)
        return True

    def update_position(self) -> None:
        """"3 / 120" beside the step list: where the selected gene is in it."""
        t = self.track()
        p = self.panel
        if t is None:
            p.position.setText("")
            return
        mode = str(p.queue.currentData() or "all")
        if mode == "check" and self.review.busy:
            p.position.setText("checking…")
            return
        queue = self._queue(t, mode)
        here = self._current_place(t)
        n = len(queue)
        if here is not None and here == int(here):
            from bisect import bisect_left

            k = bisect_left(queue, int(here))
            if k < n and queue[k] == int(here):
                p.position.setText(f"{k + 1:,} / {n:,}")
                return
        p.position.setText(f"{n:,}" if n else "none")

    DONE_TAGS = ("Approved", "Finished")

    def progress_counts(self, t=None) -> dict:
        """Genes checked (every transcript Approved or Finished) out of all, who did
        them (the curator stamped on the gene), and the count the team started from."""
        t = t or self.track()
        if t is None:
            return {}
        key = (id(t.doc), t.revision)
        got = self._progress.get(key) if hasattr(self, "_progress") else None
        if got is None:
            done, by = 0, {}
            for g in t.doc.genes.values():
                if g.transcripts and all(x.tag in self.DONE_TAGS for x in g.transcripts):
                    done += 1
                    who = gm.unescape(g.attrs.get("last_curator", "")) or "no name"
                    by[who] = by.get(who, 0) + 1
            got = {"done": done, "total": len(t.doc.genes), "by": by}
            self._progress = {key: got}
        out = dict(got)
        start = self.team.start_count(t) if hasattr(self, "team") else None
        if start:
            out["start"] = start
            out["confirmed"] = self.team.confirmed_count(t)
        return out

    def update_progress(self) -> None:
        p = self.panel
        got = self.progress_counts()
        if not got:
            p.progress.set_counts(0, 0)
            p.progress.setVisible(False)
            return
        p.progress.setVisible(True)
        p.progress.set_counts(got["done"], got["total"], got.get("confirmed"))
        lines = ["A gene counts as checked when each of its transcripts is Approved "
                 "(or Finished). Click to step through the genes left."]
        if got.get("confirmed") is not None:
            lines.append(f"{got['confirmed']:,} are confirmed by a manager: those make "
                         "the team's official result.")
        if got.get("start"):
            lines.append(f"The team started with {got['start']:,} genes; "
                         f"there are {got['total']:,} now.")
        if got["by"]:
            lines.append("Checked by: " + ", ".join(
                f"{who} {n:,}" for who, n in sorted(got["by"].items(),
                                                    key=lambda kv: -kv[1])))
        p.hints.bind(p.progress, *lines)

    def check_picked(self, tid: str) -> None:
        """A row of the To check list: go there, and let › continue down that list."""
        self.panel.set_queue("check")
        self.go_to_transcript(tid)
        self.panel.pages.setCurrentIndex(self.panel.PAGE_GENE)

    def recheck(self) -> None:
        self.review._key = None
        self.review.schedule()

    def _show_sequence_of(self, t, seqid: str) -> bool:
        """Bring the gene's sequence on screen (another chromosome / scaffold)."""
        c = self.canvas
        if c.model is not None and t.seqid_for(c.model.ref_id) == seqid:
            return True
        owner = self.owner
        names = [str(owner._contig.itemData(i)) for i in range(owner._contig.count())]
        name = seqid if seqid in names else gt.match_chrom(names, seqid)
        if not name:
            return False
        owner._contig.setCurrentIndex(names.index(name))
        return c.model is not None and t.seqid_for(c.model.ref_id) == seqid

    def _show_gene(self, t, g, tid: str | None = None) -> None:
        if not self._show_sequence_of(t, g.seqid):
            return
        tid = tid or g.transcripts[0].id
        tr = next((x for x in g.transcripts if x.id == tid), g.transcripts[0])
        a, b = (g.start, g.end) if tid == g.transcripts[0].id else (tr.start, tr.end)
        pad = max(200, int((b - a) * VIEW_PAD))
        self.canvas.show_range(max(0, a - pad), b + pad)
        t.select(tr.id)
        self.canvas.viewport().update()
        self.refresh()

    def _go_to_gene(self, t, g) -> None:
        self._show_gene(t, g)

    def _anchor(self, t) -> int:
        got = t.primary()
        if got is not None:
            return got[0].start
        span = self.canvas.visible_span()
        return span[0] if span else 0

    def next_gene(self, step: int = 1) -> None:
        self.step_queue(step, "all")

    def next_problem(self) -> None:
        """The next gene with something to look at, on any sequence."""
        self.step_queue(1, "check")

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
        copy = menu.addMenu("Copy sequence")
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
        copy = menu.addMenu("Copy sequence")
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
                if tid is None and "_history" in it.info:
                    # an earlier version of the gene (Team: Show history models)
                    self.team.fill_history_menu(menu, t, it)
                    return True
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
                if gid and self.team.repo(t) is not None:
                    showing = gid in t.__dict__.get("history_models", {})
                    menu.addAction("Hide history models" if showing
                                   else "Show history models",
                                   lambda g=gid: self.team.toggle_history_models(t, g))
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
        if t.kind == gt.KIND_ANNOTATION and hits:
            # Same Copy sequence as the editing track (genomic / cDNA / CDS / protein)
            self._add_get_sequence_menu(menu, hits[0])
            menu.addSeparator()
        # Reads / alignments can seed a new gene; a normal GFF is not offered as
        # "New gene from …" (Edit gene models is the way into curation).
        if hits and self.tracks() and t.kind != gt.KIND_ANNOTATION:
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
