"""Find a genome: a search box over every genome UCSC offers (``genome_catalog``),
shown in File › Open genome from the web under the Common genomes cards.

The list is read on a worker when the window opens (from the web cache after the
first time); typing filters it; a double-click (or Return) picks one."""

from __future__ import annotations

from PySide6.QtCore import QThread, QTimer, Signal
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QHeaderView,
    QLabel,
    QLineEdit,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from genomebrowser.backends import genome_catalog as gc

SHOWN = 200                      # results listed at most

_entries: list[gc.Entry] | None = None   # read once per run
_notes: list[str] = []
_loader = None                   # the last _Loader (kept: never destroyed running)


class _Loader(QThread):
    done = Signal(object, object)

    def run(self) -> None:
        try:
            entries, notes = gc.load()
        except Exception as exc:  # noqa: BLE001 - shown under the box
            entries, notes = [], [str(exc) or type(exc).__name__]
        self.done.emit(entries, notes)


class GenomeFinder(QWidget):
    picked = Signal(object)          # gc.Entry

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)
        self.box = QLineEdit(self)
        self.box.setClearButtonEnabled(True)
        self.box.setPlaceholderText("Search all UCSC and GenArk genomes: a name, "
                                    "species, assembly or accession")
        self.box.setToolTip("Every genome of the UCSC Genome Browser and its GenArk "
                            "collection (about 55,000 assemblies). Try: zebrafish, "
                            "Arabidopsis, GRCm39, GCF_000001735.4")
        self.box.textChanged.connect(lambda _t: self._timer.start())
        lay.addWidget(self.box)
        self.status = QLabel("", self)
        self.status.setStyleSheet("color: #888; font-size: 11px;")
        self.status.setWordWrap(True)
        lay.addWidget(self.status)
        self.results = QTreeWidget(self)
        self.results.setHeaderLabels(["Genome", "Species", "Assembly", "From"])
        self.results.setRootIsDecorated(False)
        self.results.setUniformRowHeights(True)
        self.results.setFixedHeight(180)
        self.results.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.results.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.results.setTextElideMode(Qt.TextElideMode.ElideRight)
        head = self.results.header()
        head.setStretchLastSection(False)
        head.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(2, QHeaderView.ResizeMode.Interactive)
        head.setSectionResizeMode(3, QHeaderView.ResizeMode.Interactive)
        head.resizeSection(2, 120)
        head.resizeSection(3, 128)
        self.results.itemDoubleClicked.connect(lambda it, _c: self._pick(it))
        self.results.hide()
        lay.addWidget(self.results)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(150)
        self._timer.timeout.connect(self._search)
        if _entries is None:
            global _loader
            self.status.setText("Getting the list of genomes…")
            # one loader for the run, owned by no window: closing the window while
            # it reads must not destroy a running thread
            if _loader is None or not _loader.isRunning():
                _loader = _Loader()
                _loader.start()
            _loader.done.connect(self._loaded)
        else:
            self._show_count()

    # ------------------------------------------------------------------ list
    def _loaded(self, entries, notes) -> None:
        global _entries, _notes
        try:
            if entries:
                _entries, _notes = entries, list(notes)
            else:
                _notes = list(notes)
            self._show_count()
            self._search()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _show_count(self) -> None:
        if _entries:
            text = f"{len(_entries):,} genomes"
            if _notes:
                text += ". Not read: " + "; ".join(_notes)
            self.status.setText(text)
            self.status.setStyleSheet("color: #888; font-size: 11px;")
        else:
            self.status.setText("The list of genomes could not be read. "
                                + "; ".join(_notes))
            self.status.setStyleSheet("color: #c0392b; font-size: 11px;")

    def _search(self) -> None:
        try:
            text = self.box.text().strip()
            self.results.clear()
            if not text or not _entries:
                self.results.hide()
                if _entries is not None:
                    self._show_count()
                return
            hits = gc.search(_entries, text, limit=SHOWN + 1)
            items = []
            for e in hits[:SHOWN]:
                src = (f"UCSC {e.key}" if e.source == "ucsc"
                       else f"GenArk {e.group}".strip())
                it = QTreeWidgetItem([e.name, e.scientific, e.assembly, src])
                it.setData(0, Qt.ItemDataRole.UserRole, e)
                tip = f"{e.title()}\n{e.detail()}\n\nDouble-click to open it"
                for c in range(4):
                    it.setToolTip(c, tip)
                if e.legacy:
                    for c in range(4):
                        it.setForeground(c, Qt.GlobalColor.gray)
                items.append(it)
            self.results.addTopLevelItems(items)
            more = len(hits) > SHOWN
            self.status.setText("No genome matches." if not hits else
                                f"{SHOWN}+ matches; type more to narrow them" if more
                                else f"{len(hits)} match{'es' if len(hits) > 1 else ''}"
                                     "; double-click one to open it")
            shown = not self.results.isHidden()
            self.results.setVisible(bool(hits))
            if hits:
                self.results.setCurrentItem(self.results.topLevelItem(0))
            if shown != bool(hits):
                QTimer.singleShot(0, self._fit_window)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _fit_window(self) -> None:
        try:
            w = self.window()
            if w.layout() is not None:
                w.layout().invalidate()
            if hasattr(w, "fit"):
                w.fit()
            else:
                w.adjustSize()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def _pick(self, item: QTreeWidgetItem) -> None:
        e = item.data(0, Qt.ItemDataRole.UserRole)
        if e is not None:
            self.picked.emit(e)

    def has_focus(self) -> bool:
        return self.box.hasFocus() or self.results.hasFocus()

    def current(self) -> gc.Entry | None:
        it = self.results.currentItem()
        if it is None or self.results.isHidden() or not self.box.text().strip():
            return None
        return it.data(0, Qt.ItemDataRole.UserRole)
