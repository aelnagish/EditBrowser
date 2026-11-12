"""The left sidebar of the browser window: the genomes open in this window (each with
its tracks), genomes used before, and a file browser.

Genomes
    one row per open genome (a tab of the window); its tracks are listed under it.
    Click a genome to bring its tab forward, click a track to select it. Drop a FASTA
    or a session here to open it; drop track files on a genome to add them to it.
    Genomes used before, but not open now, follow under "Recent".

Files
    a folder on disk. Drag a track file onto the view to add it as a track;
    double-click a FASTA (or a ``.rvgb`` session) to open it as a genome in a new tab,
    or a track file to add it to the genome in view.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from PySide6.QtCore import QDir, QModelIndex, QSettings, QSize, Qt, Signal
from PySide6.QtGui import QFont, QPalette
from PySide6.QtWidgets import (
    QAbstractItemView,
    QFileDialog,
    QFileSystemModel,
    QHBoxLayout,
    QLabel,
    QMenu,
    QSizePolicy,
    QSplitter,
    QToolButton,
    QTreeView,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

FASTA_SUFFIXES = (".fa", ".fasta", ".fna", ".fas", ".fsa")
SESSION_SUFFIX = ".rvgb"
_ROOT_KEY = "genome_browser/files_root"
_ALL_FILES_KEY = "genome_browser/files_show_all"

# what the Files list shows unless "Show all files" is on
_NAME_FILTERS = [
    *(f"*{s}" for s in FASTA_SUFFIXES), f"*{SESSION_SUFFIX}",
    "*.gff", "*.gff3", "*.gtf", "*.bed", "*.gz", "*.bgz",
    "*.vcf", "*.bcf", "*.paf", "*.sam", "*.bam", "*.cram",
    "*.bw", "*.bigwig", "*.bedgraph", "*.bdg",
    "*.outfmt6", "*.m8", "*.blast", "*.blastn", "*.tsv", "*.tab", "*.txt",
]

# item data roles of the Genomes tree
_KIND = Qt.ItemDataRole.UserRole          # "genome" | "track" | "recent" | "group"
_KEY = Qt.ItemDataRole.UserRole + 1       # genome: tab key; track: (tab key, index)
_PATH = Qt.ItemDataRole.UserRole + 2      # file on disk


def is_fasta(path: Path) -> bool:
    return Path(path).name.lower().endswith(FASTA_SUFFIXES)


def is_session(path: Path) -> bool:
    return Path(path).suffix.lower() == SESSION_SUFFIX


def is_genome_file(path: Path) -> bool:
    return is_fasta(path) or is_session(path)


def is_track_file(path: Path) -> bool:
    from genomeflow.backends import genome_tracks as gt

    path = Path(path)
    return path.is_file() and not is_genome_file(path) and gt.track_kind_for(path) is not None


def _local_paths(mime) -> list[Path]:
    if not mime.hasUrls():
        return []
    return [Path(u.toLocalFile()) for u in mime.urls()
            if u.isLocalFile() and Path(u.toLocalFile()).is_file()]


@dataclass
class GenomeEntry:
    """One open genome, as the sidebar shows it."""

    key: object                    # identifies the tab (its panel)
    name: str                      # the FASTA's file name
    session: Path
    reference: Path
    loaded: bool = True
    current: bool = False
    tracks: list[tuple[str, bool, str]] = field(default_factory=list)  # name, shown, path


def _section_label(text: str, parent: QWidget) -> QLabel:
    label = QLabel(text.upper(), parent)
    f = QFont(label.font())
    f.setBold(True)
    f.setPointSizeF(max(8.0, f.pointSizeF() - 2))
    f.setLetterSpacing(QFont.SpacingType.PercentageSpacing, 108)
    label.setFont(f)
    label.setForegroundRole(QPalette.ColorRole.PlaceholderText)
    return label


def _small_button(text: str, tip: str, parent: QWidget) -> QToolButton:
    b = QToolButton(parent)
    b.setText(text)
    b.setToolTip(tip)
    b.setAutoRaise(True)
    return b


class _GenomesTree(QTreeWidget):
    """The Genomes list; takes FASTA / session drops (open) and track drops (add)."""

    genomeFilesDropped = Signal(list)              # FASTA / .rvgb paths
    trackFilesDropped = Signal(object, list)       # tab key (or None), track paths

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setAcceptDrops(True)
        self.setDragDropMode(QAbstractItemView.DragDropMode.DropOnly)

    def _wanted(self, mime) -> bool:
        return any(is_genome_file(p) or is_track_file(p) for p in _local_paths(mime))

    def dragEnterEvent(self, event) -> None:  # noqa: N802
        if self._wanted(event.mimeData()):
            event.acceptProposedAction()
        else:
            event.ignore()

    def dragMoveEvent(self, event) -> None:  # noqa: N802
        if self._wanted(event.mimeData()):
            event.acceptProposedAction()
        else:
            event.ignore()

    def dropEvent(self, event) -> None:  # noqa: N802
        paths = _local_paths(event.mimeData())
        genomes = [p for p in paths if is_genome_file(p)]
        tracks = [p for p in paths if is_track_file(p)]
        if not genomes and not tracks:
            event.ignore()
            return
        event.acceptProposedAction()
        if genomes:
            self.genomeFilesDropped.emit(genomes)
        if tracks:
            item = self.itemAt(event.position().toPoint())
            key = None
            while item is not None:
                if item.data(0, _KIND) == "genome":
                    key = item.data(0, _KEY)
                    break
                item = item.parent()
            self.trackFilesDropped.emit(key, tracks)


class WorkspaceSidebar(QWidget):
    """Genomes (open + recent, with their tracks) above a file browser."""

    genomeActivated = Signal(object)          # tab key: bring that genome forward
    genomeCloseRequested = Signal(object)     # tab key
    trackActivated = Signal(object, int)      # tab key, track index
    trackShowRequested = Signal(object, int, bool)   # tab key, track index, shown
    trackRemoveRequested = Signal(object, int)       # tab key, track index
    openGenomeRequested = Signal(object)      # Path of a FASTA or a session
    addTracksRequested = Signal(object, list)  # tab key (None: genome in view), paths

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("WorkspaceSidebar")
        self.setMinimumWidth(160)
        self._entries: list[GenomeEntry] = []
        self._recent: list[tuple[Path, Path]] = []
        self._collapsed: set[str] = set()    # genomes whose track list is folded

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)
        self.splitter = QSplitter(Qt.Orientation.Vertical, self)
        self.splitter.setChildrenCollapsible(False)
        outer.addWidget(self.splitter)

        # ---- Genomes
        top = QWidget(self.splitter)
        tl = QVBoxLayout(top)
        tl.setContentsMargins(8, 6, 4, 2)
        tl.setSpacing(2)
        head = QHBoxLayout()
        head.setSpacing(2)
        head.addWidget(_section_label("Genomes", top))
        head.addStretch(1)
        self.open_btn = _small_button("+", "Open a genome (FASTA or session) in a new tab",
                                      top)
        self.open_btn.clicked.connect(lambda: self.openGenomeRequested.emit(None))
        head.addWidget(self.open_btn)
        tl.addLayout(head)
        self.genomes = _GenomesTree(top)
        self.genomes.setObjectName("SidebarGenomes")
        self.genomes.setHeaderHidden(True)
        self.genomes.setColumnCount(2)
        self.genomes.setRootIsDecorated(True)
        self.genomes.setIndentation(14)
        self.genomes.setUniformRowHeights(True)
        self.genomes.setFrameShape(QTreeWidget.Shape.NoFrame)
        self.genomes.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.genomes.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.genomes.header().setStretchLastSection(False)
        self.genomes.header().setSectionResizeMode(
            0, self.genomes.header().ResizeMode.Stretch)
        self.genomes.header().setSectionResizeMode(
            1, self.genomes.header().ResizeMode.ResizeToContents)
        self.genomes.itemClicked.connect(self._on_genome_item)
        self.genomes.itemActivated.connect(self._on_genome_item)
        self.genomes.itemExpanded.connect(lambda it: self._fold(it, False))
        self.genomes.itemCollapsed.connect(lambda it: self._fold(it, True))
        self.genomes.customContextMenuRequested.connect(self._genome_menu)
        self.genomes.genomeFilesDropped.connect(
            lambda ps: [self.openGenomeRequested.emit(p) for p in ps])
        self.genomes.trackFilesDropped.connect(self.addTracksRequested)
        tl.addWidget(self.genomes, 1)

        # ---- Files
        bottom = QWidget(self.splitter)
        bl = QVBoxLayout(bottom)
        bl.setContentsMargins(8, 4, 4, 2)
        bl.setSpacing(2)
        head = QHBoxLayout()
        head.setSpacing(2)
        head.addWidget(_section_label("Files", bottom))
        head.addStretch(1)
        self.up_btn = _small_button("↑", "Parent folder", bottom)
        self.up_btn.clicked.connect(self._go_up)
        head.addWidget(self.up_btn)
        self.folder_btn = _small_button("…", "Choose folder", bottom)
        self.folder_btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.folder_menu = QMenu(self.folder_btn)
        self.folder_menu.aboutToShow.connect(self._fill_folder_menu)
        self.folder_btn.setMenu(self.folder_menu)
        head.addWidget(self.folder_btn)
        bl.addLayout(head)
        self.folder_label = QLabel(bottom)
        self.folder_label.setSizePolicy(QSizePolicy.Policy.Ignored,
                                        QSizePolicy.Policy.Preferred)
        self.folder_label.setForegroundRole(QPalette.ColorRole.PlaceholderText)
        f = QFont(self.folder_label.font())
        f.setPointSizeF(max(8.0, f.pointSizeF() - 1.5))
        self.folder_label.setFont(f)
        bl.addWidget(self.folder_label)

        self.fs_model = QFileSystemModel(self)
        self.fs_model.setFilter(QDir.Filter.AllDirs | QDir.Filter.Files
                                | QDir.Filter.NoDotAndDotDot)
        self.fs_model.setNameFilterDisables(False)       # hide, not grey out
        self.fs_model.setReadOnly(True)
        self.files = QTreeView(bottom)
        self.files.setObjectName("SidebarFiles")
        self.files.setModel(self.fs_model)
        self.files.setHeaderHidden(True)
        for col in (1, 2, 3):                            # size, type, date
            self.files.hideColumn(col)
        self.files.setFrameShape(QTreeView.Shape.NoFrame)
        self.files.setIndentation(14)
        self.files.setUniformRowHeights(True)
        self.files.setIconSize(QSize(14, 14))
        self.files.setDragEnabled(True)
        self.files.setDragDropMode(QAbstractItemView.DragDropMode.DragOnly)
        self.files.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.files.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.files.doubleClicked.connect(self._on_file_double_clicked)
        self.files.customContextMenuRequested.connect(self._file_menu)
        bl.addWidget(self.files, 1)
        hint = QLabel("Drag onto the view → track · double-click a FASTA → genome", bottom)
        hint.setWordWrap(True)
        hint.setFont(f)
        hint.setForegroundRole(QPalette.ColorRole.PlaceholderText)
        bl.addWidget(hint)

        self.splitter.setStretchFactor(0, 1)
        self.splitter.setStretchFactor(1, 1)
        self.set_show_all(QSettings().value(_ALL_FILES_KEY, False, type=bool))
        root = QSettings().value(_ROOT_KEY, "")
        self._root: Path | None = None
        if root and Path(root).is_dir():
            self.set_root(Path(root), remember=False)

    # ------------------------------------------------------------------ genomes

    def set_genomes(self, entries: list[GenomeEntry],
                    recent: list[tuple[Path, Path]] | None = None) -> None:
        """Rebuild the Genomes list: the open genomes (their tracks under them), then
        ``recent`` (session, reference) pairs not open now."""
        self._entries = list(entries)
        if recent is not None:
            self._recent = list(recent)
        tree = self.genomes
        tree.setUpdatesEnabled(False)
        tree.clear()
        bold = QFont(tree.font())
        bold.setBold(True)
        current_item = None
        for e in self._entries:
            it = QTreeWidgetItem(tree, [e.name, "" if e.loaded else "idle"])
            it.setData(0, _KIND, "genome")
            it.setData(0, _KEY, e.key)
            it.setData(0, _PATH, str(e.reference))
            it.setToolTip(0, f"{e.reference}\nSession: {e.session.name}")
            it.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
                        | Qt.ItemFlag.ItemIsDropEnabled)
            if e.current:
                it.setFont(0, bold)
                current_item = it
            if e.loaded:
                it.setText(1, str(len(e.tracks)) if e.tracks else "")
                it.setTextAlignment(1, Qt.AlignmentFlag.AlignRight)
            for i, (name, shown, path) in enumerate(e.tracks):
                child = QTreeWidgetItem(it, [name])
                child.setData(0, _KIND, "track")
                child.setData(0, _KEY, (e.key, i))
                child.setData(0, _PATH, path)
                child.setToolTip(0, path + ("" if shown else "\n(hidden)"))
                child.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
                if not shown:
                    child.setForeground(0, tree.palette().placeholderText())
            it.setExpanded(str(e.session) not in self._collapsed)
        open_sessions = {e.session for e in self._entries}
        recent = [(s, r) for s, r in self._recent if s not in open_sessions]
        if recent:
            group = QTreeWidgetItem(tree, ["Recent"])
            group.setData(0, _KIND, "group")
            group.setFlags(Qt.ItemFlag.ItemIsEnabled)
            small = QFont(tree.font())
            small.setPointSizeF(max(8.0, small.pointSizeF() - 1.5))
            group.setFont(0, small)
            group.setForeground(0, tree.palette().placeholderText())
            for session, reference in recent:
                child = QTreeWidgetItem(group, [reference.name])
                child.setData(0, _KIND, "recent")
                child.setData(0, _PATH, str(session))
                child.setToolTip(0, f"{reference}\nClick to open in a new tab")
                child.setForeground(0, tree.palette().placeholderText())
            group.setExpanded("__recent__" not in self._collapsed)
        if current_item is not None:
            tree.setCurrentItem(current_item)
        tree.setUpdatesEnabled(True)

    def _fold(self, item: QTreeWidgetItem, folded: bool) -> None:
        kind = item.data(0, _KIND)
        if kind == "genome":
            key = next((str(e.session) for e in self._entries if e.key == item.data(0, _KEY)),
                       None)
        elif kind == "group":
            key = "__recent__"
        else:
            return
        if key is None:
            return
        if folded:
            self._collapsed.add(key)
        else:
            self._collapsed.discard(key)

    def _on_genome_item(self, item: QTreeWidgetItem, _col: int = 0) -> None:
        kind = item.data(0, _KIND)
        if kind == "genome":
            self.genomeActivated.emit(item.data(0, _KEY))
        elif kind == "track":
            key, i = item.data(0, _KEY)
            self.trackActivated.emit(key, int(i))
        elif kind == "recent":
            self.openGenomeRequested.emit(Path(item.data(0, _PATH)))

    def _genome_menu(self, pos) -> None:
        item = self.genomes.itemAt(pos)
        if item is None:
            return
        kind = item.data(0, _KIND)
        menu = QMenu(self)
        path = Path(item.data(0, _PATH) or "")
        if kind == "genome":
            key = item.data(0, _KEY)
            menu.addAction("Show", lambda: self.genomeActivated.emit(key))
            menu.addAction("Add tracks here…",
                           lambda: self._pick_tracks_for(key, path.parent))
            menu.addAction("Show its folder in Files", lambda: self.set_root(path.parent))
            menu.addSeparator()
            menu.addAction("Close", lambda: self.genomeCloseRequested.emit(key))
        elif kind == "track":
            key, i = item.data(0, _KEY)
            entry = next((e for e in self._entries if e.key == key), None)
            shown = bool(entry and 0 <= i < len(entry.tracks) and entry.tracks[i][1])
            menu.addAction("Hide" if shown else "Show",
                           lambda: self.trackShowRequested.emit(key, int(i), not shown))
            menu.addAction("Show its folder in Files", lambda: self.set_root(path.parent))
            menu.addSeparator()
            menu.addAction("Remove track", lambda: self.trackRemoveRequested.emit(key, int(i)))
        elif kind == "recent":
            menu.addAction("Open in a new tab", lambda: self.openGenomeRequested.emit(path))
        else:
            return
        menu.exec(self.genomes.viewport().mapToGlobal(pos))

    def _pick_tracks_for(self, key, start: Path) -> None:
        files, _f = QFileDialog.getOpenFileNames(self, "Add tracks", str(start))
        paths = [Path(f) for f in files if is_track_file(Path(f))]
        if paths:
            self.addTracksRequested.emit(key, paths)

    # -------------------------------------------------------------------- files

    def root(self) -> Path | None:
        return self._root

    def set_root(self, folder: Path, *, remember: bool = True) -> None:
        folder = Path(folder)
        if not folder.is_dir():
            return
        self._root = folder
        index = self.fs_model.setRootPath(str(folder))
        self.files.setRootIndex(index)
        self.folder_label.setText(folder.name or str(folder))
        self.folder_label.setToolTip(str(folder))
        if remember:
            QSettings().setValue(_ROOT_KEY, str(folder))

    def ensure_root(self, folder: Path) -> None:
        """Show ``folder`` when no folder was chosen yet."""
        if self._root is None:
            self.set_root(folder)

    def set_show_all(self, on: bool) -> None:
        self._show_all = bool(on)
        self.fs_model.setNameFilters([] if on else _NAME_FILTERS)
        QSettings().setValue(_ALL_FILES_KEY, self._show_all)

    def _go_up(self) -> None:
        if self._root is not None and self._root.parent != self._root:
            self.set_root(self._root.parent)

    def _fill_folder_menu(self) -> None:
        menu = self.folder_menu
        menu.clear()
        menu.addAction("Choose folder…", self._choose_folder)
        for e in self._entries:
            folder = e.reference.parent
            menu.addAction(f"Folder of {e.name}", lambda f=folder: self.set_root(f))
        menu.addAction("Home folder", lambda: self.set_root(Path.home()))
        menu.addSeparator()
        act = menu.addAction("Show all files")
        act.setCheckable(True)
        act.setChecked(self._show_all)
        act.toggled.connect(self.set_show_all)

    def _choose_folder(self) -> None:
        start = str(self._root or Path.home())
        folder = QFileDialog.getExistingDirectory(self, "Show folder", start)
        if folder:
            self.set_root(Path(folder))

    def _path_of(self, index: QModelIndex) -> Path:
        return Path(self.fs_model.filePath(index))

    def _on_file_double_clicked(self, index: QModelIndex) -> None:
        path = self._path_of(index)
        if path.is_dir():
            return                                   # the tree expands it
        self.open_file(path)

    def open_file(self, path: Path) -> None:
        """A FASTA / session opens as a genome; a track file joins the genome in view."""
        if is_genome_file(path):
            self.openGenomeRequested.emit(path)
        elif is_track_file(path):
            self.addTracksRequested.emit(None, [path])

    def _selected_files(self) -> list[Path]:
        rows = self.files.selectionModel().selectedRows(0)
        return [p for p in (self._path_of(i) for i in rows) if p.is_file()]

    def _file_menu(self, pos) -> None:
        index = self.files.indexAt(pos)
        if not index.isValid():
            return
        path = self._path_of(index)
        chosen = self._selected_files()
        if path not in chosen:
            chosen = [path] if path.is_file() else []
        menu = QMenu(self)
        if path.is_dir():
            menu.addAction("Show this folder", lambda: self.set_root(path))
        genomes = [p for p in chosen if is_genome_file(p)]
        tracks = [p for p in chosen if is_track_file(p)]
        for g in genomes:
            menu.addAction(f"Open {g.name} as a genome",
                           lambda g_=g: self.openGenomeRequested.emit(g_))
        if tracks:
            label = (f"Add {tracks[0].name} as a track" if len(tracks) == 1
                     else f"Add {len(tracks)} files as tracks")
            menu.addAction(label, lambda: self.addTracksRequested.emit(None, tracks))
            others = [e for e in self._entries if not e.current]
            if others:
                sub = menu.addMenu("Add to genome")
                for e in others:
                    sub.addAction(e.name, lambda k=e.key: self.addTracksRequested.emit(k, tracks))
        if not menu.actions():
            return
        menu.exec(self.files.viewport().mapToGlobal(pos))
