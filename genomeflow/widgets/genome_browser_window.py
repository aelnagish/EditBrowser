"""The browser window: reference FASTAs with annotation and alignment tracks.

Several genomes can be open in one window, one tab each (``Csat_v2 | Ccart_v1``);
every tab is a contig view in browser mode with its own session. The sidebar on the
left lists the open genomes with their tracks, the genomes used before, and a file
browser to drag tracks from."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QSettings, Qt, QTimer, Signal
from PySide6.QtGui import QAction, QGuiApplication, QKeySequence
from PySide6.QtWidgets import (
    QFileDialog,
    QMainWindow,
    QMenu,
    QMessageBox,
    QSplitter,
    QTabWidget,
    QToolButton,
    QWidget,
)

from genomeflow.widgets.contig_view import ContigViewPanel
from genomeflow.widgets.workspace_sidebar import (
    GenomeEntry,
    WorkspaceSidebar,
    is_genome_file,
    is_track_file,
)

_GEOMETRY_KEY = "genome_browser/geometry"
_SPLITTER_KEY = "genome_browser/sidebar_splitter"
_SIDEBAR_KEY = "genome_browser/sidebar_visible"
RECENT_KEY = "genome_browser/recent"      # session files, last used first
OPEN_TABS_KEY = "genome_browser/open_tabs"  # sessions open as tabs when last closed
MAX_RECENT = 8
_SIDEBAR_W = 250


def _settings() -> QSettings:
    return QSettings()


def recent_sessions() -> list[Path]:
    """Genome browser sessions opened before, last used first (existing ones only)."""
    raw = _settings().value(RECENT_KEY) or []
    if isinstance(raw, str):
        raw = [raw]
    return [Path(p) for p in raw if p and Path(p).is_file()]


def remember_session(session: Path) -> None:
    keep = [str(session)] + [str(p) for p in recent_sessions() if p != Path(session)]
    _settings().setValue(RECENT_KEY, keep[:MAX_RECENT])


def saved_tabs() -> list[Path]:
    """The sessions that were open as tabs when the window was last closed."""
    raw = _settings().value(OPEN_TABS_KEY) or []
    if isinstance(raw, str):
        raw = [raw]
    return [Path(p) for p in raw if p and Path(p).is_file()]


def session_reference(session: Path) -> Path | None:
    """The reference FASTA a session opens, when it still exists."""
    from genomeflow.backends import genome_tracks as gt

    try:
        ref = gt.read_session(Path(session)).get("reference")
    except gt.TrackError:
        return None
    return Path(ref) if ref and Path(ref).is_file() else None


class _GenomeTab:
    """One genome of the window: its view, session file and reference."""

    __slots__ = ("panel", "session", "reference", "loaded")

    def __init__(self, panel: ContigViewPanel, session: Path, reference: Path) -> None:
        self.panel = panel
        self.session = Path(session)
        self.reference = Path(reference)
        self.loaded = False


class GenomeBrowserWindow(QMainWindow):
    # another genome: a session file or FASTA to open (a new tab), or None to pick one
    genomeRequested = Signal(object)
    openRequested = Signal(object)     # a result file to open (report, consensus…)
    fileWritten = Signal(object)       # a file written from one of the views

    def __init__(self, session: Path, reference: Path, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("GenomeBrowserWindow")
        self.setAcceptDrops(True)          # a FASTA / session dropped on the window
        self._tabs: dict[int, _GenomeTab] = {}     # id(panel) → tab
        self._closing = False

        # the genome drop-down (the breadcrumb chip of every tab, and File)
        self.genome_menu = QMenu(self)
        self.genome_menu.aboutToShow.connect(self._fill_genome_menu)
        # kept for callers of the old Genome ▾ button; the breadcrumb chip replaced it
        self.genome_btn = QToolButton(self)
        self.genome_btn.setText("Genome ▾")
        self.genome_btn.setVisible(False)

        # sidebar | tabs
        self.sidebar = WorkspaceSidebar(self)
        self.tab_widget = QTabWidget(self)
        self.tab_widget.setObjectName("GenomeTabs")
        self.tab_widget.setDocumentMode(True)
        self.tab_widget.setTabsClosable(True)
        self.tab_widget.setMovable(True)
        self.tab_widget.setElideMode(Qt.TextElideMode.ElideMiddle)
        self.tab_widget.tabCloseRequested.connect(self.close_tab)
        self.tab_widget.currentChanged.connect(self._on_tab_changed)
        bar = self.tab_widget.tabBar()
        bar.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        bar.customContextMenuRequested.connect(self._tab_menu)
        bar.tabMoved.connect(lambda *_: self._refresh_sidebar())
        new_tab = QToolButton(self.tab_widget)
        new_tab.setText("+")
        new_tab.setAutoRaise(True)
        new_tab.setToolTip("Open another genome in a new tab")
        new_tab.clicked.connect(lambda: self.genomeRequested.emit(None))
        self.tab_widget.setCornerWidget(new_tab, Qt.Corner.TopRightCorner)

        self.splitter = QSplitter(Qt.Orientation.Horizontal, self)
        self.splitter.setObjectName("GenomeBrowserSplitter")
        self.splitter.addWidget(self.sidebar)
        self.splitter.addWidget(self.tab_widget)
        self.splitter.setStretchFactor(0, 0)
        self.splitter.setStretchFactor(1, 1)
        self.splitter.setCollapsible(1, False)
        self.splitter.setSizes([_SIDEBAR_W, 1000])
        state = QSettings().value(_SPLITTER_KEY)
        if state is not None:
            self.splitter.restoreState(state)
        self.setCentralWidget(self.splitter)

        self.sidebar.genomeActivated.connect(self._activate_key)
        self.sidebar.genomeCloseRequested.connect(
            lambda key: self.close_tab(self._index_of_key(key)))
        self.sidebar.trackActivated.connect(self._select_track)
        self.sidebar.trackShowRequested.connect(self._show_track)
        self.sidebar.trackRemoveRequested.connect(self._remove_track)
        self.sidebar.openGenomeRequested.connect(self.genomeRequested)
        self.sidebar.addTracksRequested.connect(self._add_tracks)
        # the track lists follow the views (tracks load in the background)
        self._sidebar_sig: tuple = ()
        self._sidebar_queued = False
        self._sidebar_recent = False
        self._sidebar_timer = QTimer(self)
        self._sidebar_timer.setInterval(700)
        self._sidebar_timer.timeout.connect(self._sync_sidebar)
        self._sidebar_timer.start()

        self.add_genome(session, reference, activate=True)
        self.sidebar.ensure_root(Path(reference).parent)

        # the menu bar: File (genomes, the files), Tools, Tracks; the toolbar has neither
        self.file_menu = self.menuBar().addMenu("&File")
        self.file_menu.aboutToShow.connect(self._fill_file_menu)
        self.sidebar_action = QAction("Show Genomes && Files sidebar", self)
        self.sidebar_action.setCheckable(True)
        self.sidebar_action.setShortcut(QKeySequence("Ctrl+Alt+S"))
        self.sidebar_action.toggled.connect(self.set_sidebar_visible)
        self.addAction(self.sidebar_action)
        self._fill_file_menu()
        self.tools_menu = self.menuBar().addMenu("&Tools")
        self._fill_tools_menu()
        self.tracks_menu = self.menuBar().addMenu("&Tracks")
        self.tracks_menu.aboutToShow.connect(
            lambda: self.panel.fill_tracks_menu(self.tracks_menu))
        self.panel.fill_tracks_menu(self.tracks_menu)
        # Genes: editing the gene models of a curated track
        self.genes_menu = self.menuBar().addMenu("&Genes")
        self.genes_menu.aboutToShow.connect(
            lambda: self.panel.genes.fill_menu(self.genes_menu))
        self.panel.genes.fill_menu(self.genes_menu)
        # Team: curating as a team (genome_vcs)
        self.team_menu = self.menuBar().addMenu("T&eam")
        self.team_menu.aboutToShow.connect(
            lambda: self.panel.genes.team.fill(self.team_menu))
        # Bookmarks: add the view, import / export BED, then the bookmarks to go to
        self.bookmarks_menu = self.menuBar().addMenu("&Bookmarks")
        self.bookmarks_menu.aboutToShow.connect(self._fill_bookmarks_menu)
        self._fill_bookmarks_menu()
        self.sidebar_action.setChecked(QSettings().value(_SIDEBAR_KEY, True, type=bool))
        self.set_sidebar_visible(self.sidebar_action.isChecked())
        geometry = QSettings().value(_GEOMETRY_KEY)
        if geometry is None or not self.restoreGeometry(geometry):
            screen = QGuiApplication.primaryScreen()
            area = screen.availableGeometry() if screen is not None else None
            if area is not None:
                self.resize(int(area.width() * 0.85), int(area.height() * 0.85))
                self.move(area.center() - self.rect().center())
            else:
                self.resize(1400, 900)

    # -------------------------------------------------------------------- tabs

    def _tab(self, index: int | None = None) -> _GenomeTab | None:
        w = self.tab_widget.currentWidget() if index is None else self.tab_widget.widget(index)
        return self._tabs.get(id(w)) if w is not None else None

    def genome_tabs(self) -> list[_GenomeTab]:
        """The genomes of this window in tab order."""
        out = []
        for i in range(self.tab_widget.count()):
            t = self._tab(i)
            if t is not None:
                out.append(t)
        return out

    @property
    def panel(self) -> ContigViewPanel:
        """The view of the genome in front."""
        return self._tab().panel

    @property
    def session(self) -> Path:
        return self._tab().session

    @session.setter
    def session(self, value: Path) -> None:
        self._tab().session = Path(value)

    @property
    def reference(self) -> Path:
        return self._tab().reference

    def index_of_session(self, session: Path) -> int:
        session = Path(session)
        for i, t in enumerate(self.genome_tabs()):
            if t.session == session:
                return i
        return -1

    def _index_of_key(self, key) -> int:
        for i in range(self.tab_widget.count()):
            if id(self.tab_widget.widget(i)) == key:
                return i
        return -1

    def _tab_of_key(self, key) -> _GenomeTab | None:
        return self._tabs.get(key) if key is not None else self._tab()

    def add_genome(self, session: Path, reference: Path, *,
                   activate: bool = True) -> ContigViewPanel:
        """Open a genome in a tab of its own (or bring its tab forward). The view is
        loaded when its tab is first shown."""
        i = self.index_of_session(session)
        if i >= 0:
            if activate:
                self.tab_widget.setCurrentIndex(i)
            return self._tab(i).panel
        panel = ContigViewPanel(None, self.tab_widget)
        tab = _GenomeTab(panel, Path(session), Path(reference))
        self._tabs[id(panel)] = tab
        panel.openRequested.connect(self.openRequested)
        panel.fileWritten.connect(self.fileWritten)
        panel._crumbs.set_genome(tab.reference.name, self.genome_menu)
        index = self.tab_widget.addTab(panel, tab.reference.name)
        self.tab_widget.setTabToolTip(index, str(tab.reference))
        if activate:
            self.tab_widget.setCurrentIndex(index)
        self._refresh_sidebar(recent=True)
        return panel

    def _ensure_loaded(self, tab: _GenomeTab | None) -> None:
        if tab is None or tab.loaded:
            return
        tab.loaded = True
        tab.panel.load(tab.session)
        remember_session(tab.session)
        self._refresh_sidebar(recent=True)

    def _on_tab_changed(self, _index: int) -> None:
        tab = self._tab()
        if tab is None:
            return
        self.setWindowTitle(f"GenomeFlow — {tab.reference.name}")
        if self.isVisible() and not tab.loaded:
            # after the tab has its size, so the first fit uses the real width
            QTimer.singleShot(0, lambda t=tab: self._ensure_loaded(t))
        elif tab.loaded:
            remember_session(tab.session)
        self._refresh_sidebar()

    def _activate_key(self, key) -> None:
        i = self._index_of_key(key)
        if i >= 0:
            self.tab_widget.setCurrentIndex(i)

    def close_tab(self, index: int) -> None:
        """Close one genome; closing the last one closes the window."""
        tab = self._tab(index)
        if tab is None:
            return
        if self.tab_widget.count() <= 1:
            self.close()
            return
        self._shutdown_panel(tab.panel)
        self.tab_widget.removeTab(index)
        self._tabs.pop(id(tab.panel), None)
        tab.panel.hide()
        tab.panel.deleteLater()
        self._refresh_sidebar(recent=True)

    def _tab_menu(self, pos) -> None:
        bar = self.tab_widget.tabBar()
        index = bar.tabAt(pos)
        if index < 0:
            return
        menu = QMenu(self)
        menu.addAction("Close", lambda: self.close_tab(index))
        others = menu.addAction("Close other genomes", lambda: self._close_others(index))
        others.setEnabled(self.tab_widget.count() > 1)
        menu.addSeparator()
        tab = self._tab(index)
        menu.addAction("Show its folder in Files",
                       lambda: self.sidebar.set_root(tab.reference.parent))
        menu.exec(bar.mapToGlobal(pos))

    def _close_others(self, keep: int) -> None:
        keep_panel = self.tab_widget.widget(keep)
        for i in reversed(range(self.tab_widget.count())):
            if self.tab_widget.widget(i) is not keep_panel:
                self.close_tab(i)

    @staticmethod
    def _shutdown_panel(panel: ContigViewPanel) -> None:
        panel.genes.save_all()
        canvas = getattr(panel, "canvas", None)
        if canvas is not None and hasattr(canvas, "_shutdown_tile_bake"):
            canvas._shutdown_tile_bake()

    # ----------------------------------------------------------------- sidebar

    def set_sidebar_visible(self, on: bool) -> None:
        self.sidebar.setVisible(bool(on))
        QSettings().setValue(_SIDEBAR_KEY, bool(on))
        if self.sidebar_action.isChecked() != bool(on):
            self.sidebar_action.setChecked(bool(on))

    def _sidebar_entries(self) -> list[GenomeEntry]:
        current = self._tab()
        entries = []
        for t in self.genome_tabs():
            tracks = []
            if t.loaded:
                tracks = [(tr.name, not tr.settings.get("hidden"), str(tr.path))
                          for tr in t.panel.canvas.tracks]
            entries.append(GenomeEntry(key=id(t.panel), name=t.reference.name,
                                       session=t.session, reference=t.reference,
                                       loaded=t.loaded, current=t is current,
                                       tracks=tracks))
        return entries

    def _refresh_sidebar(self, recent: bool = False) -> None:
        """Rebuild the Genomes list once control is back in the event loop (never while
        a click on that list is still being handled)."""
        self._sidebar_recent = self._sidebar_recent or recent
        if not self._sidebar_queued:
            self._sidebar_queued = True
            QTimer.singleShot(0, self, self._rebuild_sidebar)

    def _rebuild_sidebar(self) -> None:
        recent, self._sidebar_recent = self._sidebar_recent, False
        self._sidebar_queued = False
        if self._closing or not hasattr(self, "sidebar"):
            return
        pairs = None
        if recent:
            pairs = []
            for s in recent_sessions():
                ref = session_reference(s)
                if ref is not None:
                    pairs.append((s, ref))
        entries = self._sidebar_entries()
        self._sidebar_sig = self._signature(entries)
        self.sidebar.set_genomes(entries, pairs)

    @staticmethod
    def _signature(entries: list[GenomeEntry]) -> tuple:
        return tuple((e.key, str(e.session), e.loaded, e.current, tuple(e.tracks))
                     for e in entries)

    def _sync_sidebar(self) -> None:
        """Called on a timer: rebuild the Genomes list only when something changed."""
        if self._closing or not self.sidebar.isVisible():
            return
        entries = self._sidebar_entries()
        sig = self._signature(entries)
        if sig != self._sidebar_sig:
            self._sidebar_sig = sig
            self.sidebar.set_genomes(entries)

    def _select_track(self, key, i: int) -> None:
        self._activate_key(key)
        tab = self._tab_of_key(key)
        if tab is None or not tab.loaded:
            return
        if 0 <= i < len(tab.panel.canvas.tracks):
            tab.panel.canvas.set_selected_track(i)

    def _show_track(self, key, i: int, shown: bool) -> None:
        tab = self._tab_of_key(key)
        if tab is not None and tab.loaded:
            tab.panel._show_track(i, shown)
            self._sync_sidebar()

    def _remove_track(self, key, i: int) -> None:
        tab = self._tab_of_key(key)
        if tab is not None and tab.loaded and 0 <= i < len(tab.panel.canvas.tracks):
            tab.panel._remove_tracks([i])
            self._sync_sidebar()

    def _add_tracks(self, key, paths: list) -> None:
        """Track files from the sidebar: added to genome ``key`` (None: the one in
        view), whose tab comes forward."""
        tab = self._tab_of_key(key)
        if tab is None:
            return
        self._activate_key(id(tab.panel))
        self._ensure_loaded(tab)
        panel = tab.panel
        paths = [Path(p) for p in paths if is_track_file(Path(p))]
        if not paths:
            return
        fresh, dup = panel._partition_new_tracks(paths)
        if dup:
            panel._warn_tracks_already_added(dup)
        if fresh:
            panel.genes.add_files(fresh)

    # a FASTA / session dropped anywhere on the window that the view does not take
    def _dropped_genomes(self, mime) -> list[Path]:
        if not mime.hasUrls():
            return []
        return [Path(u.toLocalFile()) for u in mime.urls()
                if u.isLocalFile() and is_genome_file(Path(u.toLocalFile()))
                and Path(u.toLocalFile()).is_file()]

    def dragEnterEvent(self, event) -> None:  # noqa: N802
        if self._dropped_genomes(event.mimeData()):
            event.acceptProposedAction()
        else:
            super().dragEnterEvent(event)

    def dragMoveEvent(self, event) -> None:  # noqa: N802
        if self._dropped_genomes(event.mimeData()):
            event.acceptProposedAction()
        else:
            super().dragMoveEvent(event)

    def dropEvent(self, event) -> None:  # noqa: N802
        genomes = self._dropped_genomes(event.mimeData())
        if not genomes:
            super().dropEvent(event)
            return
        event.acceptProposedAction()
        for g in genomes:
            self.genomeRequested.emit(g)

    # -------------------------------------------------------------------- menus

    def _fill_file_menu(self) -> None:
        """File: open a genome, the recent ones, then the files of this session."""
        menu = self.file_menu
        self._fill_genome_menu(menu)
        menu.addSeparator()
        menu.addAction("Open Session…", lambda: self.open_session_file())
        act = menu.addAction("Save Session…", lambda: self.save_session_as())
        act.setShortcut(QKeySequence.StandardKey.SaveAs)
        menu.addSeparator()
        act = menu.addAction("Save Image…", lambda: self.panel.save_image())
        act.setShortcut(QKeySequence("Ctrl+Shift+E"))
        act.setToolTip("The view as PNG or SVG (vector), every track at full height")
        files = self.panel._files_menu
        files.setTitle("Files")
        if files.actions():
            menu.addSeparator()
            menu.addMenu(files)
        menu.addSeparator()
        menu.addAction(self.sidebar_action)
        menu.addSeparator()
        act = menu.addAction("Close genome", lambda: self.close_tab(
            self.tab_widget.currentIndex()))
        act.setShortcut(QKeySequence("Ctrl+Shift+W"))
        act.setEnabled(self.tab_widget.count() > 1)
        menu.addAction("Close window", self.close, QKeySequence.StandardKey.Close)

    def _fill_tools_menu(self) -> None:
        """Tools > samtools: index, sort, convert to BAM (pysam / bundled Windows binary)."""
        from genomeflow.backends import samtools_cli as st

        menu = self.tools_menu
        menu.clear()
        self.samtools_menu = menu.addMenu("samtools")
        self.samtools_menu.setToolTip(f"Backend: {st.backend_name()}")
        self.samtools_menu.addAction("Index…", lambda: self._samtools_action("index"))
        self.samtools_menu.addAction("Sort…", lambda: self._samtools_action("sort"))
        self.samtools_menu.addAction(
            "Convert to BAM…", lambda: self._samtools_action("convert"))

    def _samtools_action(self, op: str) -> None:
        """Run index / sort / convert on a file chosen by the user."""
        from genomeflow.backends import samtools_cli as st

        filters = {
            "index": "BAM / CRAM (*.bam *.cram);;All files (*)",
            "sort": "Alignments (*.bam *.sam *.sam.gz *.cram);;All files (*)",
            "convert": "SAM (*.sam *.sam.gz);;All files (*)",
        }
        titles = {"index": "Index BAM", "sort": "Sort alignments",
                  "convert": "Convert SAM to BAM"}
        start = str(self.session.parent) if self.session else ""
        path, _ = QFileDialog.getOpenFileName(self, titles[op], start, filters[op])
        if not path:
            return
        src = Path(path)

        def work() -> Path:
            if op == "index":
                return st.index_bam(src)
            if op == "sort":
                return st.sort_bam(src)
            return st.convert_to_bam(src)

        self._run_samtools_job(titles[op], work)

    def _run_samtools_job(self, title: str, work) -> None:
        """Run a long sort/index/convert off the UI thread with a simple wait dialog."""
        from PySide6.QtCore import QThread
        from PySide6.QtWidgets import QProgressDialog

        from genomeflow.backends import genome_tracks as gt

        dlg = QProgressDialog(f"{title}…", None, 0, 0, self)
        dlg.setWindowTitle(title)
        dlg.setWindowModality(Qt.WindowModality.WindowModal)
        dlg.setMinimumDuration(0)
        dlg.setCancelButton(None)
        dlg.show()

        class _Job(QThread):
            done = Signal(object, object)   # result Path | None, error str | None

            def run(self_inner) -> None:
                try:
                    self_inner.done.emit(work(), None)
                except (gt.TrackError, OSError, ValueError) as exc:
                    self_inner.done.emit(None, str(exc))

        job = _Job(self)

        def finished(result, err) -> None:
            dlg.close()
            if err:
                QMessageBox.warning(self, title, err)
                return
            QMessageBox.information(self, title, f"Done:\n{result}")

        job.done.connect(finished)
        job.finished.connect(job.deleteLater)
        self._samtools_job = job
        job.start()

    # ---------------------------------------------------------------- sessions

    _SESSION_FILTER = "Genome browser session (*.rvgb);;All files (*)"

    def open_session_file(self, path: str | None = None) -> None:
        """File > Open Session…: a saved .rvgb (genome, tracks, view, bookmarks), in a
        tab of its own."""
        if path is None:
            path, _ = QFileDialog.getOpenFileName(
                self, "Open Session", str(self.session.parent), self._SESSION_FILTER)
        if not path:
            return
        if session_reference(Path(path)) is None:
            QMessageBox.warning(self, "Open Session",
                                f"{Path(path).name} is not a genome browser session, or "
                                "its genome file has moved.")
            return
        if Path(path) == self.session:
            return
        self.genomeRequested.emit(Path(path))

    def save_session_as(self, path: str | None = None) -> Path | None:
        """File > Save Session…: the genome in view, its tracks (with their heights and
        colours), the place in view and the bookmarks, to a .rvgb file; this tab then
        keeps saving there."""
        from genomeflow.backends import genome_tracks as gt

        if path is None:
            start = self.session.parent / f"{self.reference.name}_session.rvgb"
            path, _ = QFileDialog.getSaveFileName(self, "Save Session", str(start),
                                                  self._SESSION_FILTER)
        if not path:
            return None
        out = Path(path)
        if out.suffix.lower() != gt.SESSION_SUFFIX:
            out = out.with_name(out.name + gt.SESSION_SUFFIX)
        panel = self.panel
        extras = {"bookmarks": [b.to_json() for b in panel._bookmarks],
                  "recent": [p_.to_json() for p_ in panel._recent]}
        try:
            gt.write_session(out, self.reference, [t.to_json() for t in panel.canvas.tracks],
                             panel._current_locus(), extras)
        except OSError as exc:
            QMessageBox.warning(self, "Save Session", f"Cannot save {out.name}: {exc}")
            return None
        self.session = out
        panel._path = out
        remember_session(out)
        self._refresh_sidebar(recent=True)
        return out

    def _fill_bookmarks_menu(self) -> None:
        menu = self.bookmarks_menu
        menu.clear()
        panel = self.panel
        menu.addAction("Add bookmark for the view (B)",
                       lambda: panel._add_bookmark(whole_view=True))
        menu.addSeparator()
        menu.addAction("Import BED…", lambda: panel._import_bookmarks())
        act = menu.addAction("Export BED…", lambda: panel._export_bookmarks())
        act.setEnabled(bool(panel._bookmarks))
        if panel._bookmarks:
            menu.addSeparator()
            for bm in panel._bookmarks[:30]:
                menu.addAction(f"{bm.name or bm.locus()}",
                               lambda b=bm: panel._nav_go(b.chrom, b.start, b.end, b.name))

    def _fill_genome_menu(self, menu: QMenu | None = None) -> None:
        menu = menu if isinstance(menu, QMenu) else self.genome_menu
        menu.clear()
        act = menu.addAction("Open genome…", lambda: self.genomeRequested.emit(None))
        act.setShortcut(QKeySequence.StandardKey.Open)
        tabs = self.genome_tabs()
        if len(tabs) > 1:
            menu.addSeparator()
            head = menu.addAction("Open in this window")
            head.setEnabled(False)
            for t in tabs:
                a = menu.addAction(t.reference.name,
                                   lambda k=id(t.panel): self._activate_key(k))
                a.setToolTip(str(t.reference))
        open_sessions = {t.session for t in tabs}
        recent = [p for p in recent_sessions() if session_reference(p) is not None]
        if recent:
            menu.addSeparator()
            head = menu.addAction("Recent genomes")
            head.setEnabled(False)
            for sess in recent:
                ref = session_reference(sess)
                a = menu.addAction(ref.name, lambda s_=sess: self.genomeRequested.emit(s_))
                a.setToolTip(str(ref))
                a.setCheckable(True)
                a.setChecked(sess == self.session or sess in open_sessions)

    def open_session(self) -> None:
        """Show the window, then load (the first fit uses the real window width)."""
        self.show()
        self.raise_()
        self.activateWindow()
        self._to_front()
        self._ensure_loaded(self._tab())

    def _to_front(self) -> None:
        """Make the app the active one (macOS), once now and once after loading: an app
        left in the background ignores mouse hover, so menus would not open their
        submenus until the window was clicked."""
        from genomeflow.ui.platform import bring_app_to_front

        bring_app_to_front()
        QTimer.singleShot(400, bring_app_to_front)

    def closeEvent(self, event) -> None:
        self._closing = True
        self._sidebar_timer.stop()
        tabs = self.genome_tabs()
        current = self._tab()
        # reopened as tabs next time, the one in front first
        order = ([current] if current else []) + [t for t in tabs if t is not current]
        QSettings().setValue(OPEN_TABS_KEY, [str(t.session) for t in order])
        if current is not None:
            remember_session(current.session)
        for t in tabs:
            self._shutdown_panel(t.panel)
        QSettings().setValue(_GEOMETRY_KEY, self.saveGeometry())
        QSettings().setValue(_SPLITTER_KEY, self.splitter.saveState())
        # offscreen GPU rect widget can otherwise keep the process (and dock icon) alive
        from genomeflow.ui import gpu_rects

        gpu_rects.shutdown()
        super().closeEvent(event)
