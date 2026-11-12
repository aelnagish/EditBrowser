"""Application startup, and the windows of the genomes and mapping results."""

from __future__ import annotations

import sys
from pathlib import Path

from genomeflow.qt_runtime import (
    APP_DISPLAY_NAME as APP_NAME,
    configure_qt_runtime,
    install_macos_stderr_fd_filter,
)

configure_qt_runtime()

from PySide6.QtCore import QObject, Qt, QUrl
from PySide6.QtGui import QDesktopServices, QGuiApplication
from PySide6.QtWidgets import QApplication, QFileDialog, QMainWindow, QMessageBox, QWidget

from genomeflow.backends import genome_tracks as gt
from genomeflow.ui.theme import application_stylesheet
from genomeflow.ui.theme_mode import apply_theme, load_accent_color

_FASTA_FILTER = "FASTA (*.fa *.fasta *.fna *.fas *.fsa);;All files (*)"
_FONT_PT = 12


class WindowManager(QObject):
    """Opens genomes in browser windows; a window holds several genomes as tabs."""

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.windows: list[QMainWindow] = []

    def _style(self) -> str:
        return application_stylesheet(toolbar_font_pt=_FONT_PT, browser_panel_font_pt=_FONT_PT,
                                      accent=load_accent_color())

    def open_last(self) -> bool:
        """The genome used last; the first time, or when it is gone, ask for a FASTA."""
        from genomeflow.widgets.genome_browser_window import recent_sessions, session_reference

        for session in recent_sessions():
            reference = session_reference(session)
            if reference is not None:
                self.show_genome(session, reference)
                restore = getattr(self, "restore_tabs", None)
                if restore is not None:
                    restore(session)
                return True
        return self.pick_genome()

    def restore_tabs(self, shown: Path) -> None:
        """The other genomes that were open as tabs with ``shown`` last time come back
        as tabs too (each loads when its tab is first shown)."""
        from genomeflow.widgets.genome_browser_window import saved_tabs, session_reference

        win = self.window_of(shown)
        if win is None or not hasattr(win, "add_genome"):
            return
        for session in saved_tabs():
            if session == Path(shown):
                continue
            reference = session_reference(session)
            if reference is not None:
                win.add_genome(session, reference, activate=False)

    def window_of(self, session: Path) -> QMainWindow | None:
        """The window that has ``session`` open (as one of its tabs)."""
        session = Path(session)
        for w in self._visible():
            find = getattr(w, "index_of_session", None)
            if find is not None and find(session) >= 0:
                return w
            if getattr(w, "session", None) == session:
                return w
        return None

    def pick_genome(self, replace_window: QWidget | None = None) -> bool:
        name, _f = QFileDialog.getOpenFileName(replace_window, "Open a genome", "", _FASTA_FILTER)
        return bool(name) and self.open_reference(Path(name), replace_window)

    def open_path(self, path: Path) -> bool:
        """A reference FASTA, a browser session or a mapping result."""
        from genomeflow.widgets.genome_browser_window import session_reference

        path = Path(path).expanduser()
        suffix = path.suffix.lower()
        if suffix == ".rvmap":
            return self.show_mapping(path)
        if suffix == gt.SESSION_SUFFIX:
            reference = session_reference(path)
            if reference is None:
                QMessageBox.warning(None, APP_NAME,
                                    f"The reference of {path.name} cannot be found.")
                return False
            self.show_genome(path, reference)
            return True
        return self.open_reference(path)

    def open_reference(self, reference: Path, replace_window: QWidget | None = None) -> bool:
        try:
            gt.fasta_index(reference)
            # reopen the existing session of this reference (its tracks), else start one
            session = reference.with_name(reference.name + "_browser" + gt.SESSION_SUFFIX)
            if not session.is_file():
                gt.write_session(session, reference, [])
        except (gt.TrackError, OSError) as exc:
            QMessageBox.warning(replace_window, APP_NAME, f"Cannot open {reference.name}:\n{exc}")
            return False
        self.show_genome(session, reference, replace_window)
        return True

    def _visible(self) -> list[QMainWindow]:
        self.windows = [w for w in self.windows if w.isVisible()]
        return self.windows

    def show_genome(self, session: Path, reference: Path,
                    replace_window: QWidget | None = None) -> None:
        """Opening the same genome again brings its tab (and window) forward.
        ``replace_window``: the window asking for the genome; it opens there as a new
        tab, next to the genomes already open in it."""
        from genomeflow.widgets.genome_browser_window import GenomeBrowserWindow

        session = Path(session)
        win = self.window_of(session)
        if win is not None:
            add = getattr(win, "add_genome", None)
            if add is not None:
                add(session, reference, activate=True)
            win.raise_()
            win.activateWindow()
            return
        if replace_window is not None and hasattr(replace_window, "add_genome") \
                and replace_window.isVisible():
            replace_window.add_genome(session, reference, activate=True)
            replace_window.raise_()
            replace_window.activateWindow()
            return
        app = QApplication.instance()
        app.setQuitOnLastWindowClosed(False)
        if replace_window is not None:
            replace_window.close()               # saves its size, which the new one reuses
            self.windows = [w for w in self.windows if w is not replace_window]
        win = GenomeBrowserWindow(session, reference, None)
        win.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        win.setStyleSheet(self._style())
        win.openRequested.connect(self._open_file)
        win.genomeRequested.connect(lambda s_, w_=win: self._on_genome_requested(w_, s_))
        win.destroyed.connect(self._on_window_destroyed)
        self.windows.append(win)
        win.open_session()
        app.setQuitOnLastWindowClosed(True)

    def _on_genome_requested(self, win, path) -> None:
        """A window asks for another genome (its drop-down, the sidebar, a drop): a
        session or a FASTA, opened as a new tab of that window; None asks for one."""
        from genomeflow.widgets.genome_browser_window import session_reference

        if path is None:
            self.pick_genome(win)
            return
        path = Path(path)
        if path.suffix.lower() != gt.SESSION_SUFFIX:
            self.open_reference(path, win)       # a FASTA: its own session next to it
            return
        reference = session_reference(path)
        if reference is None:
            QMessageBox.warning(win, APP_NAME, f"The reference of {path.name} cannot be found.")
            return
        self.show_genome(path, reference, win)

    def show_mapping(self, path: Path) -> bool:
        """A Map to Reference result from RepeatViewer."""
        from genomeflow.widgets.contig_view import ContigViewPanel

        win = QMainWindow()
        win.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        win.setWindowTitle(f"{APP_NAME} — {path.name}")
        win.setStyleSheet(self._style())
        panel = ContigViewPanel(None, win)
        panel.openRequested.connect(self._open_file)
        win.setCentralWidget(panel)
        screen = QGuiApplication.primaryScreen()
        if screen is not None:
            area = screen.availableGeometry()
            win.resize(int(area.width() * 0.85), int(area.height() * 0.85))
        win.destroyed.connect(self._on_window_destroyed)
        self.windows.append(win)
        win.show()
        panel.load(path)
        return True

    def _on_window_destroyed(self, *_args) -> None:
        """Last browser gone: drop the offscreen GPU widget and leave the dock."""
        self.windows = [w for w in self.windows if w is not None]
        try:
            from shiboken6 import isValid

            self.windows = [w for w in self.windows if isValid(w) and w.isVisible()]
        except Exception:
            self.windows = [w for w in self.windows if w.isVisible()]
        if self.windows:
            return
        from genomeflow.ui import gpu_rects

        gpu_rects.shutdown()
        app = QApplication.instance()
        if app is not None and not app.closingDown():
            app.quit()

    def _open_file(self, path) -> None:
        path = Path(path)
        if path.suffix.lower() in (".rvmap", gt.SESSION_SUFFIX):
            self.open_path(path)
        else:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))


def run_app(file: Path | None = None) -> int:
    # files are read on worker threads while the window is up; Python lets a thread
    # hold the interpreter 5 ms at a time by default, so the window answers the mouse
    # in jerks then: 1 ms keeps menus and hovers smooth while tracks load
    sys.setswitchinterval(0.001)
    from genomeflow.ui.gc_tuning import quiet_gc

    quiet_gc()
    argv = [APP_NAME, *sys.argv[1:]]
    app = QApplication(argv)
    install_macos_stderr_fd_filter()
    app.setApplicationName(APP_NAME)
    app.setApplicationDisplayName(APP_NAME)
    app.setOrganizationName("TEtrimmer")
    app.setOrganizationDomain("github.com/qjiangzhao/TEtrimmer")
    apply_theme()
    manager = WindowManager(app)
    opened = manager.open_path(file) if file is not None else manager.open_last()
    return app.exec() if opened else 0
