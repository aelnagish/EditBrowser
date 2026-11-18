"""Sessions section of the navigator rail: store the current view, load a saved one.

Lists recent ``.rvgb`` sessions under Gene editor. Store / Load open the same
dialogs as File > Save Session… / Open Session…; clicking a recent name opens it in
place of the genome in front, a middle click opens it in a new tab, and its right-click
menu also opens it on the other side of a split window.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QApplication,
    QFrame,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMenu,
    QMessageBox,
    QPushButton,
    QSizePolicy,
    QVBoxLayout,
    QWidget,
)

from genomeflow.widgets.genome_navigator import (RAIL_FIELD_H, _fit_list_scroll, _ListRow,
                                                 _palette_colors, _PixelScrollArea,
                                                 _search_icon, _small_font, rail_button_qss)

SESSION_LIST_ROWS = 30      # recent sessions shown before the list scrolls
SESSION_ROW_H = 36          # one session row: name, folder under it


def session_tip_lines(path: Path) -> list[str]:
    """Info-window lines of a session file: its name, where it is, the genome and
    tracks it opens, and when it was last saved."""
    import time

    from genomeflow.backends import genome_tracks as gt

    path = Path(path)
    lines = [path.name, str(path)]
    try:
        data = gt.read_session(path)
    except Exception:  # noqa: BLE001 - a damaged file still gets its name and path
        data = None
    if data:
        ref = Path(data.get("reference") or "")
        if ref.name:
            lines.append(f"Genome: {ref.name}")
        n = len(data.get("tracks") or ())
        lines.append(f"Tracks: {n:,}")
    try:
        lines.append("Saved: " + time.strftime("%Y-%m-%d %H:%M",
                                               time.localtime(path.stat().st_mtime)))
    except OSError:
        pass
    lines.append("Click to open · middle-click: new tab · right-click: more")
    return lines


class SessionsPanel(QWidget):
    """New / Save / Load, then the recent ``.rvgb`` sessions: the current one on top
    and tinted, a filter, and right-click to open elsewhere, rename or remove."""

    loadRequested = Signal(object)   # Path | None (None → pick a file)
    storeRequested = Signal(object)  # Path | None (None → pick a file)
    newRequested = Signal()          # a new genome tab: pick a genome, then add files
    renamed = Signal(object, object)  # old Path, new Path
    # Path, "replace" | "tab" | "side": in place of the genome in front, in a new tab,
    # or on the other side of the window
    openInRequested = Signal(object, str)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        muted = _palette_colors(self)[2].name()
        self._muted = muted
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(4)

        actions = QHBoxLayout()
        actions.setContentsMargins(0, 0, 0, 0)
        actions.setSpacing(4)
        from genomeflow.widgets.track_item_popup import HoverTipBinder

        self._hints = HoverTipBinder(self)
        self.new = QPushButton("New", self)
        self._hints.bind(self.new, "New session",
                         "A new genome tab: pick the genome, then add its files",
                         compact=False)
        self.new.clicked.connect(self.newRequested)
        self.store = QPushButton("Save", self)
        self._hints.bind(self.store, "Save the session",
                         "The genome, tracks, view and bookmarks, as a .rvgb file",
                         compact=False)
        self.store.clicked.connect(lambda: self.storeRequested.emit(None))
        self.load = QPushButton("Load…", self)
        self._hints.bind(self.load, "Load a session",
                         "Open a saved genome browser session (.rvgb)", compact=False)
        self.load.clicked.connect(lambda: self.loadRequested.emit(None))
        # the same buttons as the rest of the side panel: all alike, none in colour
        for b, name in ((self.new, "sessNew"), (self.store, "sessSave"),
                        (self.load, "sessLoad")):
            b.setObjectName(name)
            b.setStyleSheet(rail_button_qss(name, "QPushButton"))
        for b in (self.new, self.store, self.load):
            b.setAutoDefault(False)
            b.setDefault(False)
            b.setFixedHeight(RAIL_FIELD_H)
            b.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
            actions.addWidget(b, 1)
        box.addLayout(actions)

        self.filter = QLineEdit(self)
        self.filter.setPlaceholderText("Filter sessions…")
        self.filter.setFixedHeight(RAIL_FIELD_H)
        self.filter.setClearButtonEnabled(True)
        self.filter.addAction(_search_icon(muted), QLineEdit.ActionPosition.LeadingPosition)
        self.filter.textChanged.connect(lambda _t: self._rebuild())
        box.addWidget(self.filter)

        # kept for callers: the current session's name (the list shows it on top)
        self.current = QLabel("", self)
        self.current.hide()

        head_row = QHBoxLayout()
        head_row.setContentsMargins(0, 0, 0, 0)
        head = QLabel("Recent", self)
        head.setFont(_small_font(head.font()))
        head.setStyleSheet(f"color: {muted};")
        head_row.addWidget(head)
        head_row.addStretch(1)
        self.count = QLabel("", self)
        self.count.setFont(_small_font(self.count.font()))
        self.count.setStyleSheet(f"color: {muted};")
        head_row.addWidget(self.count)
        box.addLayout(head_row)
        list_body = QWidget(self)
        self._list = QVBoxLayout(list_body)
        self._list.setContentsMargins(0, 0, 0, 0)
        self._list.setSpacing(2)
        self._list.setAlignment(Qt.AlignmentFlag.AlignTop)
        self.scroll = _PixelScrollArea(self)
        self.scroll.setWidget(list_body)
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scroll.viewport().setAutoFillBackground(False)
        box.addWidget(self.scroll)
        self.empty = QLabel("No stored sessions yet. Save the current view, or Load… "
                            "a .rvgb file.", self)
        self.empty.setWordWrap(True)
        self.empty.setStyleSheet(f"color: {muted};")
        box.addWidget(self.empty)
        self._current_path: Path | None = None
        self._paths: list[Path] = []
        self._selected: list[Path] = []
        self.setFocusPolicy(Qt.FocusPolicy.ClickFocus)   # Delete removes the picked
        # the same list in every window and tab: any change to the recent sessions
        # (saved, opened, renamed, removed anywhere) refreshes this one too
        from genomeflow.widgets import genome_browser_window as gbw

        gbw.recent_sessions_hub().changed.connect(self._recent_changed)

    def refresh(self, current: Path | None = None,
                recent: list[Path] | None = None) -> None:
        """Update the current session and the recent list."""
        from genomeflow.widgets import genome_browser_window as gbw

        self._current_path = Path(current) if current else None
        cur = self._current_path
        if cur is not None and cur.is_file():
            self.current.setText(f"Current: {cur.name}")
        else:
            self.current.clear()
        paths = list(recent) if recent is not None else gbw.recent_sessions()
        # the current session at the top of the list
        shown: list[Path] = []
        if cur is not None and cur.is_file():
            shown.append(cur)
        for p in paths:
            if p not in shown and p.is_file():
                shown.append(p)
        self._paths = shown
        self._selected = [p for p in getattr(self, "_selected", []) if p in shown]
        self._rebuild()

    def _recent_changed(self) -> None:
        if not getattr(self, "_refreshing", False):
            self.refresh(self._current_path)

    def _rebuild(self) -> None:
        while self._list.count():
            w = self._list.takeAt(0).widget()
            if w is not None:
                w.hide()          # off screen now, not only once Qt deletes it
                w.deleteLater()
        q = self.filter.text().strip().lower()
        rows = self._shown_paths()
        row_h = SESSION_ROW_H
        for path in rows:
            row = _ListRow(path.name, str(path.parent), name_first=True,
                           show_note=False, tip_delay_ms=0, parent=self.scroll.widget())
            if path == self._current_path:
                row.setProperty("current", True)        # its name stays bold
            else:
                # only the session open now is in bold
                tf = row.title.font()
                tf.setWeight(QFont.Weight.Normal)
                row.title.setFont(tf)
            # the rounded info window: name, full path, genome, tracks, when saved
            self._hints.bind(row, *session_tip_lines(path), compact=False)
            if path in self._selected:
                # picked with Cmd / Shift for Remove from list
                row.setStyleSheet(
                    "QFrame#navRow { border-radius: 6px; background: rgba(61,123,224,0.16); }")
                row.setProperty("selected", True)
            row.clicked.connect(lambda p=path: self._row_clicked(p))
            row.middleClicked.connect(lambda p=path: self.openInRequested.emit(p, "tab"))
            row.menuRequested.connect(lambda pos, p=path: self._row_menu(p, pos))
            self._list.addWidget(row)
            row_h = max(row_h, row.sizeHint().height())
        _fit_list_scroll(self.scroll, len(rows), row_h + self._list.spacing(),
                         max_rows=SESSION_LIST_ROWS)
        n = len(self._paths)
        self.count.setText("" if n < 2 else (f"{len(rows):,} of {n:,}" if q else f"{n:,}"))
        self.empty.setText("Nothing matches." if q and not rows else
                           "No stored sessions yet. Save the current view, or Load… "
                           "a .rvgb file.")
        self.empty.setVisible(not rows)

    def _row_clicked(self, path: Path) -> None:
        """A click opens the session; Cmd / Ctrl-click picks it (or drops it) and
        Shift-click picks the range, for Remove from list (Delete key or menu)."""
        mods = QApplication.keyboardModifiers()
        rows = self._shown_paths()
        if mods & (Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.MetaModifier):
            self.select_sessions([p for p in self._selected if p != path]
                                 if path in self._selected else self._selected + [path])
            self._anchor = path
        elif mods & Qt.KeyboardModifier.ShiftModifier and path in rows:
            # the range from the last picked (or clicked) session, else from the top
            anchor = getattr(self, "_anchor", None)
            if anchor not in rows:
                anchor = self._selected[-1] if self._selected else rows[0]
                self._anchor = anchor
            a = rows.index(anchor)
            b = rows.index(path)
            self.select_sessions(rows[min(a, b):max(a, b) + 1])
        else:
            self._anchor = path
            if self._selected:
                self.select_sessions([])
            self.loadRequested.emit(path)
            return
        self.setFocus(Qt.FocusReason.MouseFocusReason)

    def _shown_paths(self) -> list[Path]:
        q = self.filter.text().strip().lower()
        return [p for p in self._paths if not q or q in str(p).lower()]

    def select_sessions(self, paths: list[Path]) -> None:
        self._selected = [Path(p) for p in paths]
        self._rebuild()

    def keyPressEvent(self, event) -> None:  # noqa: N802
        if event.key() in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace) and self._selected:
            self.remove_sessions(list(self._selected))
            event.accept()
            return
        if event.key() == Qt.Key.Key_Escape and self._selected:
            self.select_sessions([])
            event.accept()
            return
        super().keyPressEvent(event)

    def _row_menu(self, path: Path, pos) -> None:
        """Right-click on a recent session: where to open it, rename, remove (all the
        picked sessions when it is one of several picked)."""
        if path in self._selected and len(self._selected) > 1:
            picked = list(self._selected)
            menu = QMenu(self)
            menu.addAction(f"Remove {len(picked)} sessions from list",
                           lambda: self.remove_sessions(picked))
            menu.exec(pos)
            return
        self.session_menu(path, more=True).exec(pos)

    def session_menu(self, path: Path, more: bool = False) -> QMenu:
        menu = QMenu(self)
        menu.addAction("Open", lambda: self.openInRequested.emit(path, "replace"))
        menu.addAction("Open in new tab", lambda: self.openInRequested.emit(path, "tab"))
        menu.addAction("Open to the side", lambda: self.openInRequested.emit(path, "side"))
        if more:
            menu.addSeparator()
            import platform as _platform

            from genomeflow.ui.platform import reveal_in_file_manager

            reveal = ("Reveal in Finder" if _platform.system() == "Darwin"
                      else "Show in Explorer" if _platform.system() == "Windows"
                      else "Show in File Manager")
            menu.addAction(reveal, lambda: reveal_in_file_manager(Path(path)))
            menu.addAction("Copy file path",
                           lambda: QApplication.clipboard().setText(str(path)))
            menu.addSeparator()
            menu.addAction("Rename…", lambda: self.rename_session(path))
            menu.addAction("Remove from list", lambda: self.remove_session(path))
        return menu

    def remove_session(self, path: Path) -> None:
        """Off the recent list; the file stays where it is."""
        self.remove_sessions([path])

    def remove_sessions(self, paths: list[Path]) -> None:
        """Several sessions off the recent list at once; the files stay."""
        from genomeflow.widgets import genome_browser_window as gbw

        for p in paths:
            gbw.forget_session(Path(p))
        self._selected = []
        self.refresh(self._current_path)

    def rename_session(self, path: Path, name: str | None = None) -> Path | None:
        """Rename the session file (in its folder); the recent list follows."""
        from genomeflow.backends import genome_tracks as gt
        from genomeflow.widgets import genome_browser_window as gbw

        path = Path(path)
        if name is None:
            stem = path.name[:-len(gt.SESSION_SUFFIX)] if path.name.endswith(
                gt.SESSION_SUFFIX) else path.stem
            dlg = QInputDialog(self)
            dlg.setWindowTitle("Rename session")
            dlg.setLabelText("Name:")
            dlg.setTextValue(stem)
            dlg.setMinimumWidth(480)
            if dlg.exec() != QInputDialog.DialogCode.Accepted:
                return None
            name = dlg.textValue()
        name = (name or "").strip()
        if not name or "/" in name or "\\" in name:
            return None
        if not name.endswith(gt.SESSION_SUFFIX):
            name += gt.SESSION_SUFFIX
        target = path.with_name(name)
        if target == path:
            return None
        if target.exists():
            QMessageBox.warning(self, "Rename session", f"{target.name} already exists.")
            return None
        try:
            path.rename(target)
        except OSError as exc:
            QMessageBox.warning(self, "Rename session", f"Could not rename: {exc}")
            return None
        gbw.rename_recent_session(path, target)
        if self._current_path == path:
            self._current_path = target
        self.renamed.emit(path, target)
        self.refresh(self._current_path)
        return target
