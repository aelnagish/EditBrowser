"""Sessions section of the navigator rail: store the current view, load a saved one.

Lists recent ``.rvgb`` sessions under Gene editor. Store / Load open the same
dialogs as File > Save Session… / Open Session…; clicking a recent name loads it.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSizePolicy,
    QVBoxLayout,
    QWidget,
)

from genomeflow.widgets.genome_navigator import _ListRow, _palette_colors


class SessionsPanel(QWidget):
    """Store current session, load one, and open a recent ``.rvgb``."""

    loadRequested = Signal(object)   # Path | None (None → pick a file)
    storeRequested = Signal(object)  # Path | None (None → pick a file)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        muted = _palette_colors(self)[2].name()
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(6)

        actions = QHBoxLayout()
        actions.setContentsMargins(0, 0, 0, 0)
        actions.setSpacing(6)
        self.store = QPushButton("Store current…", self)
        self.store.setAutoDefault(False)
        self.store.setDefault(False)
        self.store.setToolTip("Save the genome, tracks, view and bookmarks as a "
                              ".rvgb session")
        self.store.clicked.connect(lambda: self.storeRequested.emit(None))
        self.load = QPushButton("Load…", self)
        self.load.setAutoDefault(False)
        self.load.setDefault(False)
        self.load.setToolTip("Open a saved genome browser session (.rvgb)")
        self.load.clicked.connect(lambda: self.loadRequested.emit(None))
        for b in (self.store, self.load):
            b.setSizePolicy(QSizePolicy.Policy.Minimum, QSizePolicy.Policy.Fixed)
            actions.addWidget(b)
        actions.addStretch(1)
        box.addLayout(actions)

        self.current = QLabel("", self)
        self.current.setWordWrap(True)
        self.current.setStyleSheet(f"color: {muted};")
        box.addWidget(self.current)

        head = QLabel("Recent", self)
        hf = QFont(head.font())
        hf.setWeight(QFont.Weight.DemiBold)
        head.setFont(hf)
        box.addWidget(head)
        self._list = QVBoxLayout()
        self._list.setContentsMargins(0, 0, 0, 0)
        self._list.setSpacing(2)
        box.addLayout(self._list)
        self.empty = QLabel("No stored sessions yet. Store the current view, or Load… "
                            "a .rvgb file.", self)
        self.empty.setWordWrap(True)
        self.empty.setStyleSheet(f"color: {muted};")
        box.addWidget(self.empty)
        self._current_path: Path | None = None

    def refresh(self, current: Path | None = None,
                recent: list[Path] | None = None) -> None:
        """Update the current-session line and the recent list."""
        from genomeflow.widgets import genome_browser_window as gbw

        self._current_path = Path(current) if current else None
        if self._current_path is not None and self._current_path.is_file():
            self.current.setText(f"Current: {self._current_path.name}")
            self.current.setToolTip(str(self._current_path))
            self.current.show()
        else:
            self.current.hide()
            self.current.clear()

        while self._list.count():
            w = self._list.takeAt(0).widget()
            if w is not None:
                w.deleteLater()

        paths = list(recent) if recent is not None else gbw.recent_sessions()
        # Keep current at the top of the list when it is among the recent ones.
        shown: list[Path] = []
        if self._current_path is not None and self._current_path.is_file():
            shown.append(self._current_path)
        for p in paths:
            if p not in shown and p.is_file():
                shown.append(p)
        for path in shown[:12]:
            tip = [path.name, str(path.parent)]
            row = _ListRow(path.name, str(path.parent), tip_lines=tip,
                           name_first=True, show_note=False, tip_delay_ms=0,
                           parent=self)
            row.clicked.connect(lambda p=path: self.loadRequested.emit(p))
            self._list.addWidget(row)
        self.empty.setVisible(not shown)
