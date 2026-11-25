"""The window GenomeBrowser starts with when there is nothing to reopen: open a genome
(FASTA) or a saved session, pick a recent one, or drop a file on it. Before, a bare
file dialog came up with no window behind it."""

from __future__ import annotations

import html
from pathlib import Path

from PySide6.QtCore import QMargins, QSettings, Qt, Signal
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import (
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

FASTA_FILTER = "FASTA (*.fa *.fasta *.fna *.fas *.fsa);;All files (*)"
_DIR_KEY = "welcome/last_dir"


class WelcomeWindow(QMainWindow):
    """Open genome… / Open session… and the recent sessions; ``pathChosen`` carries a
    FASTA or session file to open (the window stays until the manager closes it, so a
    cancelled or failed open leaves it there)."""

    pathChosen = Signal(object)

    def __init__(self, app_name: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("WelcomeWindow")
        self.setWindowTitle(app_name)
        self.setAcceptDrops(True)
        from genomebrowser.widgets.genome_navigator import rail_button_qss
        from genomebrowser.widgets.rail_style import flat_list, muted, small_font

        body = QWidget(self)
        body.setObjectName("WelcomeBody")
        outer = QVBoxLayout(body)
        outer.setContentsMargins(40, 36, 40, 28)
        outer.setSpacing(0)
        outer.addStretch(1)
        col = QVBoxLayout()
        col.setSpacing(10)

        title = QLabel(app_name, body)
        f = title.font()
        f.setPointSizeF((f.pointSizeF() or 12.0) * 2.0)
        f.setWeight(f.Weight.DemiBold)
        title.setFont(f)
        col.addWidget(title, 0, Qt.AlignmentFlag.AlignHCenter)
        hint = QLabel("Open a genome (FASTA) or a saved session to start, "
                      "or drop the file here.", body)
        hint.setStyleSheet(f"color: {muted(body)};")
        hint.setWordWrap(True)
        hint.setAlignment(Qt.AlignmentFlag.AlignHCenter)
        col.addWidget(hint)
        col.addSpacing(8)

        row = QHBoxLayout()
        row.setSpacing(10)
        row.addStretch(1)
        self.open_genome_btn = QPushButton("Open genome…", body)
        self.open_session_btn = QPushButton("Open session…", body)
        for b in (self.open_genome_btn, self.open_session_btn):
            b.setObjectName("WelcomeButton")
            b.setFixedHeight(30)
            b.setMinimumWidth(140)
            b.setCursor(Qt.CursorShape.PointingHandCursor)
            b.setAutoDefault(False)
            row.addWidget(b)
        row.addStretch(1)
        body.setStyleSheet(rail_button_qss("WelcomeButton", "QPushButton"))
        self.open_genome_btn.clicked.connect(self.ask_genome)
        self.open_session_btn.clicked.connect(self.ask_session)
        col.addLayout(row)
        col.addSpacing(14)

        self.recent_title = QLabel("Recent", body)
        rf = small_font(body, 1.0)
        rf.setWeight(rf.Weight.DemiBold)
        self.recent_title.setFont(rf)
        self.recent_title.setStyleSheet(f"color: {muted(body)};")
        col.addWidget(self.recent_title)
        self.recent = QListWidget(body)
        flat_list(self.recent)
        self.recent.setMinimumHeight(120)
        self.recent.itemActivated.connect(self._open_item)
        self.recent.itemClicked.connect(self._open_item)
        col.addWidget(self.recent, 1)

        wrap = QHBoxLayout()
        wrap.addStretch(1)
        holder = QWidget(body)
        holder.setLayout(col)
        holder.setMaximumWidth(560)
        holder.setMinimumWidth(360)
        wrap.addWidget(holder, 4)
        wrap.addStretch(1)
        outer.addLayout(wrap, 6)
        outer.addStretch(1)
        self.setCentralWidget(body)
        self.fill_recent()

        screen = QGuiApplication.primaryScreen()
        area = screen.availableGeometry() if screen is not None else None
        self.resize(760, 520)
        if area is not None:
            self.move(area.center() - self.rect().center())

    # ------------------------------------------------------------------ recent

    def fill_recent(self) -> None:
        from genomebrowser.widgets.genome_browser_window import (
            recent_sessions,
            session_reference,
        )
        from genomebrowser.widgets.rail_style import muted

        self.recent.clear()
        for session in recent_sessions():
            ref = session_reference(session)
            name = ref.name if ref is not None else session.name
            item = QListWidgetItem()
            item.setData(Qt.ItemDataRole.UserRole, str(session))
            item.setToolTip(str(session))
            if ref is None:                    # its genome has moved or gone
                item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEnabled)
                item.setToolTip(f"{session}\nThe genome of this session cannot be found.")
            # the genome's name, its folder small and grey under it
            label = QLabel(self.recent)
            label.setTextFormat(Qt.TextFormat.RichText)
            label.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents, True)
            label.setContentsMargins(6, 4, 6, 4)
            grey = muted(self)
            label.setText(f"<div>{html.escape(name)}</div><div style='color:{grey};"
                          f" font-size:small'>{html.escape(str(session.parent))}</div>")
            hint = label.sizeHint()
            item.setSizeHint(hint.grownBy(QMargins(0, 2, 0, 4)))
            self.recent.addItem(item)
            self.recent.setItemWidget(item, label)
        has = self.recent.count() > 0
        self.recent_title.setVisible(has)
        self.recent.setVisible(has)

    def _open_item(self, item: QListWidgetItem) -> None:
        path = item.data(Qt.ItemDataRole.UserRole)
        if path and item.flags() & Qt.ItemFlag.ItemIsEnabled:
            self.pathChosen.emit(Path(path))

    # ------------------------------------------------------------------- files

    def _start_dir(self) -> str:
        return str(QSettings().value(_DIR_KEY, "") or "")

    def _pick(self, title: str, filt: str) -> None:
        name, _f = QFileDialog.getOpenFileName(self, title, self._start_dir(), filt)
        if name:
            QSettings().setValue(_DIR_KEY, str(Path(name).parent))
            self.pathChosen.emit(Path(name))

    def ask_genome(self) -> None:
        self._pick("Open a genome", FASTA_FILTER)

    def ask_session(self) -> None:
        from genomebrowser.backends import genome_tracks as gt

        self._pick("Open a session",
                   f"Browser sessions (*{gt.SESSION_SUFFIX});;All files (*)")

    # -------------------------------------------------------------- drag & drop

    def dragEnterEvent(self, event) -> None:  # noqa: N802
        if event.mimeData().hasUrls() and any(u.isLocalFile() for u in event.mimeData().urls()):
            event.acceptProposedAction()

    def dropEvent(self, event) -> None:  # noqa: N802
        for url in event.mimeData().urls():
            if url.isLocalFile():
                event.acceptProposedAction()
                self.pathChosen.emit(Path(url.toLocalFile()))
                return
