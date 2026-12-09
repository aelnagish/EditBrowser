"""The side panel's Online tab (qian 2026-12-09): every track UCSC has for the
online genome in front (a UCSC browser genome or a GenArk assembly), by group, the
open ones ticked. Ticking a track opens it, unticking removes it. The tab shows only
while the view's genome came from the web."""

from __future__ import annotations

import logging
import time
from pathlib import Path

from PySide6.QtCore import QObject, Qt, QThread, QTimer, Signal, Slot
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from genomebrowser.backends import web_files as wf

log = logging.getLogger(__name__)
PAGE = "online"
PENDING_S = 120          # a ticked track that is still opening counts as ticked

# genome address -> (hub, genome) once read; the readers outlive any page
_lists: dict[str, tuple] = {}
_errors: dict[str, str] = {}
_jobs: dict[str, "_Reader"] = {}
_progress: dict[str, float] = {}          # the last fraction told, per address


class _Reader(QThread):
    done = Signal(str)
    progressed = Signal(str, float)

    def __init__(self, url: str) -> None:
        super().__init__()
        self.url = url

    def run(self) -> None:
        from genomebrowser.backends import genome_catalog as gc

        try:
            got = gc.tracks_for(self.url,
                                progress=lambda f: self.progressed.emit(self.url, f))
            if got:
                _lists[self.url] = got
            else:
                _errors[self.url] = "UCSC has no track list for this genome."
        except Exception as exc:  # noqa: BLE001 - shown on the page
            from genomebrowser.backends import web_files as wf

            exc = wf.as_web_error(exc, self.url)
            if isinstance(exc, wf.WebError) and exc.kind:
                log.info("Online tab: %s", exc.detail or exc)
                _errors[self.url] = str(exc)       # plain words already
            else:
                _errors[self.url] = ("Could not read the list of tracks: "
                                     + (str(exc) or type(exc).__name__))
        self.done.emit(self.url)


class _Hub(QObject):
    """Made in the window thread; the readers' signals reach it there (queued). A
    plain function as the slot ran in the reader's own thread: it dropped the last
    reference to the running QThread and Qt aborted the app (qian 2026-12-09)."""
    ready = Signal(str)
    progressed = Signal(str, float)

    @Slot(str, float)
    def on_progress(self, url: str, f: float) -> None:
        _progress[url] = f
        self.progressed.emit(url, f)

    @Slot(str)
    def on_done(self, url: str) -> None:
        try:
            self.ready.emit(url)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")

    @Slot()
    def on_finished(self) -> None:
        for u, j in list(_jobs.items()):
            if j.isFinished():
                _jobs.pop(u, None)
                j.wait(5000)


_hub: _Hub | None = None


def _relay() -> _Hub:
    global _hub
    if _hub is None:
        _hub = _Hub()
    return _hub


def read_list(url: str) -> None:
    """Start reading the track list of ``url`` (once; the answer is kept). Called
    in the window thread."""
    if url in _lists or url in _jobs:
        return
    _errors.pop(url, None)
    hub = _relay()
    job = _Reader(url)
    _jobs[url] = job                 # kept until it has finished
    job.done.connect(hub.on_done)
    job.progressed.connect(hub.on_progress)
    job.finished.connect(hub.on_finished)
    job.start()


def panel_genome_url(panel) -> str:
    """The web address of the genome of ``panel`` ("" for a local or no genome)."""
    sess = getattr(panel, "_session", None)
    if not isinstance(sess, dict) or not getattr(panel, "_data", None):
        return ""
    url = str(sess.get("reference_url") or "")
    path = getattr(panel, "_path", None)
    if not url and path is not None:
        from genomebrowser.backends import web_sessions as wsx

        try:
            url = wsx.genome_url_of(Path(path))
        except Exception:  # noqa: BLE001 - only a guess
            url = ""
    ref = str(sess.get("reference") or "")
    if not url and ref:
        if wf.is_url(ref):
            url = wf.as_url(ref)
        elif wf.is_web_path(ref):
            url = wf.url_of(ref) or ""
    return url


def shown_urls(panel) -> dict[str, int]:
    from genomebrowser.widgets.web_open import _shown_urls

    return _shown_urls(panel)


def sync(panel) -> None:
    """Show or hide the Online tab for the genome of ``panel``; tick its open
    tracks. Called whenever the view's tracks change (never raises)."""
    try:
        rail = getattr(panel, "_rail", None)
        if rail is None or not hasattr(rail, "set_page_hidden"):
            return
        url = panel_genome_url(panel)
        page = getattr(panel, "_online_page", None)
        if not url:
            rail.set_page_hidden(PAGE, True)
            if page is not None:
                page.set_genome("")
            return
        if page is None:
            page = OnlineTracksPage(panel, rail)
            rail.page_layout(PAGE).addWidget(page, 1)
            panel._online_page = page  # noqa: SLF001
        page.set_genome(url)
        rail.set_page_hidden(PAGE, False)
        page.refresh_ticks()
    except Exception:  # noqa: BLE001 - a side panel must not stop the view
        log.exception("Online tab")


def _key(url: str) -> str:
    from genomebrowser.widgets.web_open import _file_key

    return _file_key(url)


def shown_keys(panel) -> dict[str, int]:
    """Track key -> index, for the web tracks open in ``panel``."""
    return {_key(u): i for u, i in shown_urls(panel).items()}


class OnlineTracksPage(QWidget):
    """Filter box, count, a thin progress bar while the list is read, then the
    tracks by group in the app's list look (fills the page)."""

    def __init__(self, panel, rail) -> None:
        super().__init__(rail)
        from genomebrowser.widgets.genome_finder import slim_progress
        from genomebrowser.widgets.genome_navigator import (
            RAIL_FIELD_H,
            _palette_colors,
            _search_icon,
            _small_font,
        )
        from genomebrowser.widgets.track_tree import TrackTree

        self.panel = panel
        self.rail = rail
        self.url = ""
        self._filled = ""              # the address the list shows
        self._pending: dict[str, float] = {}     # key -> when ticked (still opening)
        self._muted = _palette_colors(rail)[2].name()
        small = _small_font(self.font())
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)
        self.filter = QLineEdit(self)
        self.filter.setPlaceholderText("Filter tracks…")
        self.filter.setFixedHeight(RAIL_FIELD_H)
        self.filter.setFont(small)
        self.filter.setClearButtonEnabled(True)
        self.filter.addAction(_search_icon(self._muted),
                              QLineEdit.ActionPosition.LeadingPosition)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(180)
        self._timer.timeout.connect(self._apply_filter)
        self.filter.textChanged.connect(lambda _t: self._timer.start())
        lay.addWidget(self.filter)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        self.count = QLabel("", self)
        self.count.setFont(small)
        self.count.setStyleSheet(f"color: {self._muted};")
        self.count.setWordWrap(True)
        row.addWidget(self.count, 1)
        lay.addLayout(row)
        self.status = QLabel("", self)
        self.status.setFont(small)
        self.status.setWordWrap(True)
        self.status.setStyleSheet(f"color: {self._muted};")
        lay.addWidget(self.status)
        self.bar = slim_progress(self)
        lay.addWidget(self.bar)
        self.retry = QPushButton("Try again", self)
        self.retry.setObjectName("railButton")
        self.retry.setFont(small)
        self.retry.setFixedHeight(RAIL_FIELD_H)
        self.retry.clicked.connect(self._retry)
        self.retry.hide()
        lay.addWidget(self.retry, 0, Qt.AlignmentFlag.AlignLeft)
        self.tree = TrackTree(self, key=_key)   # no "Shown" group (qian 2026-12-09)
        from genomebrowser.widgets.track_tree import sort_button

        self.sort_btn = sort_button(self, self.tree, self._muted, small,
                                    after=self._apply_filter)
        row.addWidget(self.sort_btn, 0, Qt.AlignmentFlag.AlignTop)
        self.tree.setMinimumHeight(120)
        self.tree.confirm_many = self._confirm_many
        self.tree.toggled.connect(self._toggled)
        lay.addWidget(self.tree, 1)
        _relay().ready.connect(self._arrived)
        _relay().progressed.connect(self._progressed)
        rail.pageChanged.connect(self._page_changed)

    # -- the genome ---------------------------------------------------------
    def set_genome(self, url: str) -> None:
        if url == self.url:
            return
        self.url = url
        self._pending.clear()
        if url and self.rail.current_page() == PAGE:
            self._load()
        else:
            self._show_state()

    def _page_changed(self, key: str) -> None:
        try:
            if key == PAGE and self.url:
                self._load()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")

    def _load(self) -> None:
        from genomebrowser.backends import genome_catalog as gc

        if not self.url:
            return
        if gc.genome_source(self.url) is not None and self.url not in _errors:
            read_list(self.url)
        self._show_state()

    def _retry(self) -> None:
        _errors.pop(self.url, None)
        self._load()

    def _arrived(self, url: str) -> None:
        try:
            if url == self.url:
                self._show_state()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")

    def _progressed(self, url: str, f: float) -> None:
        try:
            if url == self.url and url in _jobs:
                from genomebrowser.widgets.genome_finder import set_progress

                set_progress(self.bar, f)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")

    def _show_state(self) -> None:
        from genomebrowser.backends import genome_catalog as gc

        self.retry.hide()
        self.bar.hide()
        self.status.setStyleSheet(f"color: {self._muted};")
        url = self.url
        if not url:
            self._clear()
            return
        if gc.genome_source(url) is None:
            self._clear()
            self.status.setText("UCSC keeps no track list for this genome. Add track "
                                "files with Tracks › Add tracks from the web….")
            self.status.show()
            return
        if url in _lists:
            if self._filled != url:
                _hub, g = _lists[url]
                self.tree.fill(g, set(shown_keys(self.panel)) | set(self._pending))
                self._filled = url
                self._apply_filter()
            self.status.hide()
            self.refresh_ticks()
            return
        self._clear()
        if url in _errors:
            self.status.setText(_errors[url])
            self.status.setStyleSheet("color: #c0392b;")
            self.retry.show()
        elif url in _jobs:
            from genomebrowser.widgets.genome_finder import set_progress

            self.status.setText("Reading the list of tracks from UCSC…")
            set_progress(self.bar, _progress.get(url, -1.0))
        else:
            self.status.setText("The list of tracks is read when this tab is shown.")
        self.status.show()

    def _clear(self) -> None:
        self.tree.clear()
        self._filled = ""
        self.count.setText("")

    # -- ticks --------------------------------------------------------------
    def refresh_ticks(self) -> None:
        """Tick the tracks open in the view (and those still opening)."""
        if not self._filled:
            return
        shown = shown_keys(self.panel)
        now = time.monotonic()
        self._pending = {k: t for k, t in self._pending.items()
                         if k not in shown and now - t < PENDING_S}
        self.tree.set_ticked(set(shown) | set(self._pending))
        self._count()

    def _count(self) -> None:
        if not self._filled:
            return
        n_on = len(self.tree.ticked_keys())
        if self.filter.text().strip():
            self.count.setText(f"{self.tree.matches:,} of {self.tree.total:,} tracks "
                               f"match, {n_on:,} shown")
        else:
            self.count.setText(f"{self.tree.total:,} tracks, {n_on:,} shown")

    def _apply_filter(self) -> None:
        try:
            self.tree.apply_filter(self.filter.text())
            self._count()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")

    def _confirm_many(self, n: int) -> bool:
        return QMessageBox.question(
            self, "Show tracks", f"Show all {n:,} tracks of this set? Each one is a "
            "track in the view.") == QMessageBox.StandardButton.Yes

    def _toggled(self, changes: list) -> None:
        """Ticked: the tracks open in the view. Unticked: they are removed."""
        try:
            from genomebrowser.widgets.web_open import _hub_track_settings

            panel = self.panel
            shown = shown_keys(panel)
            add, gone = [], []
            for t, on in changes:
                k = _key(t.url)
                if on and k not in shown:
                    self._pending[k] = time.monotonic()
                    add.append(t)
                elif not on:
                    self._pending.pop(k, None)
                    if k in shown:
                        gone.append(shown[k])
            if gone:
                panel._remove_tracks(gone)  # noqa: SLF001
            if add:
                panel._load_tracks([Path(t.url) for t in add],  # noqa: SLF001
                                   [_hub_track_settings(t) for t in add], remember=True)
            self._count()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")
