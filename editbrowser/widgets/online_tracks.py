"""The side panel's Online tab (qian 2026-12-09): every track UCSC has for the
online genome in front (a UCSC browser genome or a GenArk assembly), by group, the
open ones ticked. Ticking a track opens it, unticking removes it. The tab shows only
while the view's genome came from the web."""

from __future__ import annotations

import logging
import time
from pathlib import Path

from PySide6.QtCore import QObject, Qt, QThread, QTimer, Signal, Slot
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from editbrowser.backends import web_files as wf

log = logging.getLogger(__name__)
PAGE = "browse"            # the Online tracks section sits on the Browse tab
SECTION = "Online tracks"  # (was a tab of its own until qian 2026-12-13)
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
        from editbrowser.backends import genome_catalog as gc

        try:
            got = gc.tracks_for(self.url,
                                progress=lambda f: self.progressed.emit(self.url, f))

            if got:
                _lists[self.url] = got
            else:
                _errors[self.url] = "There is no list of tracks for this genome."
        except Exception as exc:  # noqa: BLE001 - shown on the page
            from editbrowser.backends import web_files as wf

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
    """The address whose tracks the Online tab lists: the genome's web address, or,
    for a genome file on this computer, its linked or recognised assembly
    (``genome_links``; qian 2026-12-09). "" for none."""
    url = web_genome_url(panel)
    if url:
        return url
    return linked_url(panel)


def local_reference(panel) -> str:
    """The genome file of ``panel`` when it is on this computer ("" otherwise)."""
    sess = getattr(panel, "_session", None)
    if not isinstance(sess, dict) or not getattr(panel, "_data", None):
        return ""
    ref = str(sess.get("reference") or "")
    if not ref or wf.is_url(ref) or wf.is_web_path(ref):
        return ""
    return ref


def linked_url(panel) -> str:
    """For a genome file on this computer: the address of the assembly it is
    linked to (or its file name gives), else ""."""
    sess = getattr(panel, "_session", None)
    if not isinstance(sess, dict) or not getattr(panel, "_data", None):
        return ""
    ref = str(sess.get("reference") or "")
    if not ref or wf.is_url(ref) or wf.is_web_path(ref):
        return ""
    from editbrowser.backends import genome_links as gl

    key = gl.key_for(ref)
    if not key:
        return ""
    if not gl.load_aliases(key, fetch=False) and key not in _alias_jobs:
        # the assembly's other sequence names (chr1 = NC_051336.1): fetched once on
        # a worker; tracks look again when they land (genome_tracks.ALIAS_VERSION)
        import threading

        _alias_jobs.add(key)
        threading.Thread(target=_fetch_aliases, args=(key,), daemon=True,
                         name="chrom-alias").start()
    return gl.key_url(key)


_alias_jobs: set = set()


def _fetch_aliases(key: str) -> None:
    try:
        from editbrowser.backends import genome_links as gl

        if gl.load_aliases(key):
            wf._tell()  # noqa: SLF001 - views draw again (web pieces landed)
    except Exception:  # noqa: BLE001 - names then stay as they are
        log.exception("chromAlias %s", key)


def web_genome_url(panel) -> str:
    """The web address of the genome of ``panel`` ("" for a local or no genome)."""
    sess = getattr(panel, "_session", None)
    if not isinstance(sess, dict) or not getattr(panel, "_data", None):
        return ""
    url = str(sess.get("reference_url") or "")
    path = getattr(panel, "_path", None)
    if not url and path is not None:
        from editbrowser.backends import web_sessions as wsx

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
    from editbrowser.widgets.web_open import _shown_urls

    return _shown_urls(panel)


def sync(panel) -> None:
    """Show or hide the Online tab for the genome of ``panel``; tick its open
    tracks. Called whenever the view's tracks change (never raises)."""
    try:
        rail = getattr(panel, "_rail", None)
        if rail is None or not hasattr(rail, "set_page_hidden"):
            return
        canvas = getattr(panel, "canvas", None)
        online = bool(web_genome_url(panel))
        if canvas is not None and getattr(canvas, "genome_online", None) != online:
            canvas.genome_online = online            # "Online" beside the sequence
            vp = getattr(canvas, "viewport", None)
            if callable(vp):
                vp().update()
        url = panel_genome_url(panel)
        page = getattr(panel, "_online_page", None)
        local = local_reference(panel)
        if not url and not local:
            if page is not None:
                page.section.holder.hide()
                page.set_genome("")
            return
        if page is None:
            sec = rail.add_section(SECTION)
            sec.set_open(False)            # the list is read from UCSC when opened
            page = OnlineTracksPage(panel, rail)
            page.section = sec
            sec.content.addWidget(page)
            sec.toggled.connect(page._section_toggled)
            panel._online_page = page  # noqa: SLF001
        # a genome file on this computer: the section stays, to link it by hand (qian)
        page.section.holder.show()
        page.set_local(local)
        page.set_genome(url)
        page.refresh_ticks()
    except Exception:  # noqa: BLE001 - a side panel must not stop the view
        log.exception("Online tab")


def _key(url: str) -> str:
    from editbrowser.widgets.web_open import _file_key

    return _file_key(url)


def shown_keys(panel) -> dict[str, int]:
    """Track key -> index, for the web tracks open in ``panel``."""
    return {_key(u): i for u, i in shown_urls(panel).items()}


class OnlineTracksPage(QWidget):
    """Filter box, count, a thin progress bar while the list is read, then the
    tracks by group in the app's list look (fills the page)."""

    def __init__(self, panel, rail) -> None:
        super().__init__(rail)
        from editbrowser.widgets.genome_finder import slim_progress
        from editbrowser.widgets.genome_navigator import (
            RAIL_FIELD_H,
            _palette_colors,
            _search_icon,
            _small_font,
        )
        from editbrowser.widgets.track_tree import TrackTree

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
        # a genome file on this computer: which genome online it is (qian 2026-12-09)
        self.local = ""
        self._build_link_card(lay, small, RAIL_FIELD_H)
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
        from editbrowser.widgets.track_tree import sort_button

        self.sort_btn = sort_button(self, self.tree, self._muted, small,
                                    after=self._apply_filter)
        row.addWidget(self.sort_btn, 0, Qt.AlignmentFlag.AlignTop)
        self.tree.setMinimumHeight(320)    # a section of Browse: a list of fixed room
        self.tree.confirm_many = self._confirm_many
        self.tree.toggled.connect(self._toggled)
        lay.addWidget(self.tree, 1)
        self._spacer = QWidget(self)      # fills the page while the list is hidden
        lay.addWidget(self._spacer, 1)
        self._spacer.hide()
        _relay().ready.connect(self._arrived)
        _relay().progressed.connect(self._progressed)
        rail.pageChanged.connect(self._page_changed)

    # -- the genome ---------------------------------------------------------
    def set_local(self, ref: str) -> None:
        """``ref``: the genome file on this computer ("" for a web genome)."""
        self.local = ref
        self._show_link()

    def _build_link_card(self, lay, small, field_h: int) -> None:
        """A small rounded card on top: the genome file, whether it is linked to
        a genome online, and the buttons (qian 2026-12-10: tidy, nothing floating)."""
        from editbrowser.widgets.genome_navigator import rail_button_qss

        pal = self.palette()
        win = pal.color(pal.ColorRole.Window)
        dark = win.lightness() < 128
        fill = win.lighter(118 if dark else 104).name()
        edge = (win.lighter(150) if dark else win.darker(115)).name()
        self.link_card = QFrame(self)
        self.link_card.setObjectName("onlineLinkCard")
        self.link_card.setStyleSheet(
            f"QFrame#onlineLinkCard {{ background: {fill}; border: 1px solid {edge};"
            " border-radius: 8px; }"
            "QFrame#onlineLinkCard QLabel { background: transparent; border: none; }")
        card = QVBoxLayout(self.link_card)
        card.setContentsMargins(10, 8, 10, 9)
        card.setSpacing(3)
        bold = QFont(small)
        bold.setWeight(QFont.Weight.DemiBold)
        self.link_name = QLabel("", self.link_card)
        self.link_name.setFont(bold)
        self.link_name.setMinimumWidth(1)
        card.addWidget(self.link_name)
        self.link_state = QLabel("", self.link_card)
        self.link_state.setFont(small)
        self.link_state.setWordWrap(True)
        card.addWidget(self.link_state)
        self.link_text = QLabel("", self.link_card)
        self.link_text.setFont(small)
        self.link_text.setWordWrap(True)
        self.link_text.setStyleSheet(f"color: {self._muted};")
        card.addWidget(self.link_text)
        card.addSpacing(4)
        links = QHBoxLayout()
        links.setContentsMargins(0, 0, 0, 0)
        links.setSpacing(6)
        self.link_btn = QPushButton("Link to an online genome…", self.link_card)
        self.unlink_btn = QPushButton("Unlink", self.link_card)
        qss = rail_button_qss("railButton", "QPushButton")
        for b in (self.link_btn, self.unlink_btn):
            b.setObjectName("railButton")
            b.setStyleSheet(qss)
            b.setFont(small)
            b.setFixedHeight(field_h)
            b.setCursor(Qt.CursorShape.PointingHandCursor)
            links.addWidget(b)
        links.addStretch(1)
        card.addLayout(links)
        self.link_btn.setToolTip("Pick the genome online (UCSC, GenArk) that this file "
                                 "is; its sequence names and lengths are checked")
        self.unlink_btn.setToolTip("This file is not that genome: stop offering its "
                                   "online tracks")
        self.link_btn.clicked.connect(self._link)
        self.unlink_btn.clicked.connect(self._unlink)
        lay.addWidget(self.link_card)
        self.link_card.hide()

    def _show_link(self) -> None:
        from editbrowser.backends import genome_links as gl

        ref = self.local
        self.link_card.setVisible(bool(ref))
        if not ref:
            self._spacer.hide()
            return
        key = gl.key_for(ref)
        name = Path(ref).name
        self.link_name.setText(name)
        self.link_name.setToolTip(ref)
        if not key:
            self.link_state.setText("On this computer, not linked")
            self.link_state.setStyleSheet(f"color: {self._muted};")
            self.link_text.setText("Link it to the same genome online to add "
                                   "UCSC tracks for it.")
            self.link_text.show()
            self.link_btn.setText("Link to an online genome…")
            self.unlink_btn.hide()
        else:
            how = "linked by you" if gl.linked_key(ref) else "found from the file name"
            self.link_state.setText(f"Linked to <b>{key}</b> online ({how})")
            self.link_state.setStyleSheet("")
            self.link_text.hide()
            self.link_btn.setText("Change…")
            self.unlink_btn.show()
        for w in (self.filter, self.count, self.sort_btn, self.tree):
            w.setVisible(bool(key))
        self._spacer.setVisible(not key)

    def _link(self) -> None:
        try:
            from editbrowser.widgets.web_open import link_genome

            link_genome(self.panel)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")

    def _unlink(self) -> None:
        try:
            from editbrowser.backends import genome_links as gl

            if self.local:
                gl.set_link(self.local, "-")
                sync(self.panel)
                self._show_link()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")

    def set_genome(self, url: str) -> None:
        if url == self.url:
            return
        self.url = url
        self._pending.clear()
        if url and self._shown():
            self._load()
        else:
            self._show_state()

    def _shown(self) -> bool:
        """The Browse tab in front with the Online tracks section open."""
        sec = getattr(self, "section", None)
        return self.rail.current_page() == PAGE and (
            sec is None or sec.head.isChecked())

    def _page_changed(self, key: str) -> None:
        try:
            if key == PAGE and self.url and self._shown():
                self._load()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")

    def _section_toggled(self, on: bool) -> None:
        try:
            if on and self.url and self._shown():
                self._load()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")

    def _load(self) -> None:
        from editbrowser.backends import genome_catalog as gc

        if not self.url:
            return
        if gc.list_source(self.url) and self.url not in _errors:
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
                from editbrowser.widgets.genome_finder import set_progress

                set_progress(self.bar, f)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Online tab")

    def _show_state(self) -> None:
        from editbrowser.backends import genome_catalog as gc

        self.retry.hide()
        self.bar.hide()
        self.status.setStyleSheet(f"color: {self._muted};")
        url = self.url
        if not url:
            self._clear()
            return
        if not gc.list_source(url):
            self._clear()
            self.status.setText("The source of this genome keeps no list of tracks "
                                "for it. Add track files with Tracks › Add tracks "
                                "from the web….")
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
            from editbrowser.widgets.genome_finder import set_progress

            self.status.setText(f"Reading the list of tracks from {gc.list_source(url)}…")
            set_progress(self.bar, _progress.get(url, -1.0))
        else:
            self.status.setText("The list of tracks is read when this section is opened.")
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
            from editbrowser.widgets.web_open import _hub_track_settings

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
