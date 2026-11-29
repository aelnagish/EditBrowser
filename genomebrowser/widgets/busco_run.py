"""BUSCO in the gene editor (``backends.busco``): Tools › BUSCO genes…
opens the BUSCO window (run, every BUSCO gene with its call as the models are now,
click to go there, find the missing ones in the genome); the Curate page shows the
score in one line that follows every edit."""
from __future__ import annotations

import subprocess
import sys
import threading
from pathlib import Path

from PySide6.QtCore import QSettings, QSize, Qt, QTimer, QUrl
from PySide6.QtGui import QColor, QDesktopServices, QPainter
from PySide6.QtWidgets import (QApplication, QComboBox, QFileDialog, QHBoxLayout,
                               QHeaderView, QInputDialog, QLabel, QLineEdit, QMenu,
                               QMessageBox, QSizePolicy, QTableWidget,
                               QTableWidgetItem, QVBoxLayout, QWidget)

from genomebrowser.backends import busco
from genomebrowser.widgets import rail_style as rs

LINEAGE_KEY = "busco/lineage"
TITLE = "BUSCO genes"
# the bar and the status words: complete blue, duplicated light blue, fragmented
# orange, too long violet, missing grey (none of them the problem red)
COLORS = {"S": "#3d7be0", "D": "#9cc0f0", "L": "#8e6cc0", "F": "#f0a030", "M": "#b8b8b8"}
SHOW = (("To look at", "FDLM"), ("All", "SDLFM"), ("Fragmented", "F"),
        ("Duplicated", "D"), ("Too long", "L"), ("Missing", "M"), ("Complete", "SDL"),
        ("Changed since the run", "changed"))


# ------------------------------------------------------------------ helpers


def install_pyhmmer(parent) -> bool:
    """Offer to install pyhmmer into the Python the app runs on."""
    cmd = [sys.executable, "-m", "pip", "install", "pyhmmer"]
    ask = QMessageBox.question(
        parent, TITLE,
        "BUSCO genes are searched with pyhmmer (HMMER for Python), which is not "
        "installed.\n\nInstall it now? This runs:\n" + " ".join(cmd))
    if ask != QMessageBox.StandardButton.Yes:
        return False
    from genomebrowser.widgets import dialogs

    bar = dialogs.ProgressDialog(parent, TITLE, "Installing pyhmmer…", busy=True)
    bar.show()
    out: dict = {}

    def work():
        try:
            out["r"] = subprocess.run(cmd, capture_output=True, text=True, timeout=900)
        except (OSError, subprocess.SubprocessError) as exc:
            out["e"] = str(exc)

    th = threading.Thread(target=work, daemon=True)
    th.start()
    while th.is_alive():
        QApplication.processEvents()
        th.join(0.05)
    bar.close()
    r = out.get("r")
    if r is None or r.returncode != 0:
        tail = (out.get("e") or (r.stderr if r is not None else "") or "")[-600:]
        QMessageBox.warning(parent, TITLE, "pyhmmer could not be installed. Run this in a "
                            f"terminal, then try again:\n\n{' '.join(cmd)}\n\n{tail}")
        return False
    import importlib

    importlib.invalidate_caches()
    if not busco.available():
        QMessageBox.information(parent, TITLE, "pyhmmer is installed. Restart "
                                "GenomeBrowser to use it.")
        return False
    return True


def pick_lineage(parent, start=None) -> Path | None:
    """A lineage folder (asked for, the last one offered first)."""
    s = QSettings()
    kept = str(s.value(LINEAGE_KEY, "") or "")
    name = QFileDialog.getExistingDirectory(
        parent, "BUSCO lineage (for example busco_downloads/lineages/fungi_odb10)",
        kept or str(start or Path.home()))
    if not name:
        return None
    found = busco.find_lineages(name)
    if not found:
        QMessageBox.warning(parent, TITLE, "No BUSCO lineage in that folder. Choose a "
                            "lineage folder (it holds hmms/ and scores_cutoff), or the "
                            "busco_downloads folder BUSCO made.")
        return None
    if len(found) > 1:
        names = [p.name for p in found]
        got, ok = QInputDialog.getItem(parent, TITLE, "Lineage:", names, 0, False)
        if not ok:
            return None
        found = [found[names.index(got)]]
    s.setValue(LINEAGE_KEY, str(found[0]))
    return found[0]


def out_path(track_path, lin_name: str, suffix: str = busco.BUSCO_SUFFIX) -> Path:
    p = Path(track_path)
    stem = p.name
    for ext in (".gz", ".gff3", ".gff", ".gtf"):
        if stem.lower().endswith(ext):
            stem = stem[: -len(ext)]
    return p.with_name(f"{stem}.{lin_name}{suffix}")


def fetch_of(editor, t):
    """(transcript, gene) -> fetch(start, end) for that gene's sequence, on any
    sequence of the genome (not only the one shown)."""
    review = getattr(editor, "review", None)
    if review is None or not hasattr(review, "_fetch_for"):
        return None
    return lambda _tx, g: review._fetch_for(t, g)


def genome_sequences(editor, t):
    """(annotation seqid, bases) of every sequence in the genome FASTA."""
    owner = editor.owner
    fai = getattr(owner, "_fai", {}) or {}
    path = owner._reference_fasta()
    if not fai or path is None:
        return
    from genomebrowser.backends import genome_tracks as gt

    for name, entry in fai.items():
        yield t.seqid_for(name), gt.fetch_sequence(path, entry)


def _in_background(parent, text: str, total: int, work, wait: bool) -> dict:
    """Run ``work(state)`` in a thread behind a progress window with Stop; ``state``
    has done/total/stop; returns it (``error`` when it raised)."""
    state = {"done": 0, "total": total, "stop": False}

    def run():
        try:
            state["result"] = work(state)
        except Exception as exc:                     # noqa: BLE001 - shown by the caller
            state["error"] = exc

    if wait:
        run()
        return state
    # the app's own progress window (not Qt's blue one; qian 2026-11-29). Only its
    # Stop button stops the work: QProgressDialog sent "canceled" when it was closed
    # at the end, so every finished run was thrown away (nothing showed after it)
    from genomebrowser.widgets import dialogs

    bar = dialogs.ProgressDialog(parent, TITLE, text)
    bar._cancel_btn.setText("Stop")
    bar.show()
    th = threading.Thread(target=run, name="busco", daemon=True)
    th.start()
    while th.is_alive():
        QApplication.processEvents()
        if bar._canceled:
            state["stop"] = True
        n, tot = state["done"], max(1, state["total"])
        bar.set_fraction(min(n, tot - 1) / tot)
        bar.set_status(f"{n:,} of {tot:,}")
        th.join(0.1)
    bar.close()
    return state


def _open_or_reread(editor, out: Path) -> None:
    canvas = editor.canvas
    for x in list(getattr(canvas, "tracks", ())):       # read again when run twice
        if str(getattr(x, "path", "")) == str(out):
            x.__dict__.pop("_domain_notes", None)
    if not any(str(getattr(x, "path", "")) == str(out) for x in canvas.tracks):
        editor.owner._load_tracks([out])


# ------------------------------------------------------------------ run, find


def check_busco(editor, path=None, wait: bool = False):
    """Run BUSCO for the editor's track. ``path``: the lineage (else asked for);
    ``wait``: no progress window and no BUSCO window (tests). Returns the results
    file, or None."""
    t = editor.track()
    if t is None:
        return None
    parent = editor.owner
    quiet = getattr(editor, "_quiet", False)
    if not busco.available() and (quiet or not install_pyhmmer(parent)):
        return None
    lin_path = Path(path) if path is not None else pick_lineage(parent, Path(t.path).parent)
    if lin_path is None:
        return None
    try:
        lin = busco.read_lineage(lin_path)
    except (OSError, ValueError) as exc:
        QMessageBox.warning(parent, TITLE, f"Could not read the lineage.\n\n{exc}")
        return None
    fetch = editor._fetch()
    prots, gene_of = busco.proteins_of(t.doc, fetch, fetch_of(editor, t))
    if not prots:
        QMessageBox.information(parent, TITLE, "No gene here has a CDS.")
        return None

    def work(state):
        def progress(done, total):
            state["done"], state["total"] = done, total

        return busco.search(lin, prots, progress=progress, stop=lambda: state["stop"])

    state = _in_background(parent, f"Searching {len(prots):,} proteins for the "
                           f"{len(lin.ids()):,} BUSCO genes of {lin.name}…",
                           len(lin.ids()), work, wait)
    if state.get("error") is not None:
        QMessageBox.warning(parent, TITLE, f"The search stopped.\n\n{state['error']}")
        return None
    if state["stop"]:
        return None
    out = out_path(t.path, lin.name)
    try:
        res = busco.classify(lin, state.get("result") or {}, gene_of)
        done = busco.results(t.doc, fetch, res, prots)
        out.write_text("\n".join(done.lines) + "\n")
    except Exception as exc:                         # noqa: BLE001 - say what failed
        import traceback

        QMessageBox.warning(parent, TITLE, f"Could not save the results to {out}.\n\n"
                            f"{exc}\n\n{traceback.format_exc()[-800:]}")
        return None
    old = out_path(t.path, lin.name, busco.MISSING_SUFFIX)
    if old.exists():                    # the last search for missing genes is stale now
        try:
            old.unlink()
        except OSError:
            pass
    _open_or_reread(editor, out)
    editor.__dict__["_busco_opening"] = str(out)
    editor._busco_result = res
    editor.recheck()
    return out


def find_missing(editor, saved: busco.Saved, wait: bool = False):
    """Search the genome's open reading frames for the BUSCOs missing now; a track
    of where they may be, and a ✕ on a gene that lies there but whose protein does
    not match. Returns the candidates file, or None."""
    t = editor.track()
    parent = editor.owner
    lin = saved.lineage
    if t is None or lin is None:
        return None
    if not busco.available() and (getattr(editor, "_quiet", False)
                                  or not install_pyhmmer(parent)):
        return None
    live = live_for(editor, refresh=True)
    ids = [r.busco for r in (live.rows if live else []) if r.status == "M"]
    if not ids:
        QMessageBox.information(parent, TITLE, "No BUSCO gene is missing.")
        return None
    seqs = list(genome_sequences(editor, t))
    if not seqs:
        QMessageBox.warning(parent, TITLE, "The genome sequence can't be read.")
        return None

    def work(state):
        def progress(done, total):
            state["done"], state["total"] = done, total

        return busco.scan_genome(lin, ids, seqs, progress=progress,
                                 stop=lambda: state["stop"])

    state = _in_background(parent, f"Looking for {len(ids):,} missing BUSCO genes in "
                           "the genome…", len(ids), work, wait)
    if state.get("error") is not None:
        QMessageBox.warning(parent, TITLE, f"The search stopped.\n\n{state['error']}")
        return None
    if state["stop"]:
        return None
    cands = state.get("result") or []
    out = out_path(t.path, lin.name, busco.MISSING_SUFFIX)
    try:
        out.write_text("\n".join(busco.candidate_lines(lin, cands, t.doc)) + "\n")
        fo = fetch_of(editor, t)
        busco.note_candidates(saved.path, t.doc, lin, cands,
                              protein_of=(lambda tx, g: tx.protein(fo(tx, g)))
                              if fo is not None else None)
    except OSError as exc:
        QMessageBox.warning(parent, TITLE, f"Could not save it.\n\n{exc}")
        return None
    _open_or_reread(editor, saved.path)
    if cands:
        _open_or_reread(editor, out)
    editor.__dict__.pop("_busco_live", None)
    editor.recheck()
    return out


def save_missing(parent, lin, ids, folder, path=None) -> Path | None:
    """The lineage's consensus proteins of these BUSCOs, as FASTA (for miniprot)."""
    text = busco.missing_fasta(lin, ids)
    if not text:
        QMessageBox.information(parent, TITLE, "The lineage has no ancestral proteins.")
        return None
    if path is None:
        name, _f = QFileDialog.getSaveFileName(
            parent, "Missing BUSCO proteins",
            str(Path(folder) / f"busco_missing.{lin.name}.faa"),
            "FASTA (*.faa *.fa *.fasta)")
        if not name:
            return None
        path = name
    try:
        Path(path).write_text(text)
    except OSError as exc:
        QMessageBox.warning(parent, TITLE, f"Could not save it.\n\n{exc}")
        return None
    return Path(path)


# ------------------------------------------------------------------ live calls


def busco_track(editor):
    """The open BUSCO results track (the newest when several), or None."""
    got = [x for x in getattr(editor.canvas, "tracks", ())
           if str(getattr(x, "path", "")).endswith(busco.BUSCO_SUFFIX)]
    return got[-1] if got else None


def results_file(editor, t=None) -> Path | None:
    """The BUSCO results of the editing track: the open BUSCO track, else the newest
    <annotation>.<lineage>.busco.gff3 beside it (opened as a track then, so the ✕
    marks show; a run whose track had not loaded yet, or after a restart)."""
    t = t or editor.track()
    if t is None:
        return None
    x = busco_track(editor)
    if x is not None:
        return Path(x.path)
    stem = out_path(t.path, "*").name           # <annotation>.*.busco.gff3
    try:
        got = sorted(Path(t.path).parent.glob(stem), key=lambda p: p.stat().st_mtime)
    except OSError:
        got = []
    if not got:
        return None
    path = got[-1]
    if editor.__dict__.get("_busco_opening") != str(path):
        editor.__dict__["_busco_opening"] = str(path)      # ask to open it once
        try:
            editor.owner._load_tracks([path])
        except Exception:                      # noqa: BLE001 - the list works without
            pass
    return path


def live_for(editor, refresh: bool = False):
    """The editor's BUSCO calls as the models are now (None without BUSCO results),
    worked out again when the results or the models changed."""
    t = editor.track()
    path = results_file(editor, t) if t is not None else None
    if path is None:
        return None
    try:
        stamp = (str(path), path.stat().st_mtime_ns)
    except OSError:
        return None
    live = editor.__dict__.get("_busco_live")
    if live is None or live._stamp != stamp:
        try:
            live = busco.Live(busco.read_saved(path))
        except OSError:
            return None
        live._stamp = stamp
        live._key = None
        editor.__dict__["_busco_live"] = live
    key = (id(t.doc), t.revision)
    if refresh or live._key != key:
        live.refresh(t.doc, fetch_of(editor, t) or (lambda _t, _g: None))
        live._key = key
    return live


class BuscoLine(QLabel):
    """The Curate page's BUSCO line: "BUSCO 97.6%, 17 fragmented, 62 missing ›"
    (complete share first), as the models are now; click: the BUSCO window. Hidden without BUSCO."""

    def __init__(self, editor, parent=None) -> None:
        super().__init__("", parent)
        self.editor = editor
        self.setFont(rs.small_font(self))
        self.setStyleSheet(f"color: {rs.muted(self)};")
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.setToolTip("BUSCO genes as the gene models are now; click for the list")
        self.hide()
        self._timer = QTimer(self)
        self._timer.setInterval(1500)
        self._timer.timeout.connect(self.update_now)
        self._timer.start()

    def update_now(self) -> None:
        try:
            live = live_for(self.editor)
        except Exception:                      # noqa: BLE001 - never break the panel
            live = None
        if live is None or not live.rows:
            self.hide()
            return
        c = live.counts()
        n = max(1, len(live.rows))
        text = f"BUSCO {100.0 * (c['S'] + c['D'] + c['L']) / n:.1f}%"
        bits = [f"{c[k]:,} {w}" for k, w in (("F", "fragmented"), ("M", "missing"))
                if c[k]]
        self.setText(", ".join([text] + bits) + " ›")
        self.setToolTip(f"BUSCO genes as the gene models are now: {live.summary()}. "
                        "Click for the list")
        self.show()

    def mousePressEvent(self, event) -> None:  # noqa: N802
        if event.button() == Qt.MouseButton.LeftButton:
            open_window(self.editor)
        super().mousePressEvent(event)


# ------------------------------------------------------------------ the window


class _Bar(QWidget):
    """Complete, duplicated, too long, fragmented and missing as one bar."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.counts: dict[str, int] = {}
        self.setFixedHeight(10)

    def sizeHint(self) -> QSize:  # noqa: N802
        return QSize(300, 10)

    def paintEvent(self, _e) -> None:  # noqa: N802
        n = sum(self.counts.values())
        if not n:
            return
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        w, x = self.width(), 0.0
        for k in "SDLFM":
            dx = w * self.counts.get(k, 0) / n
            if dx > 0:
                p.fillRect(int(x), 0, max(1, int(round(x + dx)) - int(x)), self.height(),
                           QColor(COLORS[k]))
            x += dx
        p.end()


class BuscoWindow(QWidget):
    """Every BUSCO gene with its call as the models are now. Click a row: go to the
    gene (or where a missing one may be)."""

    HEAD = ("BUSCO gene", "Status", "Gene", "Length (aa)", "Note")

    def __init__(self, editor) -> None:
        from genomebrowser.widgets import dialogs

        super().__init__(editor.owner, Qt.WindowType.Window)
        self.editor = editor
        self.setWindowTitle(TITLE)
        self.resize(820, 560)
        self.c = dialogs.colors(self)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(16, 14, 16, 12)
        lay.setSpacing(8)
        self.title = QLabel("", self)
        f = self.title.font()
        f.setPointSizeF(f.pointSizeF() + 2)
        f.setBold(True)
        self.title.setFont(f)
        lay.addWidget(self.title)
        self.summary = QLabel("", self)
        self.summary.setWordWrap(True)
        lay.addWidget(self.summary)
        self.bar = _Bar(self)
        lay.addWidget(self.bar)
        self.filters = QWidget(self)
        row = QHBoxLayout(self.filters)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(6)
        # the side panel's look: rounded light combo with a grey chevron, and the
        # same rounded filter box
        self.filters.setStyleSheet(rs.RAIL_QSS)
        self.show_box = rs.combo(self.filters)
        for text, key in SHOW:
            self.show_box.addItem(text, key)
        # wide enough for the whole names ("Changed since the run" was cut short)
        wide = max(self.show_box.fontMetrics().horizontalAdvance(t) for t, _k in SHOW)
        self.show_box.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self.show_box.setFixedWidth(wide + 40)
        self.show_box.view().setMinimumWidth(wide + 24)
        self.show_box.currentIndexChanged.connect(lambda _i: self.fill())
        show = QLabel("Show:", self.filters)
        show.setFont(rs.small_font(self))
        row.addWidget(show)
        row.addWidget(self.show_box)
        self.search = QLineEdit(self.filters)
        self.search.setFixedHeight(rs.RAIL_FIELD_H)
        self.search.setFont(rs.small_font(self))
        self.search.setPlaceholderText("Filter by name or gene…")
        self.search.setClearButtonEnabled(True)
        self.search.textChanged.connect(lambda _t: self.fill())
        row.addWidget(self.search, 1)
        lay.addWidget(self.filters)
        self.table = QTableWidget(0, len(self.HEAD), self)
        self.table.setHorizontalHeaderLabels(list(self.HEAD))
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        rs.flat_table(self.table, 22)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        head.setStretchLastSection(True)
        self.table.setColumnWidth(0, 260)
        self.table.setColumnWidth(1, 90)
        self.table.setColumnWidth(2, 130)
        self.table.setColumnWidth(3, 90)
        self.table.cellClicked.connect(lambda r, _c: self.go(r))
        self.table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self._menu)
        lay.addWidget(self.table, 1)
        # before any run: one message and one big button in the middle (qian opened
        # the window, saw an empty list and did not know what to do)
        self.start = QWidget(self)
        sl = QVBoxLayout(self.start)
        sl.setContentsMargins(0, 24, 0, 24)
        sl.setSpacing(10)
        sl.addStretch(1)
        self.start_text = QLabel("", self.start)
        self.start_text.setWordWrap(True)
        self.start_text.setAlignment(Qt.AlignmentFlag.AlignCenter)
        f = self.start_text.font()
        f.setPointSizeF(f.pointSizeF() + 2)
        f.setBold(True)
        self.start_text.setFont(f)
        sl.addWidget(self.start_text)
        self.start_hint = QLabel("", self.start)
        self.start_hint.setWordWrap(True)
        self.start_hint.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.start_hint.setStyleSheet(f"color: {rs.muted(self)};")
        sl.addWidget(self.start_hint)
        brow = QHBoxLayout()
        brow.addStretch(1)
        self.start_btn = dialogs.footer_button("Run BUSCO…", self, self.c)
        bf = self.start_btn.font()
        bf.setPointSizeF(bf.pointSizeF() + 3)
        bf.setBold(True)
        self.start_btn.setFont(bf)
        self.start_btn.setFixedHeight(40)
        self.start_btn.setMinimumWidth(200)
        self.start_btn.clicked.connect(self.run_again)
        brow.addWidget(self.start_btn)
        brow.addStretch(1)
        sl.addLayout(brow)
        sl.addStretch(2)
        lay.addWidget(self.start, 1)
        self.empty = QLabel("", self)
        self.empty.setWordWrap(True)
        lay.addWidget(self.empty)
        foot = QHBoxLayout()
        self.run_btn = dialogs.footer_button("Run BUSCO…", self, self.c)
        self.run_btn.clicked.connect(self.run_again)
        self.run_btn.setToolTip("Search every protein with a BUSCO lineage again (choose "
                                "the lineage)")
        foot.addWidget(self.run_btn)
        foot.addStretch(1)
        self.find_btn = dialogs.footer_button("Find missing genes", self, self.c)
        self.find_btn.clicked.connect(self.find)
        self.find_btn.setToolTip("Search the whole genome (all six frames) with the missing "
                                 "BUSCO genes: where one matches, a track shows it, and a "
                                 "gene lying there gets a ✕")
        foot.addWidget(self.find_btn)
        close = dialogs.footer_button("Close", self, self.c)
        close.clicked.connect(self.close)
        foot.addWidget(close)
        lay.addLayout(foot)
        self.rows: list = []
        self._shown: list = []
        self._key = None
        self._timer = QTimer(self)
        self._timer.setInterval(1000)
        self._timer.timeout.connect(lambda: self.update_now(False))
        self._timer.start()
        self.update_now(True)

    # ---- data
    def update_now(self, force: bool = True) -> None:
        if not self.isVisible() and not force:
            return
        live = live_for(self.editor)
        t = self.editor.track()
        key = (id(live), getattr(live, "_key", None)) if live is not None else None
        if not force and key == self._key and live is not None:
            return
        self._key = key
        self.live = live
        self.find_btn.setEnabled(live is not None and live.counts().get("M", 0) > 0)
        self._set_started(live is not None)
        if live is None:
            self.title.setText(TITLE)
            self.summary.setText(
                "BUSCO checks the gene models against genes that are found once in "
                "almost every related genome.")
            if t is None:
                self.start_text.setText("Start editing a gene track first")
                self.start_hint.setText("Curation › Edit genes on a track, then open this "
                                        "window again.")
            else:
                kept = str(QSettings().value(LINEAGE_KEY, "") or "")
                self.start_text.setText("No BUSCO run yet for this gene track")
                self.start_hint.setText(
                    "Click Run BUSCO… and choose a BUSCO lineage folder, for example "
                    "busco_downloads/lineages/fungi_odb10 (download one with busco "
                    "--download fungi_odb10). Every protein is searched with it; this "
                    "takes a minute or two."
                    + (f"\n\nLast used: {kept}" if kept else ""))
            self.start_btn.setEnabled(t is not None)
            self.bar.counts = {}
            self.bar.update()
            self.rows = []
            self.fill()
            return
        self.run_btn.setText("Run again…")
        self.run_btn.setEnabled(True)
        lin = live.lin
        self.title.setText(f"BUSCO genes ({lin.name})" if lin else TITLE)
        c = live.counts()
        n = max(1, len(live.rows))
        pc = lambda k: f"{100.0 * k / n:.1f}%"         # noqa: E731
        comp = c["S"] + c["D"] + c["L"]
        parts = [f"Complete {pc(comp)} ({comp:,})",
                 f"duplicated {c['D']:,}", f"too long {c['L']:,}",
                 f"fragmented {c['F']:,}", f"missing {c['M']:,}"]
        when = live.saved.summary.split(": ", 1)[-1] if live.saved.summary else ""
        self.summary.setText(", ".join(parts) + f" of {len(live.rows):,} BUSCO genes, as "
                             "the gene models are now" + (f" (when run: {when})" if when
                                                          else "") + ".")
        self.bar.counts = c
        self.bar.update()
        self.cands = {}
        self.searched = False
        cpath = out_path(t.path, lin.name, busco.MISSING_SUFFIX) \
            if lin is not None and t is not None else None
        if cpath is not None and cpath.exists():
            self.cands = busco.read_candidates(cpath)
            self.searched = True
        self.rows = live.rows
        self.fill()

    def _set_started(self, on: bool) -> None:
        """The list after a run; the message and the big button before one."""
        for w in (self.filters, self.table, self.empty, self.bar, self.run_btn,
                  self.find_btn):
            w.setVisible(on)
        self.start.setVisible(not on)

    def _gene_name(self, gid: str) -> str:
        t = self.editor.track()
        g = t.doc.genes.get(gid) if t is not None else None
        return (getattr(g, "name", None) or gid) if g is not None else gid

    def _note(self, r) -> str:
        bits = []
        if r.status == "D" and len(r.genes) > 1:
            bits.append("Also in " + ", ".join(self._gene_name(g) for g in r.genes[1:4]))
        if r.status == "L":
            bits.append(f"Protein {r.protein:,} aa: two genes joined?")
        if r.status == "M":
            hint = self.live.hints.get(r.busco) if self.live else None
            weak = getattr(self.live, "weak", {}).get(r.busco) if self.live else None
            cand = self.cands.get(r.busco)
            cut = self.live.lin.cutoff.get(r.busco, 0.0) if self.live and \
                self.live.lin else 0.0
            if weak:
                bits.append(f"Just under the cutoff ({weak[1]:,} of {cut:,.0f}); "
                            "model is fine")
            elif hint:
                bits.append("Inside this gene; exons or frame wrong?")
            elif cand:
                bits.append("No gene here yet")
            elif getattr(self, "searched", False):
                bits.append("Not found in the genome")
        was = busco.ROW_NAMES.get(r.was, "")
        if was and r.was != r.status and not (r.was == "S" and r.status == "L"):
            bits.append(f"Was {was.lower()}")
        return "; ".join(bits)

    def fill(self) -> None:
        key = self.show_box.currentData() or "FDLM"
        q = self.search.text().strip().lower()
        shown = []
        for r in self.rows:
            if key == "changed":
                if not r.was or r.was == r.status:
                    continue
            elif r.status not in key:
                continue
            names = [self._gene_name(g) for g in r.genes]
            if r.status == "M" and not names:
                # where "Find missing genes" found it: the gene it lies in, or a place
                hint = self.live.hints.get(r.busco) if self.live else None
                weak = getattr(self.live, "weak", {}).get(r.busco) if self.live else None
                hint = weak[0] if weak else hint
                cand = getattr(self, "cands", {}).get(r.busco)
                if hint:
                    names = [self._gene_name(hint)]
                elif cand:
                    names = [f"{cand[0]}:{cand[1] + 1:,}"]
            if q and q not in r.desc.lower() and q not in r.busco.lower() and \
                    not any(q in n.lower() for n in names):
                continue
            shown.append((r, names))
        order = {k: i for i, k in enumerate("FLDMS")}
        shown.sort(key=lambda x: (order.get(x[0].status, 9), x[0].desc.lower()))
        self._shown = [r for r, _n in shown]
        tab = self.table
        tab.setUpdatesEnabled(False)
        tab.setRowCount(len(shown))
        for i, (r, names) in enumerate(shown):
            length = (f"{r.length:,} of {r.expected:,}" if r.length else
                      (f"about {r.expected:,}" if r.expected else ""))
            cells = [r.desc if r.desc != r.busco else r.busco,
                     busco.ROW_NAMES.get(r.status, r.status),
                     ", ".join(names[:2]) + (f" +{len(names) - 2}" if len(names) > 2 else ""),
                     length, self._note(r)]
            for col, text in enumerate(cells):
                it = QTableWidgetItem(text)
                if col == 0:
                    it.setToolTip(f"{r.desc}\n{r.busco}")
                elif col == 1:
                    it.setForeground(QColor(COLORS.get(r.status, "#808080")))
                elif col == 4:
                    it.setToolTip(text)
                tab.setItem(i, col, it)
        tab.setUpdatesEnabled(True)
        if not shown and self.rows:
            self.empty.setText("No BUSCO gene in this list.")
        elif not self.rows:
            self.empty.setText("")
        elif key == "M" and not getattr(self, "searched", False):
            self.empty.setText("Click Find missing genes to look for these in the "
                               "genome sequence.")
        elif key == "M":
            self.empty.setText("Click a row to go to where the genome matches it.")
        else:
            self.empty.setText("Click a row to go to the gene.")
        self.empty.setStyleSheet(f"color: {rs.muted(self)};")

    # ---- actions
    def go(self, row: int) -> None:
        if not 0 <= row < len(self._shown):
            return
        r = self._shown[row]
        e = self.editor
        t = e.track()
        if t is None:
            return
        weak = getattr(self.live, "weak", {}).get(r.busco) if self.live else None
        gid = r.genes[0] if r.genes else (weak[0] if weak else (
            self.live.hints.get(r.busco) if self.live else None))
        g = t.doc.genes.get(gid) if gid else None
        if g is not None:
            tid = next((tid for tid, ks in (self.live.noted.items() if self.live else ())
                        if t.doc.tx_gene.get(tid) == g.id and
                        any(k.busco == r.busco for k in ks)), None)
            e._show_gene(t, g, tid)
            return
        cand = self.cands.get(r.busco)
        if cand is not None and e._show_sequence_of(t, cand[0]):
            a, b = cand[1], cand[2]
            pad = max(300, (b - a) // 4)
            e.canvas.show_range(max(0, a - pad), b + pad)
            e.canvas.viewport().update()

    def _menu(self, pos) -> None:
        row = self.table.rowAt(pos.y())
        if not 0 <= row < len(self._shown) or self.live is None or self.live.lin is None:
            return
        r = self._shown[row]
        menu = QMenu(self)
        menu.addAction("Copy BUSCO ID",
                       lambda: QApplication.clipboard().setText(r.busco))
        menu.addAction("Open in OrthoDB", lambda: QDesktopServices.openUrl(QUrl(
            f"https://v10-1.orthodb.org/?query={r.busco}")))
        missing = [x.busco for x in self.rows if x.status == "M"]
        if missing:
            act = menu.addAction(f"Save the {len(missing):,} missing proteins…",
                                 lambda: self._save_missing(missing))
            act.setToolTip("Their consensus proteins, to align with miniprot")
        menu.exec(self.table.viewport().mapToGlobal(pos))

    def _save_missing(self, ids) -> None:
        t = self.editor.track()
        save_missing(self, self.live.lin, ids, Path(t.path).parent if t else Path.home())

    def run_again(self) -> None:
        if check_busco(self.editor) is not None:
            self.update_now(True)
            if self.live is None:                 # never the start page after a run
                QMessageBox.warning(self, TITLE, "BUSCO ran, but its results could "
                                    "not be read back. Please tell the developers.")

    def find(self) -> None:
        if self.live is None:
            return
        if find_missing(self.editor, self.live.saved) is not None:
            self.update_now(True)
            self.show_box.setCurrentIndex([k for _t, k in SHOW].index("M"))


def open_window(editor) -> BuscoWindow:
    w = editor.__dict__.get("_busco_window")
    if w is None:
        w = editor.__dict__["_busco_window"] = BuscoWindow(editor)
    w.update_now(True)
    w.show()
    w.raise_()
    w.activateWindow()
    return w
