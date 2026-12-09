"""File › Open genome from the web… and Add tracks from the web… (qian 2026-12-08:
a genome and tracks open from two separate windows).

Open genome takes one address: a FASTA / gzipped FASTA / 2bit file, an assembly hub
(its own genome, then its tracks to pick), a GenArk accession, or a UCSC Genome
Browser link with db= (its hubs' tracks are offered too). Add tracks takes any
number of addresses for the genome in front: track files, track hubs, UCSC links
with hubUrl=. What each kind of address does:

- a genome: a 2bit, or a FASTA / bgzip FASTA with its .fai (and .gzi) on the
  server, opens at once and is read in pieces like IGV and JBrowse do (see
  ``backends/web_genome``); a FASTA without an index, or a plain-gzip one, is
  downloaded once into the web cache. It opens as a new tab (with the tracks on
  the other lines);
- track files: BAM, bigWig, VCF (read in pieces through the cache, see
  ``backends/web_files``), GFF, BED, bedGraph, bigBed, … (downloaded whole);
- a UCSC track hub or assembly hub (``hub.txt``), or a GenArk accession: its tracks
  are listed to pick from (what cannot be shown is greyed, with the reason);
- a UCSC Genome Browser link (``hgTracks?db=…``): its genome, its hubs, its place.

Paste (⌘V / Ctrl+V over the tracks) or drop links from a web browser to open the
same window with them filled in. Nothing here waits on the network in the window
thread: addresses are read, and genomes downloaded, by a worker with a progress
window; tracks then load through the browser's usual track loader.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

from PySide6.QtCore import QEvent, QEventLoop, QObject, QSettings, Qt, QThread, QTimer, Signal
from PySide6.QtGui import QGuiApplication, QKeySequence
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QApplication,
    QCheckBox,
    QComboBox,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPlainTextEdit,
    QSpinBox,
    QTextEdit,
    QTreeWidget,
    QTreeWidgetItem,
    QWidget,
)

from genomebrowser.backends import track_hubs as th
from genomebrowser.backends import web_files as wf
from genomebrowser.backends import ucsc_session as us
from genomebrowser.backends import web_genome as wg
from genomebrowser.backends import web_sessions as wsx
from genomebrowser.widgets.dialogs import Dialog, ProgressDialog

RECENT_KEY = "web/recent_addresses"
LIMIT_KEY = "web/cache_limit_gb"
MAX_RECENT = 20
TICK_MAX = 20            # hub tracks ticked at first, at most

GENOME = "genome"
TRACKS = "tracks"
GENOME_KEY = "web/recent_genome_addresses"
PLACEHOLDER = {
    GENOME: "https://…/genome.fa.gz, a 2bit, an assembly hub.txt, GCF_000001405.40 "
            "or a UCSC link",
    TRACKS: ("Paste one or more addresses (one per line, or separated by spaces or "
             "commas):\n"
             "  track files (BAM, bigWig, VCF, GFF, BED, bigBed…)\n"
             "  track hubs (hub.txt)\n"
             "  UCSC Genome Browser links with hubUrl="),
}


# --------------------------------------------------------------------------- settings


def _recent_key(mode: str) -> str:
    return GENOME_KEY if mode == GENOME else RECENT_KEY


def recent_addresses(mode: str = TRACKS) -> list[str]:
    try:
        got = json.loads(QSettings().value(_recent_key(mode), "[]") or "[]")
    except (TypeError, ValueError):
        got = []
    return [str(x) for x in got if isinstance(x, str)][:MAX_RECENT]


def remember_addresses(lines: list[str], mode: str = TRACKS) -> None:
    keep = list(dict.fromkeys([*lines, *recent_addresses(mode)]))[:MAX_RECENT]
    QSettings().setValue(_recent_key(mode), json.dumps(keep))


def apply_saved_limit() -> None:
    try:
        gb = float(QSettings().value(LIMIT_KEY, wf.DEFAULT_LIMIT / 1024 ** 3))
    except (TypeError, ValueError):
        gb = wf.DEFAULT_LIMIT / 1024 ** 3
    wf.set_cache_limit(int(gb * 1024 ** 3))


def addresses_in(text: str) -> list[str]:
    """Web addresses (and GenArk accessions) in pasted or dropped text, in order."""
    out = []
    # spaces, quotes, angle brackets; and a comma right before another address
    for raw in re.split(r"[\s<>\"']+|,(?=\s*(?:https?|ftp)://)", text or ""):
        t = raw.strip().rstrip(",;")
        if wf.is_url(t) or re.fullmatch(r"GC[AF]_\d{9}\.\d+", t):
            out.append(t)
    return list(dict.fromkeys(out))


# --------------------------------------------------------------------------- worker


class _Job(QThread):
    tick = Signal(str, float)
    done = Signal(object, str)

    def __init__(self, fn, parent=None) -> None:
        super().__init__(parent)
        self._fn = fn
        self.cancelled = False

    def run(self) -> None:
        try:
            got = self._fn(lambda s, f: self.tick.emit(str(s), float(f)),
                           lambda: self.cancelled)
            self.done.emit(got, "")
        except Exception as exc:  # noqa: BLE001 - shown to the user
            self.done.emit(None, str(exc) or type(exc).__name__)


def run_with_progress(parent: QWidget | None, title: str, heading: str, fn, on_done) -> None:
    """``fn(progress, cancel)`` on a worker, with the progress window; then
    ``on_done(result, error)`` in the window thread."""
    dlg = ProgressDialog(parent, title, heading)
    job = _Job(fn, parent)

    def tick(status: str, frac: float) -> None:
        if dlg._canceled:  # noqa: SLF001
            job.cancelled = True
            return
        dlg.set_status(status)
        dlg.set_fraction(frac)

    def finished(result, error: str) -> None:
        dlg.close()
        dlg.deleteLater()
        if job.cancelled or error == "Cancelled.":
            return
        try:
            on_done(result, error)
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            QMessageBox.warning(parent, title, f"Something went wrong.\n\n{exc}")

    dlg._cancel_btn.clicked.connect(lambda: setattr(job, "cancelled", True))  # noqa: SLF001
    job.tick.connect(tick)
    job.done.connect(finished)
    job.finished.connect(job.deleteLater)
    _jobs.append(job)
    job.finished.connect(lambda: _jobs.remove(job) if job in _jobs else None)
    dlg.show()
    job.start()


_jobs: list = []


# --------------------------------------------------------------------------- plan


class Plan:
    """What the addresses ask for, worked out by the worker."""

    def __init__(self) -> None:
        self.genome_url = ""             # a genome to download and open
        self.genome_label = ""
        self.position = ""
        self.tracks: list[tuple[str, dict]] = []      # (address, settings)
        self.hubs: list[tuple[th.Hub, th.HubGenome]] = []
        self.notes: list[str] = []
        self.session_name = ""
        self.mode = TRACKS


def _genome_for_db(db: str, progress, cancel) -> str:
    """A UCSC assembly's sequence: the 2bit when this app reads 2bit, else FASTA."""
    urls = th.ucsc_genome_urls(db)
    if not _twobit_supported():
        urls = urls[1:] + urls[:1]
    last = ""
    for u in urls:
        if cancel():
            raise wf.WebError("Cancelled.")
        try:
            info = wf.probe(u)
        except wf.WebError as exc:
            last = str(exc)
            if "Cannot reach" in last:
                raise                    # no network, or a certificate problem: say so
            continue
        if info.get("size"):
            if u.endswith(".2bit") and not _twobit_supported():
                continue
            return u
    raise wf.WebError(f"No genome sequence found on the UCSC server for {db}."
                      + (f" ({last})" if last else ""))


def _twobit_supported() -> bool:
    try:
        from genomebrowser.backends import seq_files  # noqa: F401 - 2bit reader

        return hasattr(seq_files, "TWOBIT_SUFFIXES")
    except Exception:  # noqa: BLE001
        return False


def _hub_genome_choice(hub: th.Hub, db: str, current: str) -> th.HubGenome:
    """The hub genome for a UCSC db, else one named like the open genome, else the
    first one."""
    for want in (db, current):
        if want:
            for g in hub.genomes:
                if g.name == want or g.name.lower() == want.lower():
                    return g
    return hub.genomes[0]


USE_TRACKS = "This is a track file: add it with Tracks › Add tracks from the web…."
USE_GENOME = "This is a genome: open it with File › Open genome from the web…."


def resolve(lines: list[str], current_genome: str, progress, cancel,
            mode: str = TRACKS) -> Plan:
    """Read each address (hubs and trackDb files are fetched, small). ``mode``
    GENOME: one genome (and its hub's tracks); TRACKS: tracks for the open genome."""
    plan = Plan()
    plan.mode = mode
    n = max(1, len(lines))
    for i, line in enumerate(lines):
        if cancel():
            raise wf.WebError("Cancelled.")
        progress(f"Reading {wf.url_name(line) if wf.is_url(line) else line}", i / n)
        settings_file = _ucsc_settings_file(line)
        if settings_file is not None:           # UCSC settings saved from its browser
            try:
                text = settings_file.read_text(encoding="utf-8", errors="replace")
                _add_ucsc_session(plan, us.parse_settings(text), settings_file.stem,
                                  line, mode, progress, cancel)
            except wf.WebError as exc:
                if str(exc) == "Cancelled.":
                    raise
                plan.notes.append(f"{line}\n{exc}")
            except Exception as exc:  # noqa: BLE001
                plan.notes.append(f"{line}\n{exc or type(exc).__name__}")
            continue
        link = th.parse_link(line)
        try:
            if link.kind == "genome" and mode == TRACKS:
                plan.notes.append(f"{line}\n{USE_GENOME}")
            elif link.kind == "track" and mode == GENOME:
                plan.notes.append(f"{line}\n{USE_TRACKS}")
            elif link.kind == "genome":
                if link.url.lower().endswith(".2bit") and not _twobit_supported():
                    plan.notes.append(f"{wf.url_name(link.url)}: 2bit genomes are not read "
                                      "yet; use the FASTA (.fa.gz) of the same genome.")
                    continue
                plan.genome_url = link.url
                plan.genome_label = wf.url_name(link.url)
            elif link.kind == "track":
                plan.tracks.append((link.url, {}))
            elif link.kind == "session" and us.session_ref(link.url) is not None:
                ref = us.session_ref(link.url)
                parts = us.parse_settings(us.fetch_settings(ref, progress, cancel), ref.host)
                _add_ucsc_session(plan, parts, ref.label, line, mode, progress, cancel)
            elif link.kind in ("session", "unknown"):
                plan.notes.append(f"{line}\n{link.note or 'Not a file this app can open.'}")
            elif link.kind == "hub":
                hub = th.read_hub(link.url)
                g = _hub_genome_choice(hub, "", current_genome)
                if mode == GENOME and not any(x.assembly_hub for x in hub.genomes):
                    plan.notes.append(
                        f"{line}\nThis hub has tracks for UCSC genomes ("
                        + ", ".join(x.name for x in hub.genomes[:6]) + ") but no genome "
                        "of its own. Open the genome first (a UCSC link with db=, or its "
                        "FASTA), then add the hub with Tracks › Add tracks from the web….")
                    continue
                if mode == GENOME and not g.assembly_hub:
                    g = next(x for x in hub.genomes if x.assembly_hub)
                th.load_tracks(g)
                plan.hubs.append((hub, g))
            elif link.kind == "ucsc":
                plan.position = link.position or plan.position
                hubs = []
                for hu in link.hubs:
                    hub = th.read_hub(hu)
                    g = _hub_genome_choice(hub, link.db, current_genome)
                    th.load_tracks(g)
                    hubs.append((hub, g))
                plan.hubs.extend(hubs)
                if mode == TRACKS:
                    if not hubs:
                        plan.notes.append(f"{line}\nThis link has no track hub (hubUrl=). "
                                          "To open its genome, use File › Open genome "
                                          "from the web….")
                    continue
                assembly = any(g.assembly_hub for _h, g in hubs)
                if not assembly and link.db:
                    plan.genome_url = _genome_for_db(link.db, progress, cancel)
                    plan.genome_label = link.db
        except wf.WebError as exc:
            if str(exc) == "Cancelled.":
                raise
            plan.notes.append(f"{line}\n{exc}")
        except Exception as exc:  # noqa: BLE001 - one bad address never stops the rest
            plan.notes.append(f"{line}\n{exc or type(exc).__name__}")
    progress("Done", 1.0)
    return plan


def _hub_track_settings(t) -> dict:
    st = {"label": t.label or t.name}
    if t.color_hex() and t.kind == "bigwig":
        st["color"] = t.color_hex()
    if t.index_url:
        st["index_url"] = t.index_url
    return st


def _ucsc_settings_file(line: str) -> Path | None:
    """A file on this computer holding UCSC browser settings (My Sessions › Save
    settings to a local file), else None."""
    t = line.strip().strip("\"'")
    if not t or wf.is_url(t):
        return None
    try:
        p = Path(t).expanduser()
        if not p.is_file() or p.stat().st_size > 64 * 1024 ** 2:
            return None
        with open(p, "rb") as fh:
            head = fh.read(256 * 1024)
        if head[:2] == b"\x1f\x8b":
            return None
        return p if us.looks_like_settings(head.decode("utf-8", "replace")) else None
    except OSError:
        return None


USE_SESSION = "This is a UCSC session: open it with File › Open genome from the web…."
SKIPPED_NOTE = ("These tracks of the UCSC session could not come over (they are kept "
                "only in UCSC's own database, or are not data files):")


def _add_ucsc_session(plan: Plan, parts, name: str, line: str, mode: str,
                      progress, cancel) -> None:
    """A UCSC session's genome, place and tracks, into ``plan`` (ucsc_session.py)."""
    if mode == TRACKS:
        plan.notes.append(f"{line}\n{USE_SESSION}")
        return
    plan.position = parts.position or plan.position
    plan.session_name = name
    skipped: list[str] = []
    have: set[str] = set()

    def add(url: str, st: dict) -> None:
        if url not in have:
            have.add(url)
            plan.tracks.append((url, st))

    gname = us.hub_genome_name(parts.db)
    assembly = None
    n = max(1, len(parts.hubs))
    for k, (hid, url) in enumerate(parts.hubs.items()):
        if cancel():
            raise wf.WebError("Cancelled.")
        progress(f"Reading the hub {wf.url_name(url)}", 0.5 + 0.3 * k / n)
        wanted = set(parts.hub_tracks.get(hid, []))
        try:
            hub = th.read_hub(url)
            g = _hub_genome_choice(hub, gname, "")
            th.load_tracks(g)
        except Exception as exc:  # noqa: BLE001 - one hub never stops the rest
            skipped.append(f"the hub {url} ({exc})")
            continue
        if g.assembly_hub and g.name == gname:
            assembly = g
        for t in g.all_tracks():
            if t.name not in wanted:
                continue
            if t.is_container:           # a composite switched on: its shown parts
                stack = list(t.children)
                while stack:
                    c = stack.pop(0)
                    stack.extend(c.children)
                    if c.url and c.visible and c.supported:
                        add(c.url, _hub_track_settings(c))
            elif t.url and t.supported:
                add(t.url, _hub_track_settings(t))
            elif t.url:
                skipped.append(t.label or t.name)
    if assembly is not None:
        plan.genome_url = assembly.twobit_url
        if not _twobit_supported():
            plan.genome_url = re.sub(r"\.2bit$", ".fa.gz", assembly.twobit_url)
        plan.genome_label = assembly.name
        plan.position = plan.position or assembly.default_pos
    else:
        plan.genome_url = _genome_for_db(gname, progress, cancel)
        plan.genome_label = gname
    progress("Finding UCSC's own tracks as files", 0.85)
    for tname in parts.native:
        if cancel():
            raise wf.WebError("Cancelled.")
        found = False
        for url, label in us.native_track_files(gname, tname):
            try:
                if wf.probe(url).get("size"):
                    add(url, {"label": label})
                    found = True
                    break
            except wf.WebError:
                continue
        if not found:
            skipped.append(tname)
    custom, sk = us.custom_tracks(parts)
    for url, st in custom:
        add(url, st)
    skipped += sk
    if skipped:
        shown = ", ".join(skipped[:40]) + (f" and {len(skipped) - 40} more"
                                           if len(skipped) > 40 else "")
        plan.notes.append(f"{name}\n{SKIPPED_NOTE} {shown}.")


# --------------------------------------------------------------------------- windows


class OpenFromWebDialog(Dialog):
    """The address(es) to open, and the recent ones. ``mode`` GENOME: one genome;
    TRACKS: track files and hubs for the genome in front."""

    def __init__(self, parent: QWidget | None, text: str = "", mode: str = TRACKS) -> None:
        self.mode = mode
        if mode == GENOME:
            super().__init__(parent, "Open genome from the web",
                             subtitle="A FASTA or 2bit file, an assembly hub, a GenArk "
                                      "accession or a UCSC link", width=560)
            self.edit = QLineEdit(self)
            self.edit.setPlaceholderText(PLACEHOLDER[GENOME])
            self.edit.setClearButtonEnabled(True)
            self.edit.setText(text.strip().splitlines()[0] if text.strip() else "")
            # one click opens a model organism with its genes (common_genomes.py)
            from genomebrowser.widgets.common_genomes import GenomeTiles

            self.common = None
            self.heading("Common genomes")
            self.tiles = GenomeTiles(self, address=lambda: self.edit.text())
            self.tiles.chosen.connect(self._choose_common)
            self.body.addWidget(self.tiles)
            # every UCSC and GenArk genome, searched by name (genome_finder.py)
            from genomebrowser.widgets.genome_finder import GenomeFinder

            self.picked = None
            self.heading("All genomes")
            self.finder = GenomeFinder(self)
            self.finder.picked.connect(self._choose_found)
            self.body.addWidget(self.finder)
            self.heading("Or an address")
        else:
            super().__init__(parent, "Add tracks from the web",
                             subtitle="Track files, track hubs and UCSC links with hubs",
                             width=560)
            self.edit = QPlainTextEdit(self)
            self.edit.setPlaceholderText(PLACEHOLDER[TRACKS])
            self.edit.setMinimumHeight(110)
            self.edit.setPlainText(text)
        self.body.addWidget(self.edit)
        recent = recent_addresses(mode)
        if recent:
            self.heading("Recent")
            self.recent = QListWidget(self)
            self.recent.setMaximumHeight(min(140, 22 * len(recent) + 6))
            self.recent.setTextElideMode(Qt.TextElideMode.ElideMiddle)
            self.recent.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            if mode != GENOME:
                # several at once: Shift / Cmd-click, then Add adds them all
                self.recent.setSelectionMode(QListWidget.SelectionMode.ExtendedSelection)
            for r in recent:
                it = QListWidgetItem(r)
                it.setToolTip(r + ("\n\nDouble-click to use it" if mode == GENOME
                                   else "\n\nSelect several with Shift or ⌘-click; Add "
                                        "adds them with the addresses above"))
                self.recent.addItem(it)
            self.recent.itemDoubleClicked.connect(self._add_recent)
            self.body.addWidget(self.recent)
        if mode == GENOME:
            self.hint("A 2bit, or a FASTA with its .fai on the server, opens at once and "
                      "is read in pieces; other FASTA files are downloaded once. The "
                      "genome opens in a new tab. An assembly hub or a UCSC link also "
                      "lists its tracks to pick.")
        else:
            self.hint("Add several at once: paste many addresses, or select several "
                      "under Recent (Shift or ⌘-click). One that fails does not stop the "
                      "others. BAM, bigWig, VCF, bigBed and indexed GFF / BED files are "
                      "read in pieces and kept in the web cache; other files are "
                      "downloaded whole once.")
        self.button("Cache…", lambda: WebCacheDialog(self).exec(), left=True)
        self.button("Cancel", self.reject)
        self.open_btn = self.button("Open" if mode == GENOME else "Add", self.accept,
                                    default=True)

    def _choose_common(self, genome) -> None:
        self.common = genome
        self.accept()

    def _choose_found(self, entry) -> None:
        self.picked = entry
        self.accept()

    def accept(self) -> None:  # noqa: D102 - Return in the search box opens its pick
        finder = getattr(self, "finder", None)
        if (finder is not None and self.picked is None and self.common is None
                and (finder.has_focus() or not self.edit.text().strip())):
            entry = finder.current()
            if entry is None and finder.has_focus():
                return                       # nothing found yet: stay open
            self.picked = entry
        super().accept()

    def _add_recent(self, item: QListWidgetItem) -> None:
        if self.mode == GENOME:
            self.edit.setText(item.text())
            return
        cur = self.edit.toPlainText().rstrip()
        self.edit.setPlainText((cur + "\n" if cur else "") + item.text())

    def lines(self) -> list[str]:
        text = self.edit.text() if self.mode == GENOME else self.edit.toPlainText()
        out = []
        for raw in text.splitlines():
            t = raw.strip()
            if not t or t.startswith("#"):
                continue
            # several links on one line (pasted with spaces or commas between them)
            found = addresses_in(t) if self.mode != GENOME else []
            out += found if len(found) > 1 else [t]
        if self.mode != GENOME and getattr(self, "recent", None) is not None:
            out += [it.text() for it in self.recent.selectedItems()]
        out = list(dict.fromkeys(out))
        return out[:1] if self.mode == GENOME else out


class HubTracksDialog(Dialog):
    """The tracks of one hub genome, to tick. Tracks this app cannot show are grey
    (their reason in the hover); the hub's own default tracks come ticked."""

    def __init__(self, parent, hub: th.Hub, genome: th.HubGenome, *,
                 genome_open: bool, mode: str = TRACKS) -> None:
        title = hub.label or hub.name or "Track hub"
        super().__init__(parent, title, subtitle=hub.long_label or wf.url_name(hub.url),
                         width=0)
        self.hub, self.genome = hub, genome
        self.genome_box = QComboBox(self)
        for g in hub.genomes:
            self.genome_box.addItem(f"{g.name}  {g.label}".strip(), g.name)
        self.genome_box.setCurrentIndex(max(0, [g.name for g in hub.genomes].index(genome.name)))
        self.genome_box.currentIndexChanged.connect(self._genome_changed)
        if len(hub.genomes) > 1:
            self.row("Genome", self.genome_box)
        self.open_genome = QCheckBox("Open the hub's genome (downloaded once)", self)
        self.body.addWidget(self.open_genome)
        self.filter = QLineEdit(self)
        self.filter.setPlaceholderText("Filter tracks")
        self.filter.setClearButtonEnabled(True)
        self.filter.textChanged.connect(self._apply_filter)
        self.body.addWidget(self.filter)
        self.tree = QTreeWidget(self)
        self.tree.setHeaderLabels(["Track", "Type"])
        self.tree.setMinimumSize(560, 360)
        self.tree.setUniformRowHeights(True)
        self.body.addWidget(self.tree)
        self.count = self.hint("")
        self.tree.itemChanged.connect(lambda *_: self._count())
        self.button("Cancel", self.reject)
        self.button("Add tracks", self.accept, default=True)
        self._genome_open_default = genome_open
        self._mode = mode
        self._fill()

    def _genome_changed(self, i: int) -> None:
        g = self.hub.genomes[i]
        if not g.tracks:
            try:
                th.load_tracks(g)     # a small file; a hub with several genomes
            except wf.WebError as exc:
                QMessageBox.warning(self, "Track hub", f"Cannot read the tracks of "
                                    f"{g.name}.\n\n{exc}")
                return
        self.genome = g
        self._fill()

    def _fill(self) -> None:
        g = self.genome
        # Open genome: the hub's genome always opens (no box); Add tracks: never
        self.open_genome.setVisible(False)
        self.open_genome.setChecked(g.assembly_hub and self._mode == GENOME)
        self.tree.blockSignals(True)
        self.tree.clear()
        ticked = [0]

        def add(parent, t: th.HubTrack) -> None:
            it = QTreeWidgetItem([t.label or t.name, (t.type.split() or [""])[0]])
            it.setData(0, Qt.ItemDataRole.UserRole, t)
            tip = t.long_label or t.label
            if t.note:
                tip = f"{tip}\n{t.note}" if tip else t.note
            it.setToolTip(0, tip)
            if t.url:
                if t.supported:
                    on = t.visible and ticked[0] < TICK_MAX
                    ticked[0] += int(on)
                    it.setCheckState(0, Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
                else:
                    it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsEnabled)
                    it.setText(1, f"{it.text(1)} (not shown)")
            if parent is None:
                self.tree.addTopLevelItem(it)
            else:
                parent.addChild(it)
            for c in t.children:
                add(it, c)

        for t in g.tracks:
            add(None, t)
        self.tree.expandToDepth(0)
        self.tree.resizeColumnToContents(0)
        self.tree.blockSignals(False)
        self._count()

    def _apply_filter(self, text: str) -> None:
        text = text.strip().lower()

        def walk(it: QTreeWidgetItem) -> bool:
            kids = [walk(it.child(k)) for k in range(it.childCount())]
            mine = not text or text in it.text(0).lower() or text in (it.toolTip(0) or "").lower()
            show = mine or any(kids)
            it.setHidden(not show)
            return show

        for k in range(self.tree.topLevelItemCount()):
            walk(self.tree.topLevelItem(k))

    def chosen(self) -> list[th.HubTrack]:
        out = []

        def walk(it: QTreeWidgetItem) -> None:
            t = it.data(0, Qt.ItemDataRole.UserRole)
            if t is not None and t.url and it.checkState(0) == Qt.CheckState.Checked:
                out.append(t)
            for k in range(it.childCount()):
                walk(it.child(k))

        for k in range(self.tree.topLevelItemCount()):
            walk(self.tree.topLevelItem(k))
        return out

    def _count(self) -> None:
        n = len(self.chosen())
        data = self.genome.data_tracks()
        off = sum(1 for t in data if not t.supported)
        text = f"{n} of {len(data)} tracks ticked"
        if off:
            text += f", {off} cannot be shown yet (grey; hover for why)"
        self.count.setText(text)


class WebCacheDialog(Dialog):
    """Web cache: where it is, how much it holds, its limit, and Clear."""

    def __init__(self, parent) -> None:
        super().__init__(parent, "Web cache", subtitle=str(wf.cache_root()))
        use = wf.cache_usage()
        self.text(f"Track pieces: {wf._mb(use['tracks'])}\n"  # noqa: SLF001
                  f"Downloaded genomes: {wf._mb(use['genomes'])}")  # noqa: SLF001
        self.limit = QSpinBox(self)
        self.limit.setRange(1, 2000)
        self.limit.setSuffix(" GB")
        self.limit.setValue(max(1, int(round(wf.cache_limit() / 1024 ** 3))))
        self.row("Keep track pieces up to", self.limit)
        self.hint("Past the limit, the pieces of the web files used longest ago are "
                  "removed (they are fetched again when needed). Genomes read in "
                  "pieces (2bit, indexed FASTA) count as track pieces; genomes "
                  "downloaded whole stay until you clear them.")
        self.button("Clear tracks", self._clear_tracks, left=True)
        self.button("Clear all", self._clear_all, left=True)
        self.button("Cancel", self.reject)
        self.button("Save", self._save, default=True)

    def _save(self) -> None:
        QSettings().setValue(LIMIT_KEY, self.limit.value())
        apply_saved_limit()
        wf.enforce_limit()
        self.accept()

    def _clear_tracks(self) -> None:
        if QMessageBox.question(self, "Web cache", "Remove all fetched track pieces?\n\n"
                                "Web tracks open now keep working; their pieces are "
                                "fetched again.") == QMessageBox.StandardButton.Yes:
            _clear(False)
            self.accept()

    def _clear_all(self) -> None:
        if QMessageBox.question(self, "Web cache", "Remove all fetched track pieces and "
                                "the downloaded genomes?\n\nGenomes from the web that are "
                                "open must be downloaded again next time."
                                ) == QMessageBox.StandardButton.Yes:
            _clear(True)
            self.accept()


def _clear(genomes: bool) -> None:
    """Drop data of every mirror (open ones keep their files, so readers stay valid)."""
    folder = wf.tracks_dir()
    if folder.is_dir():
        for meta in folder.glob("*/*.gbweb"):
            data = meta.with_name(meta.name[:-len(".gbweb")])
            m = wf.mirror_for(data)
            if m is not None:
                m.drop_data()
    if genomes:
        import shutil

        open_refs = set()
        for w in QApplication.topLevelWidgets():
            for t in (getattr(w, "genome_tabs", lambda: [])() or []):
                ref = getattr(t, "reference", None)
                if ref is not None:
                    open_refs.add(Path(ref).parent)
        g = wf.genomes_dir()
        if g.is_dir():
            for d in g.iterdir():
                if d not in open_refs:
                    shutil.rmtree(d, ignore_errors=True)


# --------------------------------------------------------------------------- flow


def _window_of(widget: QWidget | None):
    w = widget.window() if widget is not None else QApplication.activeWindow()
    return w if hasattr(w, "genomeRequested") else None


def _current_genome_name(win) -> str:
    if win is None or getattr(win, "blank", True):
        return ""
    ref = getattr(win, "reference", None)
    return Path(ref).name.split(".")[0] if ref else ""


def _title(mode: str) -> str:
    return "Open genome from the web" if mode == GENOME else "Add tracks from the web"


def guess_mode(win, text: str) -> str:
    """For pasted or dropped addresses: a genome when no genome is open or when
    the first one is a genome, an assembly or a UCSC link with db=; else tracks."""
    if not _current_genome_name(win):
        return GENOME
    lines = addresses_in(text)
    if not lines:
        return TRACKS
    k = th.parse_link(lines[0])
    if k.kind == "genome" or (k.kind == "ucsc" and not k.hubs) or (
            k.kind == "hub" and "/hubs/GC" in k.url):
        return GENOME
    return TRACKS


def open_from_web(parent: QWidget | None, text: str = "", mode: str | None = None) -> None:
    """The window for ``mode`` (GENOME or TRACKS; None: guessed from ``text``), then
    everything it asks for."""
    try:
        win = _window_of(parent)
        mode = mode or guess_mode(win, text)
        if mode == TRACKS and not _current_genome_name(win):
            QMessageBox.information(win or parent, _title(TRACKS),
                                    "Open a genome first, then add tracks to it.")
            return
        dlg = OpenFromWebDialog(win or parent, text, mode)
        if dlg.exec() != Dialog.DialogCode.Accepted:
            return
        entry = getattr(dlg, "picked", None)
        if entry is not None:                     # found under All genomes
            remember_addresses([entry.key], GENOME)
            current = _current_genome_name(win)
            run_with_progress(win or parent, _title(GENOME), f"Reading {entry.title()}",
                              lambda p, c: resolve_found(entry, current, p, c),
                              lambda plan, err: _after_resolve(win or parent, plan, err))
            return
        common = getattr(dlg, "common", None)
        if common is not None:                    # a Common genomes tile
            from genomebrowser.widgets.common_genomes import needs_resolve, plan_for

            if not needs_resolve(common):
                _after_resolve(win or parent, plan_for(common), "")
                return
            # one the user added: an accession, hub or UCSC link is read first
            current = _current_genome_name(win)
            run_with_progress(win or parent, _title(GENOME), "Reading the address",
                              lambda p, c: _resolve_common(common, current, p, c),
                              lambda plan, err: _after_resolve(win or parent, plan, err))
            return
        lines = dlg.lines()
        if not lines:
            return
        remember_addresses(lines, mode)
        current = _current_genome_name(win)
        run_with_progress(win or parent, _title(mode), "Reading the addresses",
                          lambda p, c: resolve(lines, current, p, c, mode),
                          lambda plan, err: _after_resolve(win or parent, plan, err))
    except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
        QMessageBox.warning(parent, _title(mode or TRACKS),
                            f"Something went wrong.\n\n{exc}")


def _resolve_common(common, current: str, progress, cancel) -> Plan:
    """A user's Common genome whose address is not a genome file: read it as the
    Open genome window would, then add its own tracks and start place."""
    plan = resolve([common.genome_url], current, progress, cancel, GENOME)
    plan.tracks += [(u, {"label": lab} if lab else {}) for u, lab in common.tracks]
    plan.position = common.position or plan.position
    plan.session_name = plan.session_name or common.name
    return plan


def resolve_found(entry, current: str, progress, cancel) -> Plan:
    """A genome picked under All genomes: a GenArk one is read as its assembly hub;
    a UCSC browser genome gets its sequence and the tracks UCSC lists for it."""
    from genomebrowser.backends import genome_catalog as gc

    if entry.source != "ucsc":
        plan = resolve([entry.key], current, progress, cancel, GENOME)
        plan.session_name = plan.session_name or f"{entry.name} {entry.key}".strip()
        return plan
    plan = Plan()
    plan.mode = GENOME
    progress("Finding the genome sequence", 0.1)
    plan.genome_url = _genome_for_db(entry.key, progress, cancel)
    plan.genome_label = entry.key
    plan.position = entry.default_pos
    progress("Reading the list of tracks", 0.4)
    g = gc.ucsc_tracks(entry.key, cancel=cancel)
    g.label = entry.title()
    hub = th.Hub(url=gc.API, name=entry.key, label=entry.title(),
                 long_label=entry.detail(), genomes=[g])
    plan.hubs.append((hub, g))
    plan.session_name = entry.title()
    progress("Done", 1.0)
    return plan


def open_genome_from_web(parent: QWidget | None, text: str = "") -> None:
    open_from_web(parent, text, GENOME)


def add_tracks_from_web(parent: QWidget | None, text: str = "") -> None:
    open_from_web(parent, text, TRACKS)


def _after_resolve(win, plan: Plan | None, err: str) -> None:
    if err or plan is None:
        QMessageBox.warning(win, _title(plan.mode if plan else TRACKS), err or "Nothing to open.")
        return
    # hub tracks: pick them
    title = _title(plan.mode)
    for hub, g in plan.hubs:
        genome_open = bool(_current_genome_name(win)) and not g.assembly_hub
        d = HubTracksDialog(win, hub, g, genome_open=genome_open, mode=plan.mode)
        if d.exec() != Dialog.DialogCode.Accepted:
            continue
        g = d.genome
        if g.assembly_hub and d.open_genome.isChecked():
            plan.genome_url = g.twobit_url
            plan.genome_label = g.name
            plan.position = plan.position or g.default_pos
            if not _twobit_supported():
                # GenArk keeps a FASTA beside the 2bit
                plan.genome_url = re.sub(r"\.2bit$", ".fa.gz", g.twobit_url)
        plan.session_name = plan.session_name or (hub.label or hub.name or "hub")
        for t in d.chosen():
            plan.tracks.append((t.url, _hub_track_settings(t)))
    if plan.notes:
        QMessageBox.information(win, title,
                                "Some addresses were left out.\n\n" + "\n\n".join(plan.notes))
    if plan.genome_url:
        url = plan.genome_url

        def done(path, error: str) -> None:
            if error or path is None:
                QMessageBox.warning(win, title,
                                    f"Could not open the genome.\n\n{error}")
                return
            _open_genome_with_tracks(win, Path(path), plan)

        run_with_progress(win, title, "Opening the genome",
                          lambda p, c: _genome_and_tracks(url, plan.tracks, p, c), done)
        return
    if plan.tracks:
        _add_tracks(win, plan.tracks, plan.position)


def _genome_and_tracks(url: str, tracks, progress, cancel):
    """The genome, with its web tracks got ready side by side meanwhile (not one
    after another once the genome is open: that was slow from far-away servers)."""
    from concurrent.futures import ThreadPoolExecutor

    from genomebrowser.backends import web_tracks as wt

    with ThreadPoolExecutor(max_workers=1) as pool:
        ready = pool.submit(wt.prefetch_all, list(tracks), None, cancel)
        path = wg.open_genome(url, progress=progress, cancel=cancel)
        if not ready.done():
            progress("Getting the tracks ready…", 0.95)
        ready.result()
    return path


def _open_genome_with_tracks(win, fasta: Path, plan: Plan) -> None:
    """A session beside the downloaded genome (its tracks are web addresses), opened
    as a tab; the browser's own loader then opens the tracks."""
    from genomebrowser.backends import genome_tracks as gt

    if not plan.tracks:
        if win is not None:
            win.genomeRequested.emit(fasta)
        return
    stem = re.sub(r"[^\w.-]+", "_", plan.session_name or fasta.name).strip("_") or "web"
    if wf.is_web_path(fasta) and plan.session_name:
        # an online session: kept in its own folder, never in the cache (qian)
        session = wsx.online_session_path(plan.session_name)
    else:
        session = fasta.with_name(f"{stem}{gt.SESSION_SUFFIX}" if plan.session_name
                                  else fasta.name + "_browser" + gt.SESSION_SUFFIX)
    tracks = [{"path": url, "name": st.get("label") or wf.url_name(url), "settings": st,
               "url": url} for url, st in plan.tracks]
    gt.write_session(session, fasta, tracks, plan.position or "")
    if win is not None:
        win.genomeRequested.emit(session)


def _add_tracks(win, tracks: list[tuple[str, dict]], position: str = "") -> None:
    panel = getattr(win, "panel", None)
    if panel is None or getattr(win, "blank", False) or not panel._data.get("contigs"):  # noqa: SLF001
        QMessageBox.information(win, "Open from the web",
                                "Open a genome first, then add the tracks (or put the "
                                "genome's address on the first line).")
        return
    have = {str(Path(t.path)) for t in panel.canvas.tracks}
    paths, settings, dup = [], [], []
    for url, st in tracks:
        if str(wf.mirror_path(url)) in have:
            dup.append(wf.url_name(url))
            continue
        paths.append(Path(url))      # open_track reads it from the web
        settings.append(st)
    if dup:
        QMessageBox.information(win, "Open from the web",
                                "Already open:\n\n" + "\n".join(dup))
    if paths:
        panel._load_tracks(paths, settings, remember=True)  # noqa: SLF001
    if position and gt_locus(position):
        panel._goto.setText(position)  # noqa: SLF001
        QTimer.singleShot(0, panel._go_to)  # noqa: SLF001


def gt_locus(text: str):
    from genomebrowser.backends import genome_tracks as gt

    return gt.parse_locus(text)


# --------------------------------------------------------------------------- paste, drop


def _is_text_input(w) -> bool:
    return isinstance(w, (QLineEdit, QTextEdit, QPlainTextEdit, QAbstractSpinBox)) or (
        isinstance(w, QComboBox) and w.isEditable())


def _web_urls(mime) -> list[str]:
    if mime is None:
        return []
    out = []
    if mime.hasUrls():
        out = [u.toString() for u in mime.urls() if not u.isLocalFile()
               and u.scheme().lower() in ("http", "https", "ftp")]
    if not out and mime.hasText():
        out = addresses_in(mime.text())
    return out


class _WebEvents(QObject):
    """App-wide: ⌘V / Ctrl+V of web addresses (not in a text box), links dropped on a
    browser window, and redraws when web pieces land."""

    landed = Signal()

    def __init__(self, app) -> None:
        super().__init__(app)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(60)
        self._timer.timeout.connect(self._redraw)
        self.landed.connect(self._timer.start, Qt.ConnectionType.QueuedConnection)
        wf.add_listener(self.landed.emit)

    def _redraw(self) -> None:
        try:
            from genomebrowser.widgets.genome_tracks_view import GenomeTracksMixin

            for w in QApplication.allWidgets():
                if isinstance(w, GenomeTracksMixin) and w.isVisible():
                    vp = getattr(w, "viewport", None)
                    (vp() if vp is not None else w).update()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        try:
            t = event.type()
            if t == QEvent.Type.KeyPress and event.matches(
                    QKeySequence.StandardKey.Paste):
                if _is_text_input(QApplication.focusWidget()):
                    return False
                win = _window_of(obj if isinstance(obj, QWidget) else None)
                if win is None or not win.isActiveWindow():
                    return False
                urls = addresses_in(QGuiApplication.clipboard().text())
                if urls:
                    QTimer.singleShot(0, lambda: open_from_web(win, "\n".join(urls)))
                    return True
            elif t in (QEvent.Type.DragEnter, QEvent.Type.DragMove):
                if isinstance(obj, QWidget) and _window_of(obj) is not None and \
                        _web_urls(event.mimeData()) and not _is_text_input(obj):
                    event.acceptProposedAction()
                    return True
            elif t == QEvent.Type.Drop:
                if isinstance(obj, QWidget) and _window_of(obj) is not None and \
                        not _is_text_input(obj):
                    urls = _web_urls(event.mimeData())
                    if urls:
                        event.acceptProposedAction()
                        win = _window_of(obj)
                        QTimer.singleShot(0, lambda: open_from_web(win, "\n".join(urls)))
                        return True
        except Exception:  # noqa: BLE001 - an event filter must never raise
            return False
        return False


_events: _WebEvents | None = None


# --------------------------------------------------------------------------- safety

ERROR_LOG = "errors.log"
_logged = [0]


def log_error(where: str) -> None:
    """The error being handled, to the terminal and to errors.log in the web cache
    (the first 50 of a run), so a report can say what went wrong."""
    import datetime
    import sys
    import traceback

    text = traceback.format_exc()
    try:
        sys.stderr.write(f"GenomeBrowser: error while {where} (drawing goes on)\n{text}")
    except Exception:  # noqa: BLE001
        pass
    if _logged[0] >= 50:
        return
    _logged[0] += 1
    try:
        path = wf.cache_root() / ERROR_LOG
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(f"--- {datetime.datetime.now().isoformat(timespec='seconds')} "
                     f"{where}\n{text}\n")
    except Exception:  # noqa: BLE001
        pass


def _guard_paint(cls, where: str) -> None:
    """An error inside a paintEvent left Qt's painter open ("endPaint() called with
    active painter") and PySide 6.12 then ends the app. The guarded paintEvent logs
    the error and returns normally (the painter is closed when its frame goes) and
    draws again a moment later."""
    orig = cls.__dict__.get("paintEvent")
    if orig is None or getattr(orig, "_gb_guarded", False):
        return

    def paintEvent(self, event, _orig=orig):  # noqa: N802
        try:
            _orig(self, event)
        except (KeyboardInterrupt, SystemExit):
            pass
        except BaseException:  # noqa: BLE001 - also a Rust panic (not an Exception)
            log_error(where)
            try:
                n = getattr(self, "_gb_paint_retries", 0)
                if n < 20:
                    self._gb_paint_retries = n + 1
                    vp = getattr(self, "viewport", None)
                    QTimer.singleShot(250, (vp() if vp is not None else self).update)
            except Exception:  # noqa: BLE001
                pass
        else:
            if getattr(self, "_gb_paint_retries", 0):
                self._gb_paint_retries = 0

    paintEvent._gb_guarded = True
    cls.paintEvent = paintEvent


def guard_painting() -> None:
    try:
        from genomebrowser.widgets import contig_view as cv

        for name in ("ContigCanvas", "ContigOverview", "ContigLegend"):
            cls = getattr(cv, name, None)
            if cls is not None:
                _guard_paint(cls, f"drawing ({name})")
    except Exception:  # noqa: BLE001
        pass


def install(app) -> None:
    """Once, at start: the cache limit, paste and drop of links, redraws."""
    global _events
    apply_saved_limit()
    guard_painting()
    if _events is None and app is not None:
        _events = _WebEvents(app)
        app.installEventFilter(_events)
        app.aboutToQuit.connect(wf.flush_all)


def add_file_menu_action(win, menu, shortcut: bool = True):
    """File › Open genome from the web… and Add tracks from the web… (after Open
    genome…; qian 2026-12-08: two windows, not one)."""
    act = menu.addAction("Open genome from the web…", lambda: open_genome_from_web(win))
    act.setToolTip("A FASTA or 2bit file, an assembly hub, a GenArk accession or a UCSC "
                   "link, by web address")
    second = menu.addAction("Add tracks from the web…", lambda: add_tracks_from_web(win))
    second.setToolTip("Track files, track hubs or UCSC links with hubs, by web address, "
                      "for the genome in front")
    second.setEnabled(bool(_current_genome_name(win)))
    if shortcut:
        act.setShortcut(QKeySequence("Ctrl+Shift+O"))
        second.setShortcut(QKeySequence("Ctrl+Alt+O"))
    return act


def add_tracks_menu_action(panel, menu) -> None:
    """Tracks › Add tracks from the web…"""
    menu.addAction("Add tracks from the web…", lambda: add_tracks_from_web(panel))


# --------------------------------------------------------------------------- web genomes


def run_and_wait(parent: QWidget | None, title: str, heading: str, fn):
    """``run_with_progress`` that returns ``(result, error)`` when the work ends
    (the window stays usable meanwhile; Cancel gives error "Cancelled.")."""
    dlg = ProgressDialog(parent, title, heading)
    job = _Job(fn, None)
    loop = QEventLoop()
    out: list = [None, "Cancelled."]

    def tick(status: str, frac: float) -> None:
        if dlg._canceled:  # noqa: SLF001
            job.cancelled = True
            return
        dlg.set_status(status)
        dlg.set_fraction(frac)

    def finished(result, error: str) -> None:
        out[0], out[1] = result, ("Cancelled." if job.cancelled else error)
        loop.quit()

    dlg._cancel_btn.clicked.connect(lambda: setattr(job, "cancelled", True))  # noqa: SLF001
    job.tick.connect(tick)
    job.done.connect(finished)
    _jobs.append(job)
    dlg.show()
    job.start()
    loop.exec()
    job.wait()
    if job in _jobs:
        _jobs.remove(job)
    dlg.close()
    dlg.deleteLater()
    job.deleteLater()
    return out[0], out[1]


def reopen_session_genome(session: Path, parent: QWidget | None = None) -> Path | None:
    """An online session whose genome is not in this computer's web cache (cleared,
    or the session came from another computer): open the genome from its address
    again and point the session at it. The genome's path, or None."""
    url = wsx.genome_url_of(session)
    if not url:
        return None
    path, err = run_and_wait(parent, "Open session", f"Opening {wf.url_name(url)} "
                             "from the web", lambda p, c: wg.open_genome(url, progress=p,
                                                                         cancel=c))
    if err or path is None:
        if err != "Cancelled.":
            QMessageBox.warning(parent, "Open session",
                                f"Could not open the genome of {Path(session).name} "
                                f"from the web.\n\n{err}")
        return None
    try:
        wsx.set_reference(Path(session), Path(path))
    except (OSError, ValueError):
        pass
    return Path(path)


def whole_genome_ready(parent: QWidget | None, path) -> bool:
    """Work that reads every base (BUSCO search of the genome, …): a web genome read
    in pieces is fetched whole first, after asking. False when the person says no
    or the download fails."""
    try:
        missing = wg.missing_bytes(path)
    except Exception:  # noqa: BLE001
        return True
    if not missing:
        return True
    title = "Genome from the web"
    if QMessageBox.question(
            parent, title,
            f"This reads every base of the genome, and {wg.size_text(missing)} of it "
            "is not on this computer yet.\n\nDownload it now? It stays in the web "
            "cache for next time.") != QMessageBox.StandardButton.Yes:
        return False

    def work(progress, cancel):
        def tick(done: int, total: int) -> None:
            progress(f"Downloading {wf._mb(done)} of {wf._mb(total)}",  # noqa: SLF001
                     done / max(1, total))

        wg.fetch_all(path, progress=tick, cancel=cancel)

    _r, error = run_and_wait(parent, title, "Downloading the genome", work)
    if error and error != "Cancelled.":
        QMessageBox.warning(parent, title, f"Could not download the genome.\n\n{error}")
    return not error


class _SequencePost(QObject):
    ready = Signal(object, str, object, str)    # panel ref, name, bases or None, error


_seq_post: _SequencePost | None = None
_seq_busy: set = set()


def _sequence_post() -> _SequencePost:
    global _seq_post
    if _seq_post is None:
        _seq_post = _SequencePost()
        _seq_post.ready.connect(_apply_sequence)
    return _seq_post


def web_sequence_later(panel, ref, entry):
    """Hook for the genome browser's chromosome model (contig_view._browser_model):
    None for a local genome (it reads the bases as usual). For a web genome whose
    bases of ``entry`` are not in the cache yet: "" now (tracks draw at once) while
    a worker fetches them; they are put into the model and drawn when they land."""
    if ref is None or entry is None:
        return None
    try:
        if not wg.is_web_genome(ref) or wg.sequence_is_local(ref, entry):
            return None
    except Exception:  # noqa: BLE001
        return None
    import threading
    import weakref

    from genomebrowser.backends import genome_tracks as gt

    try:
        pref = weakref.ref(panel)
    except TypeError:
        pref = (lambda p: (lambda: p))(panel)
    key = (str(ref), entry.name)
    if key in _seq_busy:
        return ""
    _seq_busy.add(key)
    post = _sequence_post()

    def job() -> None:
        try:
            seq, err = gt.fetch_sequence(Path(ref), entry), ""
        except Exception as exc:  # noqa: BLE001 - shown in the model's place
            seq, err = None, str(exc) or type(exc).__name__
        _seq_busy.discard(key)
        try:
            post.ready.emit(pref, entry.name, seq, err)
        except RuntimeError:
            pass

    # its own thread: the web pool's workers fetch the pieces this waits for
    threading.Thread(target=job, name="web-genome", daemon=True).start()
    return ""


def _apply_sequence(pref, name: str, seq, error: str) -> None:
    try:
        panel = pref()
        if panel is None:
            return
        models = getattr(panel, "_contig_models", None)
        mdl = models.get(name) if models is not None else None
        if mdl is None or mdl.reference:
            return
        if seq is None:
            models.pop(name, None)            # fetched again when chosen again
            title = getattr(panel, "_title", None)
            if title is not None:
                title.setToolTip(f"The bases of {name} could not be fetched: {error}")
            return
        mdl.reference = seq
        canvas = panel.canvas
        if canvas.model is mdl:
            fn = getattr(canvas, "_tracks_changed", None)
            if fn is not None:
                fn()
            canvas.viewport().update()
    except Exception:  # noqa: BLE001 - a Qt slot must not raise
        pass
