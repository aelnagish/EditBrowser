"""BUSCO in the gene editor (``backends.busco``): Tools › BUSCO…
opens the BUSCO window (run, every BUSCO gene with its call as the models are now,
click to go there, find the missing ones in the genome); the Curate page shows the
score in one line that follows every edit."""
from __future__ import annotations

import subprocess
import sys
import threading
from pathlib import Path

from PySide6.QtCore import QSettings, QSize, Qt, QTimer, QUrl
from PySide6.QtGui import QColor, QFont, QDesktopServices, QPainter
from PySide6.QtWidgets import (QApplication, QComboBox, QDialog, QFileDialog, QFrame,
                               QGridLayout, QHBoxLayout, QHeaderView, QInputDialog, QLabel,
                               QLineEdit, QListWidget, QListWidgetItem, QMenu,
                               QMessageBox, QSizePolicy, QStyledItemDelegate,
                               QStyleOptionViewItem, QTableWidget,
                               QTableWidgetItem, QVBoxLayout, QWidget)

from editbrowser.backends import busco
from editbrowser.widgets import rail_style as rs

LINEAGE_KEY = "busco/lineage"
TITLE = "BUSCO"  # qian 2026-11-30: was "BUSCO genes"
# the bar and the status words: complete blue, duplicated light blue, fragmented
# orange, too long violet, missing grey (none of them the problem red)
COLORS = {"S": "#3d7be0", "D": "#9cc0f0", "L": "#8e6cc0", "F": "#f0a030", "M": "#b8b8b8"}
# only BUSCO's own categories (qian 2026-11-30); Complete counts the duplicated ones
# and the too long ones too, as BUSCO's C does
SHOW = (("All", "SDLFM"), ("Complete", "SDL"), ("Duplicated", "D"),
        ("Fragmented", "F"), ("Missing", "M"))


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
    from editbrowser.widgets import dialogs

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
                                "EditBrowser to use it.")
        return False
    return True


FOLDERS_KEY = "busco/folders"
DATA_URL = "https://busco-data.ezlab.org/v5/data"


HOME_KEY = "busco/download_dir"


def default_home() -> Path:
    return Path.home() / "busco_downloads"


def lineage_home() -> Path:
    """Where lineages are downloaded to: BUSCO's own default folder, or the folder
    chosen in the lineage window (qian 2026-11-30)."""
    kept = str(QSettings().value(HOME_KEY, "") or "")
    return Path(kept) if kept else default_home()


def set_lineage_home(folder) -> None:
    QSettings().setValue(HOME_KEY, str(folder))


def short_path(p) -> str:
    """A path with the home folder as ~."""
    s, home = str(p), str(Path.home())
    return "~" + s[len(home):] if s == home or s.startswith(home + "/") else s


def known_folders() -> list[Path]:
    """Folders to look for lineages in: BUSCO's download folder, the folders added
    before and the one the last lineage came from."""
    s = QSettings()
    out = [lineage_home(), default_home()]
    kept = str(s.value(LINEAGE_KEY, "") or "")
    if kept:
        out.append(Path(kept).parent)
    raw = s.value(FOLDERS_KEY, []) or []
    if isinstance(raw, str):
        raw = [raw]
    out += [Path(x) for x in raw if x]
    return list(dict.fromkeys(out))


def remember_folder(folder) -> None:
    s = QSettings()
    raw = s.value(FOLDERS_KEY, []) or []
    if isinstance(raw, str):
        raw = [raw]
    got = [str(folder)] + [x for x in raw if x and x != str(folder)]
    s.setValue(FOLDERS_KEY, got[:12])


LINEAGES_PAGE = f"{DATA_URL}/lineages/"


def manual_hint(name: str = "") -> str:
    """How to get a lineage by hand when a download fails."""
    what = f"{name}.<date>.tar.gz" if name else "the lineage's .tar.gz file"
    return (f"You can download it yourself: get {what} from {LINEAGES_PAGE} in a web "
            f"browser, unpack it (double-click it, or tar -xzf in a terminal) into "
            "any folder, then click Add local database… and choose that folder.")


def local_databases() -> list[Path]:
    """Folders of lineages added by hand (not the lineage folder itself)."""
    home = lineage_home()
    skip = {str(home), str(home / "lineages")}
    out = []
    for f in known_folders():
        if str(f) in skip or str(f).rstrip("/") in skip:
            continue
        try:
            if busco.find_lineages(f):
                out.append(f)
        except OSError:
            continue
    return list(dict.fromkeys(out))


HIDDEN_KEY = "busco/hidden"


def _hidden() -> list[str]:
    raw = QSettings().value(HIDDEN_KEY, []) or []
    return [raw] if isinstance(raw, str) else [x for x in raw if x]


def hide_lineage(path, hide: bool = True) -> None:
    """Remove a lineage from the list (files kept), or show it again."""
    got = [x for x in _hidden() if x != str(path)]
    if hide:
        got.append(str(path))
    QSettings().setValue(HIDDEN_KEY, got)


def installed_lineages() -> list[Path]:
    """Every lineage folder found in the known folders (not the removed ones)."""
    out: list[Path] = []
    for f in known_folders():
        try:
            out += busco.find_lineages(f)
        except OSError:
            continue
    kept = str(QSettings().value(LINEAGE_KEY, "") or "")
    if kept and busco.is_lineage(Path(kept)):
        out.append(Path(kept))
    seen, uniq = set(_hidden()), []
    for p in out:
        if str(p) in seen:
            continue
        key = str(p.resolve()) if p.exists() else str(p)
        if key not in seen:
            seen.add(key)
            uniq.append(p)
    return uniq


def _hmm_count(p: Path) -> int:
    try:
        return sum(1 for _x in (p / "hmms").glob("*.hmm"))
    except OSError:
        return 0


def _ssl_context():
    """Certificates for https: certifi's when installed (a Python from python.org on
    macOS has none of its own: qian 2026-11-30 got CERTIFICATE_VERIFY_FAILED)."""
    import ssl

    try:
        import certifi

        return ssl.create_default_context(cafile=certifi.where())
    except Exception:                  # noqa: BLE001 - the system's then
        return ssl.create_default_context()


def _is_cert_error(exc) -> bool:
    import ssl

    why = getattr(exc, "reason", exc)
    return isinstance(why, ssl.SSLError) or "CERTIFICATE_VERIFY_FAILED" in str(exc)


def _curl(url: str, dest: Path | None = None, state=None, timeout: int = 60) -> bytes:
    """Fetch with curl (it uses the computer's own certificates); into ``dest``
    when given, with the size so far in ``state``."""
    import shutil
    import time

    exe = shutil.which("curl") or "/usr/bin/curl"
    if dest is None:
        r = subprocess.run([exe, "-fsSL", "--max-time", str(timeout), url],
                           capture_output=True, timeout=timeout + 10)
        if r.returncode != 0:
            raise RuntimeError(r.stderr.decode(errors="replace")[-400:] or
                               f"curl failed ({r.returncode})")
        return r.stdout
    proc = subprocess.Popen([exe, "-fsSL", "-o", str(dest), url],
                            stderr=subprocess.PIPE)
    while proc.poll() is None:
        if state is not None:
            if state.get("stop"):
                proc.kill()
                raise RuntimeError("Stopped.")
            try:
                state["status"] = f"{dest.stat().st_size / 1e6:,.0f} MB"
            except OSError:
                pass
        time.sleep(0.3)
    if proc.returncode != 0:
        err = proc.stderr.read().decode(errors="replace") if proc.stderr else ""
        raise RuntimeError(err[-400:] or f"curl failed ({proc.returncode})")
    return b""


def _read_url(url: str, timeout: int = 30) -> bytes:
    import urllib.error
    import urllib.request

    try:
        with urllib.request.urlopen(url, timeout=timeout, context=_ssl_context()) as fh:
            return fh.read()
    except (urllib.error.URLError, OSError) as exc:
        if not _is_cert_error(exc):
            raise
        return _curl(url, timeout=timeout)


def available_lineages(exe=None) -> tuple[list[str], dict[str, str]]:
    """The lineages BUSCO offers for download: (names, name -> file date). With BUSCO
    installed its own list (busco --list-datasets); else BUSCO's data server."""
    import re

    if exe is not None:
        try:
            r = subprocess.run([str(exe), "--list-datasets"], capture_output=True,
                               text=True, timeout=120)
            names = list(dict.fromkeys(re.findall(r"\b([A-Za-z0-9_]+_odb\d+)\b",
                                                  r.stdout + r.stderr)))
            if names:
                return sorted(names), {}
        except (OSError, subprocess.SubprocessError):
            pass
    text = _read_url(f"{DATA_URL}/file_versions.tsv").decode(errors="replace")
    return parse_versions(text)


_MD5: dict[str, str] = {}          # lineage -> md5 of its .tar.gz (file_versions.tsv)


def parse_versions(text: str) -> tuple[list[str], dict[str, str]]:
    """file_versions.tsv: name, date, md5, domain, kind. Only plain lineage names
    (fungi_odb12, not the older fungi_odb12.2 entries)."""
    import re

    dates: dict[str, str] = {}
    for ln in text.splitlines():
        f = ln.split("\t")
        if len(f) >= 2 and re.fullmatch(r"[A-Za-z0-9_]+_odb\d+", f[0]) and \
                (len(f) < 5 or f[-1].strip() == "lineages"):
            dates[f[0]] = f[1].strip()
            if len(f) >= 3 and len(f[2].strip()) == 32:
                _MD5[f[0]] = f[2].strip()
    return sorted(dates), dates


def download_lineage(parent, name: str, exe=None, dates=None, wait: bool = False):
    """Download one lineage into <download folder>/lineages; returns its folder."""
    home = lineage_home()
    target = home / "lineages" / name

    def work(state):
        if exe is not None:
            state["status"] = f"busco --download {name}"
            try:
                subprocess.run([str(exe), "--download", name, "--download_path",
                                str(home)], capture_output=True, text=True,
                               cwd=str(home.parent), timeout=3600)
            except (OSError, subprocess.SubprocessError):
                pass
            if busco.is_lineage(target):
                return target
            # BUSCO's own download failed (a broken install): fetch it directly
        import hashlib
        import tarfile
        import tempfile
        import urllib.error
        import urllib.request

        date = (dates or {}).get(name)
        if not date:
            raise RuntimeError(f"{name} is not on BUSCO's data server.")
        url = f"{DATA_URL}/lineages/{name}.{date}.tar.gz"
        (home / "lineages").mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=str(home)) as tmp:
            arch = Path(tmp) / f"{name}.tar.gz"
            try:
                with urllib.request.urlopen(url, timeout=60, context=_ssl_context()) \
                        as src, open(arch, "wb") as dst:
                    total = int(src.headers.get("Content-Length") or 0)
                    got = 0
                    while True:
                        if state["stop"]:
                            raise RuntimeError("Stopped.")
                        chunk = src.read(1 << 20)
                        if not chunk:
                            break
                        dst.write(chunk)
                        got += len(chunk)
                        state["status"] = (f"{got / 1e6:,.0f} of {total / 1e6:,.0f} MB"
                                           if total else f"{got / 1e6:,.0f} MB")
            except (urllib.error.URLError, OSError) as exc:
                if not _is_cert_error(exc):
                    raise
                _curl(url, arch, state)          # the computer's own certificates
            want = _MD5.get(name)
            if want:
                h = hashlib.md5()
                with open(arch, "rb") as fh:
                    for chunk in iter(lambda: fh.read(1 << 20), b""):
                        h.update(chunk)
                if h.hexdigest() != want:
                    raise RuntimeError("The download is damaged (its checksum does not "
                                       "match). Please try again.")
            state["status"] = "Unpacking…"
            with tarfile.open(arch) as tar:
                tar.extractall(home / "lineages", filter="data") \
                    if sys.version_info >= (3, 12) else tar.extractall(home / "lineages")
        return target

    home.mkdir(parents=True, exist_ok=True)
    state = _in_background(parent, f"Downloading the BUSCO lineage {name}…", 0, work,
                           wait)
    if state["stop"]:
        return None
    if state.get("error") is not None or not busco.is_lineage(target):
        QMessageBox.warning(parent, TITLE, f"{name} could not be downloaded.\n\n"
                            f"{state.get('error') or 'No lineage folder after it.'}"
                            f"\n\n{manual_hint(name)}")
        return None
    remember_folder(home)
    return target


class _TwoLines(QStyledItemDelegate):
    """A lineage row: its name, and its folder in grey under it (qian 2026-11-30)."""

    def sizeHint(self, option, index):  # noqa: N802
        fm = option.fontMetrics
        return QSize(option.rect.width(), 2 * fm.lineSpacing() + 12)

    def paint(self, painter, option, index):
        from PySide6.QtWidgets import QStyle

        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        text, opt.text = opt.text, ""
        w = opt.widget
        (w.style() if w is not None else QApplication.style()).drawControl(
            QStyle.ControlElement.CE_ItemViewItem, opt, painter, w)
        r = option.rect.adjusted(8, 5, -8, -5)
        fm = option.fontMetrics
        painter.save()
        painter.setPen(option.palette.text().color())
        painter.drawText(r.left(), r.top() + fm.ascent(), text)
        path = short_path(index.data(Qt.ItemDataRole.UserRole) or "")
        painter.setPen(QColor(rs.muted(w)) if w is not None else QColor("#888"))
        painter.drawText(r.left(), r.top() + fm.lineSpacing() + fm.ascent(),
                         fm.elidedText(path, Qt.TextElideMode.ElideMiddle, r.width()))
        painter.restore()


class LineageDialog(QDialog):
    """Pick a BUSCO lineage: the ones on this computer, a download from BUSCO's list,
    or a folder of your own (qian 2026-11-30: make the database easy)."""

    def __init__(self, parent, note: str = "", tracks=None, track_start: int = 0) -> None:
        """``tracks``: gene track names to choose from too (Run protein mode: one
        window for both, qian 2026-11-30)."""
        from PySide6.QtGui import QFontMetrics

        from editbrowser.widgets import dialogs

        super().__init__(parent)
        lin_note = ("The set of genes BUSCO looks for. Pick the one closest to your "
                    "species, for example a fungal class such as leotiomycetes_odb10, "
                    "or fungi_odb12.")
        self.tracks = None
        if tracks:
            self.setWindowTitle("Run protein mode")
            self.resize(640, 560)
            box, foot, self.c = dialogs.frame(
                self, "Run protein mode",
                note or "Choose the gene track to check and the BUSCO lineage to "
                "search its proteins with.")

            def head(text: str) -> None:
                h = QLabel(text, self)
                h.setFont(dialogs.px_font(self, 13, QFont.Weight.DemiBold))
                box.addWidget(h)

            head("Gene track")
            self.tracks = QListWidget(self)
            rs.flat_list(self.tracks)
            self.tracks.addItems(list(tracks))
            self.tracks.setCurrentRow(max(0, min(track_start, len(tracks) - 1)))
            fm = QFontMetrics(self.tracks.font())
            self.tracks.setFixedHeight(min(5, max(2, len(tracks))) * (fm.lineSpacing()
                                                                       + 10) + 8)
            box.addWidget(self.tracks)
            box.addSpacing(6)
            head("BUSCO lineage")
            box.addWidget(dialogs.hint_label(lin_note, self, self.c))
        else:
            self.setWindowTitle("BUSCO lineage")
            self.resize(560, 440)
            box, foot, self.c = dialogs.frame(self, "BUSCO lineage", note or lin_note)
        self.list = QListWidget(self)
        rs.flat_list(self.list)
        self.list.setItemDelegate(_TwoLines(self.list))
        self.list.setToolTip("Right-click a lineage to copy its path, show it in the "
                             "Finder or remove it")
        self.list.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.list.customContextMenuRequested.connect(self._menu)
        self.list.itemDoubleClicked.connect(lambda _i: self.accept())
        box.addWidget(self.list, 1)
        self.empty = QLabel("No lineage on this computer yet: download one, or add "
                            "a local database.", self)
        self.empty.setWordWrap(True)
        self.empty.setStyleSheet(f"color: {rs.muted(self)};")
        box.addWidget(self.empty)
        # while BUSCO's list loads: a small spinner line, the window stays usable
        self.loading = dialogs.hint_label("", self, self.c)
        self.loading.hide()
        box.addWidget(self.loading)
        self._spin = QTimer(self)
        self._spin.setInterval(120)
        self._spin_i = 0
        dl = dialogs.footer_button("Download a lineage…", self, self.c)
        self.dl = dl
        dl.clicked.connect(self.download)
        add = dialogs.footer_button("Add local database…", self, self.c)
        add.setToolTip("A lineage you downloaded yourself, or a folder holding "
                       "lineages (such as a busco_downloads folder); remembered for "
                       "next time")
        add.clicked.connect(self.add_folder)
        cancel = dialogs.footer_button("Cancel", self, self.c)
        cancel.clicked.connect(self.reject)
        self.use = dialogs.footer_button("Run" if tracks else "Use", self, self.c)
        self.use.clicked.connect(self.accept)
        self.use.setDefault(True)
        for b in (dl, add):
            foot.addWidget(b)
        foot.addStretch(1)
        foot.addWidget(cancel)
        foot.addWidget(self.use)
        self.fill()

    def fill(self, pick: Path | None = None) -> None:
        self.list.clear()
        kept = str(QSettings().value(LINEAGE_KEY, "") or "")
        want = str(pick or kept)
        for p in installed_lineages():
            n = _hmm_count(p)
            it = QListWidgetItem(f"{p.name}   ({n:,} genes)" if n else p.name)
            it.setData(Qt.ItemDataRole.UserRole, str(p))
            it.setToolTip(str(p))
            self.list.addItem(it)
            if str(p) == want:
                self.list.setCurrentItem(it)
        if self.list.currentItem() is None and self.list.count():
            self.list.setCurrentRow(0)
        self.empty.setVisible(self.list.count() == 0)
        self.use.setEnabled(self.list.count() > 0)
        self.dl.setToolTip("Choose one from BUSCO's list, then the folder to keep "
                           "it in")

    def _menu(self, pos) -> None:
        it = self.list.itemAt(pos)
        if it is None:
            return
        path = Path(it.data(Qt.ItemDataRole.UserRole))
        m = QMenu(self)
        m.addAction("Copy path", lambda: QApplication.clipboard().setText(str(path)))
        m.addAction("Reveal in Finder" if sys.platform == "darwin" else
                    "Show in folder", lambda: reveal(path))
        m.addSeparator()
        m.addAction("Remove from list", lambda: self.remove(path))
        m.addAction("Move to Trash…", lambda: self.trash(path))
        m.exec(self.list.viewport().mapToGlobal(pos))

    def remove(self, path: Path) -> None:
        """Out of the list; the files stay (Add local database… brings it back)."""
        hide_lineage(path)
        if str(QSettings().value(LINEAGE_KEY, "") or "") == str(path):
            QSettings().remove(LINEAGE_KEY)
        self.fill()

    def trash(self, path: Path) -> None:
        from PySide6.QtCore import QFile

        if QMessageBox.question(
                self, TITLE, f"Move {path.name} to the Trash?\n\n{path}\n\nYou can "
                "take it back out of the Trash.") != QMessageBox.StandardButton.Yes:
            return
        if not QFile.moveToTrash(str(path)):
            QMessageBox.warning(self, TITLE, f"{path.name} could not be moved to the "
                                f"Trash.\n\n{path}")
            return
        self.remove(path)


    def chosen_track(self) -> int | None:
        return self.tracks.currentRow() if self.tracks is not None and \
            self.tracks.currentRow() >= 0 else None

    def chosen(self) -> Path | None:
        it = self.list.currentItem()
        return Path(it.data(Qt.ItemDataRole.UserRole)) if it is not None else None

    def add_folder(self) -> None:
        name = QFileDialog.getExistingDirectory(self, "Local database: a BUSCO "
                                                "lineage, or a folder of lineages",
                                                str(Path.home()))
        if not name:
            return
        found = busco.find_lineages(name)
        if not found:
            QMessageBox.warning(self, TITLE, "No BUSCO lineage there. A lineage folder "
                                "holds hmms/ and scores_cutoff.")
            return
        for f in found:                     # removed from the list before: back
            hide_lineage(f, False)
        remember_folder(Path(found[0]).parent)
        self.fill(found[0])

    def download(self) -> None:
        """BUSCO's list of lineages, read in the background (no busy cursor)."""
        if self._spin.isActive():
            return
        exe = None          # straight from BUSCO's server, no BUSCO install needed
        state: dict = {}

        def run():
            try:
                state["got"] = available_lineages(exe)
            except Exception as exc:                 # noqa: BLE001 - said below
                state["err"] = exc

        th = threading.Thread(target=run, daemon=True)
        th.start()
        self.dl.setEnabled(False)
        self.loading.show()
        frames = "◐◓◑◒"

        def tick():
            if th.is_alive():
                self._spin_i += 1
                self.loading.setText(f"{frames[self._spin_i % 4]}  Loading BUSCO's list "
                                     "of lineages…")
                return
            self._spin.stop()
            try:
                self._spin.timeout.disconnect(tick)
            except (RuntimeError, TypeError):
                pass
            self.loading.hide()
            self.dl.setEnabled(True)
            names, dates = state.get("got") or ([], {})
            self._pick_download(exe, names, dates, state.get("err"))

        tick()
        self._spin.timeout.connect(tick)
        self._spin.start()

    def _pick_download(self, exe, names, dates, err) -> None:
        if not names:
            QMessageBox.warning(self, TITLE, "The list of lineages could not be read"
                                + (f":\n\n{err}" if err else ".")
                                + f"\n\n{manual_hint()}")
            return
        have = {p.name for p in installed_lineages()}
        names = [n for n in names if n not in have] or names
        pick = choose_download(self, names)
        if pick is None:
            return
        got, home = pick
        set_lineage_home(Path(home))
        path = download_lineage(self, got, exe, dates)
        if path is not None:
            self.fill(path)


def choose_download(parent, names: list[str]):
    """The lineage to download and the folder to keep it in (the last one first):
    (name, folder), or None."""
    from editbrowser.widgets import dialogs

    d = dialogs.Dialog(parent, "Download a lineage", width=0)
    find = QLineEdit(d)
    find.setPlaceholderText(f"Find one of {len(names):,} lineages…")
    find.setClearButtonEnabled(True)
    d.body.addWidget(find)
    lst = QListWidget(d)
    rs.flat_list(lst)
    lst.addItems(names)
    lst.setCurrentRow(0)
    lst.setMinimumHeight(260)
    d.body.addWidget(lst, 1)

    def filt(text: str) -> None:
        t = text.strip().lower()
        first = None
        for i in range(lst.count()):
            it = lst.item(i)
            hide = bool(t) and t not in it.text().lower()
            it.setHidden(hide)
            if not hide and first is None:
                first = it
        if lst.currentItem() is None or lst.currentItem().isHidden():
            lst.setCurrentItem(first)

    find.textChanged.connect(filt)
    folder = {"path": lineage_home()}
    row = QHBoxLayout()
    row.setSpacing(8)
    where = dialogs.hint_label("", d)
    row.addWidget(where, 1)

    def show_where() -> None:
        where.setText(f"Saved to {short_path(folder['path'] / 'lineages')}")

    def change() -> None:
        got = QFileDialog.getExistingDirectory(d, "Folder to keep BUSCO lineages in",
                                               str(folder["path"]))
        if got:
            folder["path"] = Path(got)
            show_where()

    ch = dialogs.footer_button("Change…", d)
    ch.clicked.connect(change)
    row.addWidget(ch)
    d.body.addLayout(row)
    show_where()
    d.button("Cancel", d.reject)
    d.button("Download", d.accept, default=True)
    lst.itemDoubleClicked.connect(lambda _i: d.accept())
    d.resize(520, 520)
    if d.exec() != QDialog.DialogCode.Accepted:
        return None
    it = lst.currentItem()
    if it is None or it.isHidden():
        return None
    return it.text().strip(), folder["path"]


def reveal(path: Path) -> None:
    """Show a folder in the Finder (selected), or open its parent elsewhere."""
    if sys.platform == "darwin":
        subprocess.Popen(["open", "-R", str(path)])
    else:
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(Path(path).parent)))


def pick_lineage(parent, start=None) -> Path | None:
    """A lineage folder, chosen in the lineage window (the last one picked first)."""
    d = LineageDialog(parent)
    if d.exec() != QDialog.DialogCode.Accepted:
        return None
    got = d.chosen()
    if got is None:
        return None
    QSettings().setValue(LINEAGE_KEY, str(got))
    return got


def choose_run(parent, items: list[str], start: int = 0):
    """Run protein mode's one window: (gene track index, lineage folder), or None."""
    d = LineageDialog(parent, tracks=items, track_start=start)
    if d.exec() != QDialog.DialogCode.Accepted:
        return None
    k, got = d.chosen_track(), d.chosen()
    if k is None or got is None:
        return None
    QSettings().setValue(LINEAGE_KEY, str(got))
    return k, got


def out_path(track_path, lin_name: str, suffix: str = busco.BUSCO_SUFFIX) -> Path:
    p = Path(track_path)
    stem = p.name
    for ext in (".gz", ".gff3", ".gff", ".gtf", ".bed"):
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
    from editbrowser.backends import genome_tracks as gt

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
    from editbrowser.widgets import dialogs

    import time

    bar = dialogs.ProgressDialog(parent, TITLE, text)
    bar._cancel_btn.setText("Stop")
    if total <= 0:                       # no count to show (BUSCO itself): time and step
        bar._bar.setRange(0, 0)
    bar.show()
    t0 = time.monotonic()
    th = threading.Thread(target=run, name="busco", daemon=True)
    th.start()
    while th.is_alive():
        QApplication.processEvents()
        if bar._canceled:
            state["stop"] = True
        if total <= 0:
            m, sec = divmod(int(time.monotonic() - t0), 60)
            bar._pct_lbl.setText(f"{m}:{sec:02d}")
            bar.set_status(state.get("status", ""))
        else:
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


TARGET_KEY = "_busco_target"
RUN_ALONE_KEY = "_busco_run_alone"   # a genome run opened with no gene track
URL = "https://busco.ezlab.org"


def gene_tracks(editor) -> list:
    """Every open gene track (GFF3 / GTF with gene models): the one being edited
    first, then the others (qian 2026-11-30: several GFFs can be loaded)."""
    from editbrowser.backends import gene_models as gm
    from editbrowser.backends.protein_domains import DOMAINS_SUFFIX

    edit = editor.track()
    out = [edit] if edit is not None else []
    seen = {str(edit.path)} if edit is not None else set()
    known = editor.__dict__.setdefault("_busco_has_models", {})
    for x in getattr(editor.canvas, "tracks", ()):
        p = str(getattr(x, "path", "") or "")
        if not p or p in seen or getattr(x, "editable", False) or \
                getattr(x, "format", "") != "annotation" or \
                p.endswith((busco.BUSCO_SUFFIX, busco.MISSING_SUFFIX, DOMAINS_SUFFIX)):
            continue
        if p not in known:
            known[p] = gm.has_gene_models(Path(p)) or bed_has_models(Path(p))
        if known[p]:
            seen.add(p)
            out.append(x)
    return out


def _is_bed(path) -> bool:
    return str(path).lower().removesuffix(".gz").endswith(".bed")


def _bed_lines(path):
    import gzip

    opener = gzip.open if str(path).lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.strip() and not ln.startswith(("#", "track", "browser")):
                yield ln.rstrip("\n").split("\t")


def bed_has_models(path: Path, lines: int = 2000) -> bool:
    """A BED of transcripts (BED12 blocks, or a thick part = CDS): one BUSCO can
    use (qian 2026-11-30: GFF, GTF or BED)."""
    if not _is_bed(path) or str(path).endswith(".junctions.bed"):
        return False
    try:
        for k, f in enumerate(_bed_lines(path)):
            if k >= lines:
                break
            if len(f) >= 12 or (len(f) >= 8 and f[6].isdigit() and f[7].isdigit()
                                and int(f[7]) > int(f[6])):
                return True
    except (OSError, ValueError):
        return False
    return False


def bed_as_gff3(path: Path) -> Path:
    """A BED of transcripts as GFF3 (gene + mRNA + exons + CDS from the thick
    part), in a cache folder, for BUSCO to read like any gene track."""
    import hashlib
    import tempfile

    st = path.stat()
    key = hashlib.md5(f"{path}:{st.st_mtime_ns}:{st.st_size}".encode()).hexdigest()
    out = Path(tempfile.gettempdir()) / "editbrowser_busco" / f"{key}.gff3"
    if out.exists():
        return out
    rows = ["##gff-version 3"]
    seen: dict[str, int] = {}
    for f in _bed_lines(path):
        if len(f) < 3:
            continue
        chrom, a, b = f[0], int(f[1]), int(f[2])
        name = f[3] if len(f) > 3 and f[3] else f"{chrom}_{a + 1}"
        seen[name] = seen.get(name, 0) + 1
        if seen[name] > 1:
            name = f"{name}_{seen[name]}"
        strand = f[5] if len(f) > 5 and f[5] in "+-" else "+"
        ts, te = (int(f[6]), int(f[7])) if len(f) >= 8 and f[6].isdigit() \
            and f[7].isdigit() else (a, a)
        if len(f) >= 12 and f[10].strip(","):
            sizes = [int(x) for x in f[10].strip(",").split(",")]
            starts = [int(x) for x in f[11].strip(",").split(",")]
            exons = [(a + s0, a + s0 + n) for s0, n in zip(starts, sizes)]
        else:
            exons = [(a, b)]
        gid = f"{name}.gene"
        rows.append("\t".join([chrom, "BED", "gene", str(a + 1), str(b), ".", strand,
                               ".", f"ID={gid};Name={name}"]))
        rows.append("\t".join([chrom, "BED", "mRNA", str(a + 1), str(b), ".", strand,
                               ".", f"ID={name};Parent={gid};Name={name}"]))
        for s0, e0 in exons:
            rows.append("\t".join([chrom, "BED", "exon", str(s0 + 1), str(e0), ".",
                                   strand, ".", f"Parent={name}"]))
        if te > ts:
            for s0, e0 in exons:
                lo, hi = max(s0, ts), min(e0, te)
                if lo < hi:
                    rows.append("\t".join([chrom, "BED", "CDS", str(lo + 1), str(hi),
                                           ".", strand, "0", f"Parent={name}"]))
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".part")
    tmp.write_text("\n".join(rows) + "\n")
    tmp.replace(out)
    return out


def track_label(editor, t) -> str:
    """A gene track in the window's track list."""
    name = getattr(t, "name", "") or Path(t.path).name
    if t is editor.track() and "edit" not in name.lower():
        name += " (being edited)"
    return name


def view_track(editor, path: Path):
    """A gene track that is not being edited, read once for BUSCO (its genes, to
    search their proteins and go to them); None when it can't be read."""
    from editbrowser.backends.gene_models import GeneEditTrack

    path = Path(path)
    cache = editor.__dict__.setdefault("_busco_views", {})
    try:
        stamp = path.stat().st_mtime_ns
    except OSError:
        return None
    got = cache.get(str(path))
    if got is None or got[0] != stamp:
        try:
            src = bed_as_gff3(path) if _is_bed(path) else path
            tr = GeneEditTrack(src, Path(path).name)
        except Exception:                 # noqa: BLE001 - not a gene file after all
            return None
        tr.path = path                    # results beside the file itself
        tr.editable = False
        got = cache[str(path)] = (stamp, tr)
    return got[1]


def target(editor):
    """The gene track BUSCO works on: the one chosen in the window, else the one
    being edited."""
    want = editor.__dict__.get(TARGET_KEY)
    edit = editor.track()
    if not want and edit is None:              # nothing edited: the first gene track
        got = gene_tracks(editor)
        want = str(got[0].path) if got else None
    if not want or (edit is not None and str(edit.path) == want):
        return edit
    if not any(str(getattr(x, "path", "")) == want
               for x in getattr(editor.canvas, "tracks", ())):
        editor.__dict__.pop(TARGET_KEY, None)          # closed since
        return edit
    return view_track(editor, Path(want)) or edit


def id_matches(t, table) -> int:
    """How many of a protein / transcriptome run's sequences are transcripts or
    genes of track ``t``."""
    ids = {r.seq for r in table.rows if r.status != "M" and r.seq}
    return sum(1 for x in ids if busco._model_named(t.doc, x) is not None)


def choose_track(parent, question: str, info: str, items: list[str],
                 start: int = 0) -> int | None:
    """A list of gene tracks to pick one from (the whole names, never cut short);
    the index chosen, or None."""
    from PySide6.QtGui import QFontMetrics

    from editbrowser.widgets import dialogs

    d = dialogs.Dialog(parent, "Which gene track?", width=0)
    d.text(question)
    if info:
        d.hint(info)
    lst = QListWidget(d)
    lst.addItems(items)
    lst.setCurrentRow(max(0, min(start, len(items) - 1)))
    fm = QFontMetrics(lst.font())
    wide = max([fm.horizontalAdvance(x) for x in items] + [360]) + 48
    lst.setMinimumWidth(min(wide, 1100))
    lst.setFixedHeight(min(10, max(2, len(items))) * (fm.lineSpacing() + 10) + 8)
    lst.itemDoubleClicked.connect(lambda _it: d.accept())
    d.body.addWidget(lst)
    d.button("Cancel", d.reject)
    d.button("OK", d.accept, default=True)
    d.resize(min(wide + 60, 1160), d.sizeHint().height())
    if d.exec() != QDialog.DialogCode.Accepted or lst.currentRow() < 0:
        return None
    return lst.currentRow()


GENE_FILES = ("Gene models (*.gff *.gff3 *.gtf *.gff.gz *.gff3.gz *.gtf.gz *.bed "
              "*.bed.gz);;All files (*)")


def offer_gene_file(editor, then=None) -> bool:
    """No gene track is open (qian 2026-12-11: the BUSCO buttons did nothing then):
    say so, offer to add a GFF3 / GTF file, load it and, once it is open, go on with
    ``then``. Returns True when a file is being added."""
    parent = editor.owner
    if getattr(editor, "_quiet", False):
        return False
    box = QMessageBox(parent)
    box.setWindowTitle(TITLE)
    box.setIcon(QMessageBox.Icon.Information)
    box.setText("No gene track is open")
    box.setInformativeText("BUSCO works on gene models. Add a GFF3 or GTF file with "
                           "gene models (exons or CDS) to continue.")
    add = box.addButton("Add a gene file…", QMessageBox.ButtonRole.AcceptRole)
    box.addButton("Cancel", QMessageBox.ButtonRole.RejectRole)
    box.setDefaultButton(add)
    box.exec()
    if box.clickedButton() is not add:
        return False
    path = _pick_gene_file(editor, "Add a gene file", _genome_folder(editor))
    if path is None:
        return False
    if then is not None:
        _when_open(editor, path, then)
    return True


def _pick_gene_file(editor, title: str, start: str = "") -> Path | None:
    """Choose a GFF3 / GTF / BED with gene models and open it as a track."""
    from editbrowser.backends import gene_models as gm

    parent = editor.owner
    name, _f = QFileDialog.getOpenFileName(parent, title, start, GENE_FILES)
    if not name:
        return None
    path = Path(name)
    if not (gm.has_gene_models(path) or bed_has_models(path)):
        QMessageBox.warning(parent, TITLE, f"{path.name} has no gene models (no exon or "
                            "CDS lines). Choose a GFF3, GTF or BED file with gene "
                            "models.")
        return None
    editor.__dict__.get("_busco_has_models", {}).pop(str(path), None)
    if not any(str(getattr(x, "path", "")) == str(path)
               for x in getattr(editor.canvas, "tracks", ())):
        editor.owner._load_tracks([path])
    return path


def _when_open(editor, path: Path, then, tries: int = 600) -> None:
    """Call ``then`` once the track of ``path`` is open (tracks load off the UI
    thread); gives up quietly after about two minutes (the loader shows errors)."""
    want = str(path)
    if any(str(getattr(x, "path", "")) == want for x in gene_tracks(editor)):
        editor.__dict__[TARGET_KEY] = want
        then()
        return
    if tries > 0:
        QTimer.singleShot(200, lambda: _when_open(editor, path, then, tries - 1))


def ask_run(editor) -> Path | None:
    """Run protein mode: ask the gene track and the lineage together; sets the track
    BUSCO works on and returns the lineage folder (None: cancelled)."""
    tracks = gene_tracks(editor)
    if not tracks:
        QMessageBox.information(editor.owner, TITLE, "Open a gene track (GFF3 or "
                                "GTF with gene models) first.")
        return None
    rows = [(x if x is editor.track() else view_track(editor, Path(x.path)), x)
            for x in tracks]
    rows = [r for r in rows if r[0] is not None]
    if not rows:
        return None
    here = target(editor)
    start = next((i for i, (tt, _x) in enumerate(rows)
                  if here is not None and str(tt.path) == str(here.path)), 0)
    got = choose_run(editor.owner, [track_label(editor, x) for _t, x in rows], start)
    if got is None:
        return None
    k, lin = got
    editor.__dict__[TARGET_KEY] = str(rows[k][0].path)
    return lin


def ask_track(editor, question: str, info: str = "", table=None):
    """Ask which gene track (qian 2026-11-30: every time, even with one track):
    for a protein / transcriptome run each says how many of its IDs match, the best
    first. Sets it as the track BUSCO works on and returns it (None: cancelled)."""
    tracks = gene_tracks(editor)
    if not tracks:
        QMessageBox.information(editor.owner, TITLE, "Open a gene track (GFF3 or "
                                "GTF with gene models) first.")
        return None
    rows = []
    for x in tracks:
        tt = x if x is editor.track() else view_track(editor, Path(x.path))
        if tt is not None:
            rows.append([0, tt, x])
    if not rows:
        return None
    if table is not None:
        n = len({r.seq for r in table.rows if r.status != "M" and r.seq})
        kind = "proteins" if not table.genome_mode else "transcripts"
        for row in rows:
            row[0] = id_matches(row[1], table)
        rows.sort(key=lambda v: -v[0])
        items = [f"{track_label(editor, x)}: {k:,} of {n:,} {kind} match"
                 for k, _t, x in rows]
        start = 0
    else:
        items = [track_label(editor, x) for _k, _t, x in rows]
        here = target(editor)
        start = next((i for i, v in enumerate(rows)
                      if here is not None and str(v[1].path) == str(here.path)), 0)
    if getattr(editor, "_quiet", False):
        k = start
    else:
        k = choose_track(editor.owner, question, info, items, start)
        if k is None:
            return None
    tt = rows[k][1]
    editor.__dict__[TARGET_KEY] = str(tt.path)
    return tt


def is_view(editor, t) -> bool:
    """A track that is not being edited (no ✕ marks, its result not drawn)."""
    return t is not None and t is not editor.track()


def _forget(editor) -> None:
    for k in ("_busco_live", "_busco_live_view"):
        editor.__dict__.pop(k, None)


def check_busco(editor, path=None, wait: bool = False):
    """Run BUSCO for the editor's track. ``path``: the lineage (else asked for);
    ``wait``: no progress window and no BUSCO window (tests). Returns the results
    file, or None."""
    t = target(editor)
    if t is None:
        return None
    parent = editor.owner
    quiet = getattr(editor, "_quiet", False)
    if not busco.available() and (quiet or not install_pyhmmer(parent)):
        return None
    lin_path = Path(path) if path is not None else pick_lineage(parent)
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
        if all(v == "M" for v in res.status.values()):
            # never a 100% Missing result that looks real (qian 2026-11-30)
            QMessageBox.warning(
                parent, TITLE, f"None of the {len(prots):,} proteins matched a BUSCO "
                f"gene of {lin.name}, so nothing was saved.\n\nCheck that the gene "
                "track belongs to this genome FASTA and that the lineage fits the "
                "species.")
            return None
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
    if not is_view(editor, t):                 # a track not edited: listed only
        _open_or_reread(editor, out)
    editor.__dict__["_busco_opening"] = str(out)
    editor.__dict__["_busco_choice"] = str(out)
    _forget(editor)
    editor._busco_result = res
    editor.recheck()
    return out


BUSCO_EXE_KEY = "busco/exe"
def find_busco_exe() -> Path | None:
    """BUSCO installed on this computer: the one used last, on PATH, or in a conda
    environment (miniconda / miniforge / mambaforge / anaconda, any env)."""
    import shutil

    kept = str(QSettings().value(BUSCO_EXE_KEY, "") or "")
    if kept and Path(kept).is_file():
        return Path(kept)
    on_path = shutil.which("busco")
    if on_path:
        return Path(on_path)
    home = Path.home()
    for base in sorted(home.glob("*conda*")) + sorted(home.glob("mamba*")) + \
            sorted(home.glob("miniforge*")) + [Path("/opt/homebrew/Caskroom"),
                                               Path("/opt/conda")]:
        for exe in sorted(base.glob("envs/*/bin/busco")) + [base / "bin" / "busco"]:
            if exe.is_file():
                return exe
    return None


def import_run(editor, path=None, lineage_path=None, ran_here: bool = False):
    """A BUSCO run's own output (full_table.tsv, genome or protein mode) as this
    track's BUSCO results: the BUSCO window, the checks and a track show its calls on
    the gene models; in genome mode the BUSCO genes it found where no model is are
    the "No gene here yet" rows. Returns the results file, or None."""
    t = target(editor)
    parent = editor.owner
    if path is None:
        start = Path(t.path).parent if t is not None else _genome_folder(editor)
        name, _f = QFileDialog.getOpenFileName(
            parent, "A BUSCO run: its full_table.tsv (in run_<lineage>/)",
            str(start), "BUSCO full table (full_table*.tsv);;All files (*)")
        if not name:
            return None
        path = name
    table_path = busco.find_full_table(path)
    if table_path is None:
        QMessageBox.warning(parent, TITLE, "No full_table.tsv there. Choose the "
                            "full_table.tsv in the run_<lineage> folder BUSCO made.")
        return None
    try:
        table = busco.read_full_table(table_path)
    except OSError as exc:
        QMessageBox.warning(parent, TITLE, f"Could not read it.\n\n{exc}")
        return None
    if not table.rows:
        QMessageBox.warning(parent, TITLE, "That file has no BUSCO rows.")
        return None
    if t is None:                      # no gene track open (qian 2026-12-11)
        return _import_without_models(editor, table, table_path)
    # the gene track it is for, chosen every time (qian 2026-11-30); protein and
    # transcriptome runs have no genome places: their IDs are matched with the
    # chosen track's transcripts, and the list says how many match
    by_id = not table.genome_mode or busco.run_mode(table, t.doc) == "transcriptome"
    if by_id:
        kind = "proteins" if not table.genome_mode else "transcripts"
        t = ask_track(editor, f"Which annotation (GFF, GTF or BED track) did these "
                      f"{kind} come from?",
                      f"A {'protein' if kind == 'proteins' else 'transcriptome'} mode "
                      "run has no genome positions: each BUSCO gene is put on the "
                      "transcript or gene with the same ID in the track you choose.",
                      table)
    else:                              # genome mode: straight onto the track edited
        edit = editor.track()
        if edit is not None:
            t = edit
            editor.__dict__.pop(TARGET_KEY, None)
    if t is None:
        return None
    kept = str(QSettings().value(LINEAGE_KEY, "") or "")
    lin_path = Path(lineage_path) if lineage_path else busco.lineage_for_table(
        table, [kept, str(Path(kept).parent) if kept else "", str(Path(t.path).parent),
                str(Path.home() / "busco_downloads")])
    if lin_path is None:
        QMessageBox.information(parent, TITLE, f"Now choose the lineage folder the run "
                                f"used ({table.lineage or 'for example fungi_odb10'}): "
                                "its names, sizes and cutoffs are needed, and an edited "
                                "gene is searched with it again.")
        lin_path = pick_lineage(parent)
        if lin_path is None:
            return None
    try:
        lin = busco.read_lineage(lin_path)
        lines, miss, counts = busco.import_table(t.doc, table, lin)
    except Exception as exc:                         # noqa: BLE001 - say what failed
        QMessageBox.warning(parent, TITLE, f"Could not read the run.\n\n{exc}")
        return None
    # a genome check is kept apart from a check of the models (qian 2026-11-30)
    tag = busco.result_name(lin.name, counts.get("mode") == "genome")
    out = out_path(t.path, tag)
    mpath = out_path(t.path, tag, busco.MISSING_SUFFIX)
    if ran_here:
        lines = lines[:1] + [busco.RAN_HERE] + lines[1:]
    try:
        out.write_text("\n".join(lines) + "\n")
        if counts["no_model"]:
            mpath.write_text("\n".join(miss) + "\n")
        elif mpath.exists():
            mpath.unlink()
    except OSError as exc:
        QMessageBox.warning(parent, TITLE, f"Could not save it.\n\n{exc}")
        return None
    if not is_view(editor, t):
        _open_or_reread(editor, out)
        if counts["no_model"]:
            _open_or_reread(editor, mpath)
    editor.__dict__["_busco_opening"] = str(out)
    editor.__dict__["_busco_choice"] = str(out)
    _forget(editor)
    editor.recheck()
    editor._busco_import = counts
    if counts["unmatched"] and counts.get("mode") == "transcriptome" and \
            not getattr(editor, "_quiet", False):
        QMessageBox.information(
            parent, TITLE, f"{counts['unmatched']:,} transcript(s) in the run have an "
            "ID that is not a transcript of this track; they are left out.\n\nA "
            "transcriptome run opens on the gene models when BUSCO ran on this "
            "track's own transcripts (same IDs). Transcripts assembled on their own "
            "(for example with Trinity) have no place on the genome.")
    elif counts["unmatched"] and not getattr(editor, "_quiet", False):
        QMessageBox.information(
            parent, TITLE, f"{counts['unmatched']:,} protein(s) in the run have an ID "
            "that is not a transcript or gene of this track; they are left out. Run "
            "BUSCO on the proteins exported from this track (Curation › Export › "
            "Export proteins…) so the IDs match.")
    return out


def _genome_folder(editor) -> str:
    try:
        ref = editor.owner._reference_fasta()
    except Exception:                                 # noqa: BLE001 - no genome yet
        ref = None
    return str(Path(ref).parent) if ref else ""


def _import_without_models(editor, table, table_path: Path):
    """A BUSCO run opened while no gene track is open. Genome mode: its BUSCO genes
    open as a track at their places, saved beside the genome. Protein or
    transcriptome mode: the run has no genome places, so ask for the annotation the
    sequences came from, open it and go on. Returns the track file, or None."""
    parent = editor.owner
    names = list((getattr(parent, "_fai", {}) or {}).keys())
    mode = busco.run_mode_on_genome(table, names) if table.genome_mode else "protein"
    if mode != "genome":
        kind = "proteins" if mode == "protein" else "transcripts"
        box = QMessageBox(parent)
        box.setWindowTitle(TITLE)
        box.setIcon(QMessageBox.Icon.Information)
        box.setText(f"Choose the annotation these {kind} came from")
        box.setInformativeText(
            f"This is a {mode} mode run, so it has no genome positions. Each BUSCO "
            f"gene is put on the transcript or gene with the same ID in the "
            "annotation (GFF3, GTF or BED) the sequences came from.")
        pick = box.addButton("Choose annotation…", QMessageBox.ButtonRole.AcceptRole)
        box.addButton("Cancel", QMessageBox.ButtonRole.RejectRole)
        box.setDefaultButton(pick)
        if getattr(editor, "_quiet", False):
            return None
        box.exec()
        if box.clickedButton() is not pick:
            return None
        got = _pick_gene_file(editor, "The annotation the "
                              f"{kind} came from", str(table_path.parent))
        if got is not None:
            _when_open(editor, got, lambda: import_run(editor, table_path))
        return None
    ref = parent._reference_fasta() if hasattr(parent, "_reference_fasta") else None
    lin_name = table.lineage or "busco"
    base = Path(ref) if ref else table_path
    out = base.with_name(f"{base.name}.{busco.result_name(lin_name, True)}"
                         f"{busco.BUSCO_SUFFIX}")
    lines, c = busco.genome_run_lines(table, lin_name)
    try:
        out.write_text("\n".join(lines) + "\n")
    except OSError:
        out = table_path.with_name(f"{lin_name}.genome{busco.BUSCO_SUFFIX}")
        try:
            out.write_text("\n".join(lines) + "\n")
        except OSError as exc:
            QMessageBox.warning(parent, TITLE, f"Could not save it.\n\n{exc}")
            return None
    _open_or_reread(editor, out)
    editor.__dict__[RUN_ALONE_KEY] = (str(out), c)
    if not getattr(editor, "_quiet", False):
        n = max(1, c["n"])
        pc = lambda k: f"{100.0 * k / n:.1f}%"         # noqa: E731
        QMessageBox.information(
            parent, TITLE,
            f"The BUSCO genes of this run are open as a track ({out.name}).\n\n"
            f"Complete {pc(c['S'] + c['D'])} (single {c['S']:,}, duplicated "
            f"{c['D']:,}), fragmented {c['F']:,}, missing {c['M']:,} of "
            f"{c['n']:,} BUSCO genes.\n\nTo see them on gene models and check "
            "your edits against them, open the gene models (GFF3 or GTF) and open "
            "this run again.")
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
    from editbrowser.widgets.web_open import whole_genome_ready

    if not whole_genome_ready(parent, editor.owner._reference_fasta()):  # web genome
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
    _forget(editor)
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
    got = all_results(t)
    chosen = editor.__dict__.get("_busco_choice")
    if chosen and Path(chosen) in got:
        path = Path(chosen)                      # the one picked in the window
    else:
        x = busco_track(editor)
        if x is not None and Path(x.path) in got:
            return Path(x.path)
        if not got:
            return None
        path = got[0]
    if is_view(editor, t) or any(str(getattr(x, "path", "")) == str(path)
                                 for x in getattr(editor.canvas, "tracks", ())):
        return path
    if editor.__dict__.get("_busco_opening") != str(path):
        editor.__dict__["_busco_opening"] = str(path)      # ask to open it once
        try:
            editor.owner._load_tracks([path])
        except Exception:                      # noqa: BLE001 - the list works without
            pass
    return path


def all_results(t) -> list[Path]:
    """Every BUSCO result of track ``t`` (models and genome checks), newest first."""
    import re

    stem = out_path(t.path, "*").name           # <annotation>.*.busco.gff3
    head = stem.split("*")[0]
    # <lineage> or <lineage>.genome, never x.curated.<lineage> of another file
    mine = re.compile(r"[^.]+(\.genome)?" + re.escape(busco.BUSCO_SUFFIX) + "$")
    try:
        got = [p for p in Path(t.path).parent.glob(stem)
               if mine.fullmatch(p.name[len(head):])]
        return sorted(got, key=lambda p: p.stat().st_mtime, reverse=True)
    except OSError:
        return []


def result_label(path: Path) -> str:
    """A result in the Result list: what was checked, and the day."""
    import datetime as _dt

    try:
        saved = busco.read_saved(path)
        d = _dt.datetime.fromtimestamp(path.stat().st_mtime)
        day = f"{d.day} {d:%b %H:%M}"
    except (OSError, ValueError):
        return path.name
    return f"{saved.label()}, {day}"


def live_for(editor, refresh: bool = False, t=None):
    """The BUSCO calls of track ``t`` (else the one being edited) as the models are
    now (None without BUSCO results), worked out again when the results or the
    models changed."""
    t = t or editor.track()
    slot = "_busco_live_view" if is_view(editor, t) else "_busco_live"
    path = results_file(editor, t) if t is not None else None
    if path is None:
        return None
    try:
        stamp = (str(path), path.stat().st_mtime_ns)
    except OSError:
        return None
    live = editor.__dict__.get(slot)
    if live is None or live._stamp != stamp:
        try:
            live = busco.Live(busco.read_saved(path))
        except OSError:
            return None
        live._stamp = stamp
        live._key = None
        editor.__dict__[slot] = live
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
        from editbrowser.widgets import dialogs

        # a window of its own, not owned by the browser window: macOS keeps an owned
        # window above its owner (qian 2026-11-30: not always in front)
        super().__init__(None, Qt.WindowType.Window)
        self.editor = editor
        try:
            editor.owner.destroyed.connect(self.close)
        except (AttributeError, RuntimeError, TypeError):
            pass
        self.setWindowTitle(TITLE)
        # tall enough for the start page's whole text; never taller than the screen
        scr = self.screen().availableGeometry() if self.screen() is not None else None
        self.resize(920, min(720, scr.height() - 60) if scr is not None else 720)  # fitted below
        # the app's dialog look, as Dot plot (qian 2026-11-30): title band, hairline,
        # body, hairline, footer
        lay, foot, self.c = dialogs.frame(self, TITLE)
        lay.setSpacing(8)
        self.title = next(x for x in self.findChildren(QLabel)
                          if x.objectName() == "dialogTitle")
        # what this result checked: the genome or the gene models, and how; a list
        # when the track has more than one result (qian 2026-11-30)
        self.result_row = QWidget(self)
        rr = QHBoxLayout(self.result_row)
        rr.setContentsMargins(0, 0, 0, 0)
        rr.setSpacing(6)
        self.result_row.setStyleSheet(rs.RAIL_QSS)
        self.source_lbl = QLabel("", self.result_row)
        sf = self.source_lbl.font()
        sf.setBold(True)
        self.source_lbl.setFont(sf)
        rr.addWidget(self.source_lbl)
        self.result_box = rs.combo(self.result_row)
        self.result_box.setToolTip("This track's BUSCO results: pick the one to show")
        self.result_box.activated.connect(self._pick_result)
        rr.addWidget(self.result_box, 1)
        # the result as a track, and deleting a result (qian 2026-11-30)
        self.track_btn = dialogs.footer_button("Show as track", self, self.c)
        self.track_btn.setToolTip("Draw this result's BUSCO genes as a track, or take "
                                  "the track away (the result stays)")
        self.track_btn.clicked.connect(self._toggle_track)
        rr.addWidget(self.track_btn)
        self.remove_btn = dialogs.footer_button("Remove…", self, self.c)
        self.remove_btn.setToolTip("Delete this result and its track")
        self.remove_btn.clicked.connect(self._remove_result)
        rr.addWidget(self.remove_btn)
        lay.addWidget(self.result_row)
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
        # wide enough for the whole names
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
        sl.setContentsMargins(0, 8, 0, 16)
        sl.setSpacing(8)
        self.start_text = QLabel("", self.start)
        self.start_text.setWordWrap(True)
        self.start_text.setAlignment(Qt.AlignmentFlag.AlignLeft)   # qian 2026-11-30
        self.start_text.setFont(dialogs.px_font(self, 15, QFont.Weight.DemiBold))
        sl.addWidget(self.start_text)
        self.start_hint = QLabel("", self.start)
        self.start_hint.setWordWrap(True)
        self.start_hint.setAlignment(Qt.AlignmentFlag.AlignLeft)
        self.start_hint.setStyleSheet(f"color: {rs.muted(self)};")
        sl.addWidget(self.start_hint)
        # two cards side by side (qian 2026-11-30): what it is, then numbered steps
        cards = QHBoxLayout()
        cards.setSpacing(14)
        dark = self.palette().windowText().color().name()
        muted = rs.muted(self)

        def card(title: str, summary: str, steps, button: str, slot):
            box = QFrame(self.start)
            box.setObjectName("buscoCard")
            box.setStyleSheet("QFrame#buscoCard { border: 1px solid palette(midlight); "
                              "border-radius: 8px; background: palette(base); }")
            v = QVBoxLayout(box)
            v.setContentsMargins(16, 14, 16, 14)
            v.setSpacing(8)
            t = QLabel(title, box)
            t.setFont(dialogs.px_font(self, 15, QFont.Weight.DemiBold))
            v.addWidget(t)
            sm = QLabel(summary, box)
            sm.setWordWrap(True)
            sm.setStyleSheet(f"color: {dark};")
            v.addWidget(sm)
            rows = "".join(
                f"<tr><td style='padding: 0 8px 7px 0; color: {dark}; "
                f"font-weight: 600;'>{k}</td><td style='padding: 0 0 7px 0;'>{x}</td></tr>"
                for k, x in enumerate(steps, 1))
            body = QLabel(f"<table cellspacing='0' style='color: {muted};'>{rows}</table>",
                          box)
            body.setTextFormat(Qt.TextFormat.RichText)
            body.setWordWrap(True)
            body.setOpenExternalLinks(True)
            body.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
            v.addWidget(body)
            v.addStretch(1)
            b = dialogs.footer_button(button, box, self.c)
            b.setMinimumWidth(190)
            b.clicked.connect(slot)
            v.addWidget(b, 0, Qt.AlignmentFlag.AlignLeft)
            cards.addWidget(box, 1)
            return b

        self.open_btn = card(
            "Open a BUSCO run",
            "Show the result of a BUSCO run you made yourself.",
            [f"Run BUSCO on your genome, proteins or transcripts (see <a href='{URL}'>"
             "busco.ezlab.org</a>).",
             "Choose its full_table.tsv, in the run_&lt;lineage&gt; folder.",
             "Genome mode opens directly: each BUSCO gene is put on the gene model "
             "where BUSCO found it.",
             "Protein or transcriptome mode: choose the annotation the sequences came "
             "from (GFF, GTF or BED). BUSCO genes are matched to its transcripts or "
             "genes by ID; endings such as .p1, .1 or -RA are recognised, and IDs not "
             "found are counted and left out.",
             "Each BUSCO gene is listed as complete, duplicated, fragmented or missing; "
             "click a row to go to the gene."],
            "Open a BUSCO run…", self.open_run)
        self.start_btn = card(
            "Run protein mode",
            "BUSCO's protein mode, run here on a gene track. BUSCO itself is not needed.",
            ["Choose the gene track, then a BUSCO lineage (or download one).",
             "The proteins are made from the CDS: for each transcript, its CDS parts are "
             "cut from the genome FASTA, joined in order (reverse complemented on the "
             "minus strand), started at the CDS phase and translated with the standard "
             "genetic code.",
             "The proteins are searched with the lineage's HMMs, with BUSCO's score "
             "cutoffs and its rules for duplicated and fragmented genes. A gene counts "
             "once, by its best transcript. It takes a few minutes.",
             "The result is the same kind as BUSCO's protein mode. On a fungal test "
             "genome it matched BUSCO 6.1 gene for gene; on other data a few genes can "
             "differ."],
            "Run protein mode…", self.run_again)
        sl.addLayout(cards)
        sl.addStretch(1)
        from PySide6.QtWidgets import QScrollArea

        self.start_scroll = QScrollArea(self)
        self.start_scroll.setWidgetResizable(True)
        self.start_scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.start_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.start_scroll.setStyleSheet("QScrollArea, QScrollArea > QWidget > QWidget "
                                        "{ background: transparent; }")
        self.start_scroll.setWidget(self.start)
        lay.addWidget(self.start_scroll, 1)
        self.empty = QLabel("", self)
        self.empty.setWordWrap(True)
        lay.addWidget(self.empty)
        self.run_btn = dialogs.footer_button("Run protein mode…", self, self.c)
        self.run_btn.clicked.connect(self.run_again)
        self.run_btn.setToolTip("BUSCO's protein mode here: the proteins of a gene "
                                "track (its CDS translated) searched with a BUSCO "
                                "lineage")
        self.open_run_btn = dialogs.footer_button("Open another BUSCO run…", self, self.c)
        self.open_run_btn.setToolTip("Use the output of BUSCO itself (full_table.tsv, "
                                     "genome or protein mode) for this gene track")
        self.open_run_btn.clicked.connect(self.open_run)
        foot.addWidget(self.open_run_btn)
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
        t = self._t()
        live = live_for(self.editor, t=t) if t is not None else None
        key = (id(live), getattr(live, "_key", None)) if live is not None else None
        if not force and key == self._key and live is not None:
            return
        self._key = key
        self.live = live
        self.find_btn.setEnabled(live is not None and live.counts().get("M", 0) > 0)
        self._set_started(live is not None)
        if live is None:
            self.title.setText(TITLE)
            self.summary.setText("")
            if t is None:
                alone = self.editor.__dict__.get(RUN_ALONE_KEY)
                if alone and Path(alone[0]).exists():
                    c, n = alone[1], max(1, alone[1]["n"])
                    self.start_text.setText(
                        f"BUSCO run open as a track: complete "
                        f"{100.0 * (c['S'] + c['D']) / n:.1f}%, missing {c['M']:,} of "
                        f"{c['n']:,}")
                    self.start_hint.setText("Open the gene models (GFF3 or GTF) and "
                                            "open the run again to see it on them.")
                else:
                    self.start_text.setText("No gene track open")
                    self.start_hint.setText("A genome mode BUSCO run opens without "
                                            "one. Run protein mode needs gene models "
                                            "and asks for a GFF3 or GTF file.")
            else:
                self.start_text.setText("No BUSCO result yet for this gene track")
                self.start_hint.setText("Open a run of BUSCO you made, or run "
                                        "protein mode here.")
            # never dead (qian 2026-12-11): with no gene track they offer to add one
            self.start_btn.setEnabled(True)
            self.open_btn.setEnabled(True)
            self.result_row.hide()
            self.bar.counts = {}
            self.bar.update()
            self.rows = []
            self.fill()
            return
        self.run_btn.setEnabled(True)
        self._fill_results(t, live)
        lin = live.lin
        self.title.setText(f"BUSCO ({lin.name})" if lin else TITLE)
        c = live.counts()
        n = max(1, len(live.rows))
        pc = lambda k: f"{100.0 * k / n:.1f}%"         # noqa: E731
        comp = c["S"] + c["D"] + c["L"]
        parts = [f"Complete {pc(comp)} ({comp:,})",
                 f"duplicated {c['D']:,}", f"too long {c['L']:,}",
                 f"fragmented {c['F']:,}", f"missing {c['M']:,}"]
        when = live.saved.summary.split(": ", 1)[-1] if live.saved.summary else ""
        src = getattr(live.saved, "source", "")
        self.summary.setText(", ".join(parts) + f" of {len(live.rows):,} BUSCO genes, as "
                             "the gene models are now" + (f" (when run: {when})" if when
                                                          else "") + "."
                             + (f" BUSCO's table: {src.split(', ', 1)[-1]}." if src
                                else ""))
        # a genome check finds the BUSCO genes with no model itself; a track not
        # being edited gets no ✕ marks, so no search for them either
        self.find_btn.setVisible(not live.saved.genome and not is_view(self.editor, t))
        self.bar.counts = c
        self.bar.update()
        self.cands = {}
        self.searched = False
        rp = str(live.saved.path)
        cpath = Path(rp[: -len(busco.BUSCO_SUFFIX)] + busco.MISSING_SUFFIX) \
            if rp.endswith(busco.BUSCO_SUFFIX) else None
        if cpath is not None and cpath.exists():
            self.cands = busco.read_candidates(cpath)
            self.searched = True
        # the other kind of check for the same lineage (genome / gene models), to
        # say where they disagree (qian 2026-11-30: a BUSCO on a model that the
        # genome check put elsewhere)
        self.other, self.other_cands = None, {}
        if lin is not None and t is not None:
            op = out_path(t.path, busco.result_name(lin.name, not live.saved.genome))
            if op.exists():
                try:
                    self.other = busco.read_saved(op)
                except OSError:
                    self.other = None
                oc = Path(str(op)[: -len(busco.BUSCO_SUFFIX)] + busco.MISSING_SUFFIX)
                if self.other is not None and oc.exists():
                    self.other_cands = busco.read_candidates(oc)
        self.rows = live.rows
        self.fill()

    def _fill_results(self, t, live) -> None:
        """The source line, and the list of this track's results when there are
        several (models and genome checks, other lineages)."""
        self.result_row.show()
        here = live.saved.path
        # every gene track's results (qian 2026-11-30: no track list; a result
        # says which track it is for)
        got, of, owner = [], {}, {}
        for x in gene_tracks(self.editor):
            for p in all_results(x):
                if p not in got:
                    got.append(p)
                    of[str(p)] = track_label(self.editor, x)
                    owner[str(p)] = str(x.path)
        if t is not None and here not in got:
            got.insert(0, here)
            of[str(here)] = track_label(self.editor, t)
            owner[str(here)] = str(t.path)
        self._result_owner = owner
        self.track_btn.setText("Hide track" if self._result_track(here) is not None
                               else "Show as track")
        self.track_btn.setVisible(not is_view(self.editor, t))
        if len(got) <= 1:
            self.source_lbl.show()
            name = of.get(str(here), "")
            self.source_lbl.setText((f"{name}: " if name else "") + live.saved.label())
            self.result_box.hide()
            return
        self.source_lbl.setText("Result:")
        self.source_lbl.show()
        self.result_box.blockSignals(True)
        self.result_box.clear()
        for p in got:
            name = of.get(str(p), "")
            self.result_box.addItem((f"{name}: " if name else "") + result_label(p),
                                    str(p))
            if p == here:
                self.result_box.setCurrentIndex(self.result_box.count() - 1)
        self.result_box.blockSignals(False)
        self.result_box.show()

    def _result_track(self, path) -> int | None:
        """The index of the track drawing result ``path``, or None."""
        for i, x in enumerate(getattr(self.editor.canvas, "tracks", ())):
            if str(getattr(x, "path", "")) == str(path):
                return i
        return None

    def _toggle_track(self) -> None:
        if self.live is None:
            return
        path = self.live.saved.path
        i = self._result_track(path)
        if i is not None:
            self.editor.owner._remove_tracks([i])
        else:
            self.editor.__dict__["_busco_opening"] = str(path)
            self.editor.owner._load_tracks([path])
        self.update_now(True)

    def _remove_result(self, ask: bool = True) -> None:
        if self.live is None:
            return
        path = Path(self.live.saved.path)
        if ask and QMessageBox.question(
                self, TITLE, f"Delete this result?\n\n{self.live.saved.label()}\n"
                f"({path.name})\n\nIts track goes too. This can't be undone; run the "
                "check again to get it back.") != QMessageBox.StandardButton.Yes:
            return
        miss = Path(str(path)[: -len(busco.BUSCO_SUFFIX)] + busco.MISSING_SUFFIX)
        drop = [i for i, x in enumerate(getattr(self.editor.canvas, "tracks", ()))
                if str(getattr(x, "path", "")) in (str(path), str(miss))]
        if drop:
            self.editor.owner._remove_tracks(drop)
        for f in (path, miss):
            try:
                if f.exists():
                    f.unlink()
            except OSError as exc:
                QMessageBox.warning(self, TITLE, f"Could not delete {f.name}.\n\n{exc}")
                return
        for k in ("_busco_choice", "_busco_opening"):
            self.editor.__dict__.pop(k, None)
        _forget(self.editor)
        self.update_now(True)
        self.editor.recheck()

    def _pick_result(self, i: int) -> None:
        path = self.result_box.itemData(i)
        if path:
            track = getattr(self, "_result_owner", {}).get(path)
            if track:                      # the gene track the result is for
                self.editor.__dict__[TARGET_KEY] = track
            self.editor.__dict__["_busco_choice"] = path
            _forget(self.editor)
            self.update_now(True)
            self.editor.recheck()

    def _set_started(self, on: bool) -> None:
        """The list after a run; the message and the big button before one."""
        for w in (self.summary, self.filters, self.table, self.empty, self.bar, self.run_btn,
                  self.find_btn, self.open_run_btn):
            w.setVisible(on)
        self.start.setVisible(not on)
        self.start_scroll.setVisible(not on)
        self._fit_height(on)

    def _fit_height(self, started: bool) -> None:
        """As tall as the start page needs (it scrolls on a small screen); at least
        720 px for the list after a run."""
        scr = self.screen().availableGeometry() if self.screen() is not None else None
        cap = scr.height() - 60 if scr is not None else 900
        if started:
            if self.height() < 600:
                self.resize(self.width(), min(720, cap))
            return
        outer = self.layout()
        self.start_scroll.hide()             # the frame alone: title, lines, footer
        outer.invalidate()
        outer.activate()
        rest = outer.totalSizeHint().height()
        self.start_scroll.show()
        lay = self.start.layout()
        lay.invalidate()
        lay.activate()
        m = outer.contentsMargins()
        w = max(400, self.width() - m.left() - m.right() - 44)
        need = lay.totalHeightForWidth(w) if lay.hasHeightForWidth() \
            else lay.totalSizeHint().height()
        self.resize(self.width(), min(cap, rest + need + 32))

    def _t(self):
        """The gene track shown: the one chosen above, else the one being edited."""
        return target(self.editor)

    def _gene_name(self, gid: str) -> str:
        t = self._t()
        g = t.doc.genes.get(gid) if t is not None else None
        return (getattr(g, "name", None) or gid) if g is not None else gid

    def _copy_names(self, gids) -> list[str]:
        """The genes' names; a name two of them share gets the ID too."""
        names = [self._gene_name(g) for g in gids]
        return [f"{n} ({g})" if names.count(n) > 1 and n != g else n
                for n, g in zip(names, gids)]

    def _place(self, gid: str) -> str:
        t = self._t()
        g = t.doc.genes.get(gid) if t is not None else None
        if g is None:
            return ""
        return f"{g.seqid}:{g.start + 1:,}"

    def _note(self, r) -> str:
        bits = []
        if r.status == "D" and len(r.genes) > 1:
            own = self._gene_name(r.genes[0])
            # the ID too when the other copy has the same name (qian 2026-11-30)
            bits.append("Also in " + ", ".join(
                (f"{n} ({g})" if n == own and n != g else n)
                for g in r.genes[1:4] for n in [self._gene_name(g)]))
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
        other = self._other_note(r)
        if other:
            bits.append(other)
        was = busco.ROW_NAMES.get(r.was, "")
        if was and r.was != r.status and not (r.was == "S" and r.status == "L"):
            bits.append(f"Was {was.lower()}")
        return "; ".join(bits)

    def _other_note(self, r) -> str:
        """Where the other check (genome or gene models) puts this BUSCO, when it is
        not on the same gene."""
        o = getattr(self, "other", None)
        if o is None or r.busco not in o.status:
            return ""
        word = "Genome check" if o.genome else "Gene model check"
        theirs = [g for g in o.genes.get(r.busco, []) if g]
        mine = set(r.genes)
        if theirs and set(theirs) & mine:
            return ""
        if theirs:
            return f"{word}: on {', '.join(self._gene_name(g) for g in theirs[:3])}"
        cand = self.other_cands.get(r.busco)
        if cand:
            return f"{word}: at {cand[0]}:{cand[1] + 1:,} (no gene model there)"
        if mine and o.status.get(r.busco) == "M":
            return f"{word}: missing"
        return ""

    def fill(self) -> None:
        key = self.show_box.currentData() or "SDLFM"
        q = self.search.text().strip().lower()
        shown = []
        for r in self.rows:
            if r.status not in key:
                continue
            names = self._copy_names(r.genes)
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
            copies = ""
            if r.status == "D" and len(r.genes) > 1:
                copies = ("\n\nCopies (click the row again for the next one; "
                          "right-click to choose):\n" + "\n".join(
                              f"{n}  {self._place(g)}" for n, g in
                              zip(self._copy_names(r.genes), r.genes)))
            for col, text in enumerate(cells):
                it = QTableWidgetItem(text)
                if copies and col in (2, 4):
                    it.setToolTip(text + copies)
                elif col == 0:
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
        t = self._t()
        if t is None:
            return
        weak = getattr(self.live, "weak", {}).get(r.busco) if self.live else None
        gid = r.genes[0] if r.genes else (weak[0] if weak else (
            self.live.hints.get(r.busco) if self.live else None))
        # a duplicated BUSCO: each click on its row goes to the next copy (qian
        # 2026-11-30)
        if r.status == "D" and len(r.genes) > 1:
            last = self.__dict__.get("_copy_at")
            k = (last[1] + 1) % len(r.genes) if last and last[0] == r.busco else 0
            self._copy_at = (r.busco, k)
            gid = r.genes[k]
            self.empty.setText(f"Copy {k + 1} of {len(r.genes)}: "
                               f"{self._copy_names(r.genes)[k]}, {self._place(gid)}. "
                               "Click the row again for the next copy.")
        else:
            self._copy_at = None
        self._go_gene(t, gid, r)

    def go_copy(self, r, k: int) -> None:
        """Go to copy ``k`` of a duplicated BUSCO (right-click menu)."""
        t = self._t()
        if t is None or not 0 <= k < len(r.genes):
            return
        self._copy_at = (r.busco, k)
        self._go_gene(t, r.genes[k], r)

    def _go_gene(self, t, gid, r) -> None:
        e = self.editor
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
        if r.status == "D" and len(r.genes) > 1:
            for k, (n, g) in enumerate(zip(self._copy_names(r.genes), r.genes)):
                menu.addAction(f"Go to {n}, {self._place(g)}",
                               lambda k=k: self.go_copy(r, k))
            menu.addSeparator()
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
        t = self._t()
        save_missing(self, self.live.lin, ids, Path(t.path).parent if t else Path.home())

    def run_again(self) -> None:
        # the gene track and the lineage in one window, every time (qian 2026-11-30)
        if not gene_tracks(self.editor):
            offer_gene_file(self.editor, self.run_again)
            return
        got = ask_run(self.editor)
        if got is None:
            return
        if check_busco(self.editor, got) is not None:
            self.update_now(True)
            if self.live is None:                 # never the start page after a run
                QMessageBox.warning(self, TITLE, "BUSCO ran, but its results could "
                                    "not be read back. Please tell the developers.")

    def open_run(self) -> None:
        if import_run(self.editor) is not None:
            self.update_now(True)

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
