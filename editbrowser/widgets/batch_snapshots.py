"""File › Batch snapshots…: a picture of many regions in one go (as IGV's batch
snapshots; GSAman gap list "batch images", qian 2026-12-14).

The regions come from a list the user can edit: typed or pasted positions
(``chr1:10,000-20,000``), gene or feature names, BED lines, or filled from a BED file,
the bookmarks or the genes selected in the Curate list. For each region the view goes
there, waits until every shown track has what it needs for that place (deep BAMs take
a while), then saves the view as File › Export image… does (PNG, PDF or SVG, every
track at full height, light also in dark mode). Optionally a page (index.html) shows
all the pictures one under the other, to flip through or send to colleagues.

The window drives the browser panel of the tab in front when Start is clicked; the
view goes back to where it was at the end.
"""

from __future__ import annotations

import html
import re
import time
from dataclasses import dataclass
from pathlib import Path

from PySide6.QtCore import QObject, QSettings, Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QFileDialog,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QWidget,
)

from editbrowser.widgets import dialogs
from editbrowser.widgets import rail_style as rs

TITLE = "Batch snapshots"
KEY = "batch_snapshots/"
FORMATS = (("PNG", ".png"), ("PDF (vector)", ".pdf"), ("SVG (vector)", ".svg"))
# (label, ("pct" | "bp", amount))
PADDING = (("None", ("bp", 0)), ("10%", ("pct", 10)), ("25%", ("pct", 25)),
           ("50%", ("pct", 50)), ("100%", ("pct", 100)), ("500 bp", ("bp", 500)),
           ("1 kb", ("bp", 1000)), ("5 kb", ("bp", 5000)), ("20 kb", ("bp", 20000)))
DEFAULT_PAD = "10%"
WAIT_S = 120.0         # the longest wait for one region's reads before saving anyway
SETTLE_S = 0.3         # the view rests this long after a jump before it may be saved
POLL_MS = 100


# ----------------------------------------------------------------------- regions


@dataclass
class Region:
    name: str
    chrom: str
    start: int          # 0-based
    end: int            # exclusive

    def locus(self) -> str:
        return f"{self.chrom}:{self.start + 1}-{self.end}"

    def line(self) -> str:
        """The region as a line of the list (1-based, as typed)."""
        return f"{self.locus()}  {self.name}" if self.name else self.locus()


def _int(v: str) -> int | None:
    v = re.sub(r"[,_]", "", v.strip())
    return int(v) if v.isdigit() else None


def _bed_line(cols: list[str]) -> tuple[str, int, int, str] | None:
    """(chrom, start, end, name) of a BED line (0-based start), else None."""
    if len(cols) < 3:
        return None
    a, b = _int(cols[1]), _int(cols[2])
    if a is None or b is None:
        return None
    name = cols[3].strip() if len(cols) > 3 else ""
    return cols[0].strip(), min(a, b), max(a, b), name


def _position(text: str, default_chrom: str | None) -> tuple[str, int, int] | None:
    """(chrom, start0, end) of a typed position, else None."""
    from editbrowser.backends import genome_tracks as gt
    from editbrowser.backends.features import parse_position

    got = parse_position(text)
    if got is None:
        got = gt.parse_locus(text)
    if got is None:
        return None
    chrom, a, b = got
    chrom = chrom or default_chrom
    if not chrom:
        return None
    return chrom, a - 1, b


def parse_regions(text: str, chroms: dict[str, int] | None = None,
                  find_name=None, default_chrom: str | None = None
                  ) -> tuple[list[Region], list[str]]:
    """The regions of the list, and a short note for each line not understood.

    A line is a BED line (chrom, start, end, name…; tab or space separated), a
    position (``chr1:1,000-2,000``, ``chr1:1500``, or ``1000-2000`` on the sequence in
    view) with an optional name after it, or a gene / feature name, looked up with
    ``find_name(text) -> (chrom, start0, end, name) | None``. With ``chroms`` (name ->
    length; 0 = unknown) the sequence names are matched as the browser does and ends
    are clipped. ``#``, ``track`` and ``browser`` lines are skipped."""
    from editbrowser.backends import genome_tracks as gt

    out: list[Region] = []
    skipped: list[str] = []
    names = list(chroms) if chroms else []
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith(("#", "track ", "browser ")):
            continue
        cols = line.split("\t") if "\t" in line else line.split()
        got = _bed_line(cols)
        if got is None:
            # the whole line a position, else a position and a name after it
            pos, rest = _position(line, default_chrom), ""
            if pos is None:
                first, _sp, rest = line.partition("\t") if "\t" in line else \
                    line.partition(" ")
                pos = _position(first, default_chrom)
            if pos is not None:
                got = (pos[0], pos[1], pos[2], rest.strip())
        if got is None and find_name is not None:
            found = find_name(line)
            if found is not None:
                got = found
        if got is None:
            skipped.append(f"{line[:60]}: no position or gene by that name")
            continue
        chrom, a, b, name = got
        if names:
            real = gt.match_chrom(names, chrom)
            if real is None:
                skipped.append(f"{line[:60]}: no sequence named {chrom}")
                continue
            chrom = real
            n = chroms.get(chrom) or 0
            if n:
                if a >= n:
                    skipped.append(f"{line[:60]}: past the end of {chrom}")
                    continue
                b = min(b, n)
        a = max(0, a)
        out.append(Region(name, chrom, a, max(b, a + 1)))
    return out, skipped


def padded(r: Region, pad: tuple[str, int], length: int = 0) -> tuple[int, int]:
    """The region with room around it: ``("pct", 10)`` = 10% of its length on each
    side (at least 20 bp), ``("bp", n)`` = n bases on each side."""
    kind, amount = pad
    if kind == "pct":
        extra = max(20, int((r.end - r.start) * amount / 100)) if amount else 0
    else:
        extra = int(amount)
    a, b = r.start - extra, r.end + extra
    a = max(0, a)
    if length:
        b = min(length, b)
    return a, max(b, a + 1)


def _safe(text: str) -> str:
    s = re.sub(r"[^A-Za-z0-9._+-]+", "_", text).strip("._")
    return s[:80] or "region"


def file_stems(regions: list[Region]) -> list[str]:
    """One file name (without suffix) per region, numbered in list order, the name or
    else the position after the number: ``001_GeneA``, ``002_chr1_100-900``."""
    width = max(3, len(str(len(regions))))
    out = []
    for i, r in enumerate(regions, 1):
        label = r.name or f"{r.chrom}_{r.start + 1}-{r.end}"
        out.append(f"{i:0{width}d}_{_safe(label)}")
    return out


def write_index(folder: Path, shots: list[tuple[str, Region, str]], title: str = "") -> Path:
    """index.html: every picture with its name and place, one under the other.
    ``shots``: (file name, region, note)."""
    rows = []
    for fname, r, note in shots:
        cap = html.escape(r.name + "  " if r.name else "") + html.escape(r.locus())
        if note:
            cap += f' <span class="note">({html.escape(note)})</span>'
        src = html.escape(fname)
        if fname.lower().endswith(".pdf"):
            pic = f'<a href="{src}">{src}</a>'
        else:
            pic = f'<a href="{src}"><img src="{src}" alt="{cap}" loading="lazy"></a>'
        rows.append(f'<section><h2>{cap}</h2>{pic}</section>')
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>{html.escape(title or 'Snapshots')}</title>
<style>
body {{ font: 14px -apple-system, "Segoe UI", Helvetica, Arial, sans-serif;
       margin: 24px auto; max-width: 1400px; padding: 0 16px; color: #222; background: #fff; }}
h1 {{ font-size: 20px; }}
h2 {{ font-size: 14px; font-weight: 600; margin: 28px 0 6px; }}
.note {{ color: #c0392b; font-weight: normal; }}
img {{ max-width: 100%; border: 1px solid #ddd; border-radius: 6px; }}
</style></head><body>
<h1>{html.escape(title or 'Snapshots')} ({len(shots)} region{'s' if len(shots) != 1 else ''})</h1>
{''.join(rows)}
</body></html>
"""
    out = Path(folder) / "index.html"
    out.write_text(page, encoding="utf-8")
    return out


# ------------------------------------------------------------- the view is ready


def view_ready(canvas) -> bool:
    """Whether every shown track has what it needs for the place in view: reads (and
    the tiles of web tracks) loaded, as far as the tracks can tell."""
    m = canvas.model
    span = canvas.visible_span() if m is not None else None
    if m is None or span is None:
        return False
    a, b = int(span[0]), int(span[1]) + 1
    ready = True
    for t in canvas.tracks:
        if t.settings.get("hidden"):
            continue
        resolve = getattr(t, "resolve", None)
        try:
            if resolve is not None and resolve(m.ref_id) is None:
                continue                     # the track has nothing on this sequence
            vis = getattr(t, "reads_visible", None)
            loaded = getattr(t, "loaded_near", None)
            if loaded is not None and (vis is None or vis(a, b)) \
                    and not loaded(m.ref_id, a, b):
                ready = False
            complete = getattr(t, "tile_complete", None)
            if complete is not None and not complete(m.ref_id, a, b):
                ready = False
            if not ready:
                req = getattr(t, "request_reads", None)
                if req is not None:
                    req(m.ref_id, a, b)
        except Exception:  # noqa: BLE001 - a track still opening: not ready yet
            ready = False
    return ready


# ------------------------------------------------------------------- the runner


class SnapshotRun(QObject):
    """Goes to each region in turn, waits until the view is ready, saves it.
    Driven by a timer, so the window stays live and Stop works at once."""

    progress = Signal(int, int, str)      # done, total, what now
    finished = Signal(list, bool)         # [(file name, region, note)], stopped

    def __init__(self, panel, regions: list[Region], stems: list[str], folder: Path,
                 suffix: str, pad: tuple[str, int], wait_s: float = WAIT_S) -> None:
        super().__init__()          # not the panel's child: a closed tab ends the run
        self.panel = panel
        self.regions = regions
        self.stems = stems
        self.folder = Path(folder)
        self.suffix = suffix
        self.pad = pad
        self.wait_s = wait_s
        self.shots: list[tuple[str, Region, str]] = []
        self._i = -1
        self._t0 = 0.0
        self._ok_once = False
        self._stopped = False
        self._done = False
        self._skip = False
        self._timer = QTimer(self)
        self._timer.setInterval(POLL_MS)
        self._timer.timeout.connect(self._tick)
        c = panel.canvas
        m = c.model
        span = c.visible_span() if m is not None else None
        # where the view was: its sequence, zoom and sideways scroll (exactly)
        self._back = (m.ref_id, int(span[0]), int(min(span[1], m.length)),
                      float(c.ppb), int(c._hpx())) \
            if m is not None and span is not None else None    # noqa: SLF001

    def start(self) -> None:
        # the jumps of a run are not stops for Back (ruler right-click, ⌘[)
        self.panel.canvas._restoring_view = True     # noqa: SLF001
        self.panel._nav_applying = True              # noqa: SLF001
        self._next()
        self._timer.start()

    def stop(self) -> None:
        self._stopped = True
        self._finish()

    def _next(self) -> None:
        self._i += 1
        if self._i >= len(self.regions):
            self._finish()
            return
        r = self.regions[self._i]
        self.progress.emit(self._i, len(self.regions), r.name or r.locus())
        p = self.panel
        self._t0 = time.monotonic()
        self._ok_once = False
        if not p._nav_select_chrom(r.chrom):        # noqa: SLF001
            self.shots.append(("", r, "sequence not in this genome"))
            self._skip = True
            QTimer.singleShot(0, self._next_if_running)
            return
        self._skip = False
        m = p.canvas.model
        p._show_view()                               # noqa: SLF001
        a, b = padded(r, self.pad, m.length if m is not None else 0)
        p.canvas.show_range(a, b)
        p.canvas.viewport().update()

    def _next_if_running(self) -> None:
        if not self._done:
            try:
                self._next()
            except Exception:  # noqa: BLE001 - see _tick
                self._stopped = True
                self._finish()

    def _tick(self) -> None:
        # a Qt slot must not raise (PySide 6.12 crashes): a closed tab stops the run
        try:
            self._step()
        except Exception:  # noqa: BLE001
            self._stopped = True
            self._finish()

    def _step(self) -> None:
        if self._done or self._i >= len(self.regions) or self._skip:
            return
        c = self.panel.canvas
        waited = time.monotonic() - self._t0
        c.viewport().update()                         # a paint asks for missing reads
        if waited < SETTLE_S:
            return
        ok = view_ready(c)
        late = waited >= self.wait_s
        if ok and not self._ok_once:
            self._ok_once = True                      # ready twice in a row: settled
            return
        if not ok:
            self._ok_once = False
            if not late:
                return
        self._save(note="" if ok else "saved before all reads were in")
        self._next()

    def _save(self, note: str = "") -> None:
        r = self.regions[self._i]
        name = self.stems[self._i] + self.suffix
        try:
            self.panel.canvas.save_image(self.folder / name)
        except OSError as exc:
            self.shots.append(("", r, str(exc)))
            return
        self.shots.append((name, r, note))

    def _finish(self) -> None:
        if self._done:
            return
        self._done = True
        self._timer.stop()
        back = self._back
        p = self.panel
        try:
            # back where it was (also not a stop for Back), then history on again
            if back is not None and p._nav_select_chrom(back[0]):   # noqa: SLF001
                c = p.canvas
                c.show_range(back[1], back[2])
                c.ppb = back[3]
                c._update_scrollbars()                # noqa: SLF001
                c._scroll_to(back[4])                 # noqa: SLF001
                c.viewport().update()
                c.viewChanged.emit()
        except Exception:  # noqa: BLE001 - the tab was closed; never raise here
            pass
        try:
            p.canvas._restoring_view = False          # noqa: SLF001
            p._nav_applying = False                   # noqa: SLF001
        except Exception:  # noqa: BLE001
            pass
        self.finished.emit(self.shots, self._stopped)


# ------------------------------------------------------------------- the window


def _text_box_qss(c: dict) -> str:
    return (f"QPlainTextEdit {{ border: 1px solid {c['edge'].darker(110).name()};"
            f" border-radius: 8px; padding: 6px; background: {c['base'].name()}; }}"
            f"QPlainTextEdit:focus {{ border-color: {rs.ACCENT}; }}")


def _short(p) -> str:
    s, home = str(p), str(Path.home())
    return "~" + s[len(home):] if s == home or s.startswith(home + "/") else s


class BatchSnapshotsWindow(dialogs.Dialog):
    """The list of regions, how to save them, Start; progress in the same window."""

    def __init__(self, win) -> None:
        super().__init__(win, TITLE, width=0)
        self.win = win
        self.setModal(False)
        self.run: SnapshotRun | None = None
        s = QSettings()
        self.heading("Regions")
        self.box = QPlainTextEdit(self)
        self.box.setPlaceholderText(
            "One region per line, for example:\nchr1:120,000-135,000\nchr2:5,400,100  "
            "My variant\nGeneA\nor lines of a BED file")
        self.box.setStyleSheet(_text_box_qss(self.c))
        self.box.setMinimumHeight(170)
        self.box.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.body.addWidget(self.box, 1)
        fill = QHBoxLayout()
        fill.setSpacing(6)
        self.bed_btn = dialogs.footer_button("From BED file", self, self.c)
        self.bed_btn.setToolTip("Add the regions of a BED file (chrom, start, end, name)")
        self.bed_btn.clicked.connect(self.add_bed)
        self.bm_btn = dialogs.footer_button("Bookmarks", self, self.c)
        self.bm_btn.setToolTip("Add every bookmark of the genome in front")
        self.bm_btn.clicked.connect(self.add_bookmarks)
        self.gene_btn = dialogs.footer_button("Selected genes", self, self.c)
        self.gene_btn.setToolTip("Add the genes selected in the Curate list "
                                 "(Shift or Cmd-click to select several)")
        self.gene_btn.clicked.connect(self.add_genes)
        clear = dialogs.footer_button("Clear", self, self.c)
        clear.clicked.connect(self.box.clear)
        for b in (self.bed_btn, self.bm_btn, self.gene_btn):
            fill.addWidget(b)
        fill.addStretch(1)
        fill.addWidget(clear)
        self.body.addLayout(fill)
        self.count = dialogs.hint_label("", self, self.c)
        self.body.addWidget(self.count)

        self.heading("Pictures")
        self.pad = rs.combo(self)
        for label, val in PADDING:
            self.pad.addItem(label, val)
        self.pad.setCurrentText(str(s.value(KEY + "pad", DEFAULT_PAD)))
        self.pad.setToolTip("Room shown on each side of a region: a share of its "
                            "length or a fixed number of bases")
        self.fmt = rs.combo(self)
        for label, suffix in FORMATS:
            self.fmt.addItem(label, suffix)
        i = self.fmt.findData(str(s.value(KEY + "format", ".png")))
        self.fmt.setCurrentIndex(max(0, i))
        folder = s.value(KEY + "folder", "") or s.value("genome_browser/image_dir", "") \
            or str(Path.home())
        self.folder = Path(str(folder))
        self.folder_lbl = QLabel("", self)
        self.folder_lbl.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        change = dialogs.footer_button("Change", self, self.c)
        change.clicked.connect(self.pick_folder)
        frow = QHBoxLayout()
        frow.setSpacing(8)
        frow.addWidget(self.folder_lbl, 1)
        frow.addWidget(change)
        grid = QGridLayout()
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(8)
        grid.setColumnStretch(2, 1)
        for r, (label, w) in enumerate((("Around each region", self.pad),
                                        ("Format", self.fmt))):
            w.setMinimumWidth(150)
            grid.addWidget(QLabel(label, self), r, 0)
            grid.addWidget(w, r, 1)
        grid.addWidget(QLabel("Folder", self), 2, 0)
        grid.addLayout(frow, 2, 1, 1, 2)
        self.body.addLayout(grid)
        self.index_box = QCheckBox("Also make a page with all pictures (index.html)", self)
        self.index_box.setChecked(str(s.value(KEY + "index", "true")).lower() == "true")
        self.index_box.setToolTip("One page that shows every picture with its name and "
                                  "place: open it in a web browser to flip through them, "
                                  "or send the folder to a colleague")
        self.body.addWidget(self.index_box)
        self.hint("Each picture is the view as on screen (its width and tracks), every "
                  "track at full height. Reads finish loading before each picture is "
                  "saved.")

        self.status = QLabel("", self)
        self.status.setWordWrap(True)
        self.bar = QProgressBar(self)
        self.bar.setTextVisible(False)
        self.bar.setFixedHeight(6)
        self.bar.setStyleSheet(
            f"QProgressBar {{ background: {self.c['edge'].name()}; border: none;"
            f" border-radius: 3px; }}"
            f"QProgressBar::chunk {{ background: {rs.ACCENT}; border-radius: 3px; }}")
        self.body.addWidget(self.status)
        self.body.addWidget(self.bar)
        self.status.hide()
        self.bar.hide()

        self.show_btn = self.button("Show in folder", self.reveal, left=True)
        self.show_btn.hide()
        self.close_btn = self.button("Close", self.close_or_stop)
        self.start_btn = self.button("Start", self.start, default=True)

        self._count_timer = QTimer(self)
        self._count_timer.setSingleShot(True)
        self._count_timer.setInterval(250)
        self._count_timer.timeout.connect(self.update_count)
        self.box.textChanged.connect(self._count_timer.start)
        self._show_folder()
        self.refresh_sources()
        self.update_count()
        self.resize(560, 640)

    # ------------------------------------------------------------- the panel
    def panel(self):
        win = self.win
        if getattr(win, "blank", False):
            return None
        p = getattr(win, "panel", None)
        return p if p is not None and getattr(p.canvas, "model", None) is not None else None

    def _chroms(self, panel) -> dict[str, int]:
        try:
            return dict(panel._nav_chroms())            # noqa: SLF001
        except Exception:  # noqa: BLE001
            return {}

    def _find_name(self, panel):
        def find(text: str):
            want = text.strip().lower()
            first = None
            for t in panel.canvas.tracks:
                fn = getattr(t, "find", None)
                if fn is None:
                    continue
                try:
                    hits = fn(text.strip(), limit=50)
                except Exception:  # noqa: BLE001
                    continue
                for chrom, it in hits:
                    got = (chrom, int(it.start), int(it.end), it.name or text.strip())
                    if (it.name or "").lower() == want:
                        return got
                    if first is None:
                        first = got
            return first
        return find

    def parsed(self) -> tuple[list[Region], list[str]]:
        p = self.panel()
        if p is None:
            return parse_regions(self.box.toPlainText())
        m = p.canvas.model
        return parse_regions(self.box.toPlainText(), self._chroms(p) or None,
                             self._find_name(p), m.ref_id if m is not None else None)

    def update_count(self) -> None:
        if not self.box.toPlainText().strip():
            self.count.setText("No regions yet.")
            self.count.setStyleSheet(f"color: {self.c['muted'].name()}; font-size: 12px;")
            return
        regions, skipped = self.parsed()
        text = f"{len(regions):,} region{'s' if len(regions) != 1 else ''}"
        if skipped:
            text += (f"; {len(skipped):,} line{'s' if len(skipped) != 1 else ''} not "
                     f"understood: " + "; ".join(skipped[:3])
                     + (" and more" if len(skipped) > 3 else ""))
        self.count.setText(text)
        color = rs.RED if skipped else self.c["muted"].name()
        self.count.setStyleSheet(f"color: {color}; font-size: 12px;")

    def refresh_sources(self) -> None:
        p = self.panel()
        n_bm = len(getattr(p, "_bookmarks", []) or []) if p is not None else 0
        self.bm_btn.setText(f"Bookmarks ({n_bm})" if n_bm else "Bookmarks")
        self.bm_btn.setEnabled(bool(n_bm))
        n_g = len(self._selected_genes(p)) if p is not None else 0
        self.gene_btn.setText(f"Selected genes ({n_g})" if n_g else "Selected genes")
        self.gene_btn.setEnabled(bool(n_g))
        self.bed_btn.setEnabled(p is not None)
        self.start_btn.setEnabled(p is not None and self.run is None)

    def showEvent(self, event) -> None:  # noqa: N802
        self.refresh_sources()
        super().showEvent(event)

    def changeEvent(self, event) -> None:  # noqa: N802
        from PySide6.QtCore import QEvent

        if event.type() == QEvent.Type.ActivationChange and self.isActiveWindow():
            self.refresh_sources()          # bookmarks or the Curate selection changed
        super().changeEvent(event)

    # --------------------------------------------------------------- sources
    def _append(self, regions: list[Region]) -> None:
        if not regions:
            return
        text = self.box.toPlainText().rstrip("\n")
        lines = "\n".join(r.line() for r in regions)
        self.box.setPlainText((text + "\n" + lines) if text else lines)
        self.update_count()

    def add_bed(self, path: str | None = None) -> None:
        import gzip

        if not path:
            start = str(QSettings().value(KEY + "bed_dir", "") or self.folder)
            path, _f = QFileDialog.getOpenFileName(
                self, "Regions from a BED file", start,
                "BED files (*.bed *.bed.gz *.bed3 *.bed6 *.bed12 *.txt *.tsv);;All files (*)")
        if not path:
            return
        try:
            if str(path).endswith(".gz"):
                with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
                    text = fh.read()
            else:
                text = Path(path).read_text(encoding="utf-8", errors="replace")
        except OSError as exc:
            QMessageBox.warning(self, TITLE, f"Could not read the file.\n\n{exc}")
            return
        QSettings().setValue(KEY + "bed_dir", str(Path(path).parent))
        regions = []
        for raw in text.splitlines():
            line = raw.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue
            got = _bed_line(line.split("\t") if "\t" in line else line.split())
            if got is not None:
                regions.append(Region(got[3], got[0], got[1], got[2]))
        if not regions:
            QMessageBox.warning(self, TITLE, "No regions in that file.\n\nA BED line has "
                                "the sequence name, start and end, then a name if you "
                                "like.")
            return
        self._append(regions)

    def add_bookmarks(self) -> None:
        p = self.panel()
        if p is None:
            return
        self._append([Region(b.name, b.chrom, int(b.start), int(b.end))
                      for b in getattr(p, "_bookmarks", []) or []])

    @staticmethod
    def _selected_genes(p) -> list[Region]:
        genes = getattr(p, "genes", None)
        lst = getattr(genes, "list", None)
        if genes is None or lst is None or not hasattr(lst, "selected_tids"):
            return []
        try:
            t = genes.track()
            tids = lst.selected_tids()
        except Exception:  # noqa: BLE001
            return []
        if t is None:
            return []
        out, seen = [], set()
        for tid in tids:
            try:
                g, _tr = t.doc.find(tid)
            except Exception:  # noqa: BLE001
                continue
            if g is None or g.id in seen:
                continue
            seen.add(g.id)
            name = g.attrs.get("Name") or g.id
            out.append(Region(str(name), g.seqid, int(g.start), int(g.end)))
        return out

    def add_genes(self) -> None:
        p = self.panel()
        if p is not None:
            self._append(self._selected_genes(p))

    # --------------------------------------------------------------- folder
    def _show_folder(self) -> None:
        self.folder_lbl.setText(_short(self.folder))
        self.folder_lbl.setToolTip(str(self.folder))

    def pick_folder(self) -> None:
        got = QFileDialog.getExistingDirectory(self, "Folder for the pictures",
                                               str(self.folder))
        if got:
            self.folder = Path(got)
            QSettings().setValue(KEY + "folder", str(self.folder))
            self._show_folder()

    def reveal(self) -> None:
        from editbrowser.widgets.busco_run import reveal

        target = self.folder / "index.html"
        reveal(target if target.exists() else self.folder)

    # ------------------------------------------------------------------ run
    def start(self) -> None:
        p = self.panel()
        if p is None or self.run is not None:
            return
        regions, skipped = self.parsed()
        if not regions:
            QMessageBox.warning(self, TITLE, "No regions to save.\n\nType or paste "
                                "positions or gene names, one per line, or add them from "
                                "a BED file, the bookmarks or the Curate list.")
            return
        if skipped:
            ok = QMessageBox.question(
                self, TITLE, f"{len(skipped):,} line{'s' if len(skipped) != 1 else ''} "
                f"not understood.\n\nSave the other {len(regions):,} region"
                f"{'s' if len(regions) != 1 else ''}?")
            if ok != QMessageBox.StandardButton.Yes:
                return
        suffix = str(self.fmt.currentData())
        stems = file_stems(regions)
        try:
            self.folder.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            QMessageBox.warning(self, TITLE, f"Cannot use that folder.\n\n{exc}")
            return
        there = [s for s in stems if (self.folder / (s + suffix)).exists()]
        if there:
            ok = QMessageBox.question(
                self, TITLE, f"{len(there):,} picture{'s' if len(there) != 1 else ''} "
                f"with the same name {'are' if len(there) != 1 else 'is'} already in "
                f"this folder.\n\nReplace {'them' if len(there) != 1 else 'it'}?")
            if ok != QMessageBox.StandardButton.Yes:
                return
        s = QSettings()
        s.setValue(KEY + "pad", self.pad.currentText())
        s.setValue(KEY + "format", suffix)
        s.setValue(KEY + "folder", str(self.folder))
        s.setValue(KEY + "index", "true" if self.index_box.isChecked() else "false")
        ref = (getattr(p, "_data", None) or {}).get("browser_reference") or ""
        self._title = f"Snapshots of {Path(str(ref)).name}" if ref else TITLE
        self.run = SnapshotRun(p, regions, stems, self.folder, suffix,
                               self.pad.currentData())
        self.run.progress.connect(self._on_progress)
        self.run.finished.connect(self._on_finished)
        self.status.setStyleSheet("")
        self.status.show()
        self.bar.show()
        self.bar.setRange(0, len(regions))
        self.bar.setValue(0)
        self.show_btn.hide()
        self.start_btn.setEnabled(False)
        self.close_btn.setText("Stop")
        self.box.setReadOnly(True)
        self.run.start()

    def _on_progress(self, done: int, total: int, what: str) -> None:
        self.bar.setValue(done)
        self.status.setText(f"{done + 1:,} of {total:,}: {what}")

    def _on_finished(self, shots: list, stopped: bool) -> None:
        run, self.run = self.run, None
        saved = [x for x in shots if x[0]]
        failed = [x for x in shots if not x[0]]
        late = [x for x in saved if x[2]]
        if run is not None:
            run.deleteLater()
        self.bar.setValue(self.bar.maximum() if not stopped else len(shots))
        if saved and self.index_box.isChecked():
            try:
                write_index(self.folder, saved, self._title)
            except OSError:
                pass
        text = (f"{'Stopped. ' if stopped else ''}Saved {len(saved):,} picture"
                f"{'s' if len(saved) != 1 else ''} in {_short(self.folder)}.")
        if late:
            text += (f" {len(late):,} saved before all reads were in "
                     f"(waited {int(WAIT_S)} s).")
        if failed:
            text += f" {len(failed):,} not saved: " + "; ".join(
                f"{r.name or r.locus()} ({why})" for _f, r, why in failed[:3])
        self.status.setText(text)
        self.status.setStyleSheet(f"color: {rs.RED};" if failed or late else "")
        self.show_btn.setVisible(bool(saved))
        self.close_btn.setText("Close")
        self.box.setReadOnly(False)
        self.refresh_sources()

    def close_or_stop(self) -> None:
        if self.run is not None:
            self.run.stop()
            return
        self.close()

    def closeEvent(self, event) -> None:  # noqa: N802
        if self.run is not None:
            self.run.stop()
        super().closeEvent(event)

    def reject(self) -> None:          # Esc: stop a run first, then close
        if self.run is not None:
            self.run.stop()
            return
        super().reject()


def open_batch_snapshots(win) -> BatchSnapshotsWindow:
    """File › Batch snapshots…: one window per browser window, raised if open."""
    w = getattr(win, "_batch_snapshots", None)
    try:
        if w is not None and w.isVisible():
            w.refresh_sources()
            w.raise_()
            w.activateWindow()
            return w
    except RuntimeError:
        w = None
    w = BatchSnapshotsWindow(win)
    win._batch_snapshots = w
    w.show()
    w.raise_()
    return w


def snapshot_bookmarks(win) -> BatchSnapshotsWindow:
    """Bookmarks › Pictures of all bookmarks…: the window with the bookmarks listed
    (added to what the list holds, unless they are in it already)."""
    w = open_batch_snapshots(win)
    if w.run is None:
        p = w.panel()
        have = set(w.box.toPlainText().splitlines())
        new = [Region(b.name, b.chrom, int(b.start), int(b.end))
               for b in (getattr(p, "_bookmarks", []) or [] if p is not None else [])]
        w._append([r for r in new if r.line() not in have])
    return w


def add_menu_action(win, menu):
    """File › Batch snapshots… (after Export image…)."""
    act = menu.addAction("Batch snapshots…", lambda: open_batch_snapshots(win))
    act.setToolTip("A picture of each region in a list (positions, gene names, a BED "
                   "file, the bookmarks or the genes selected in Curate), saved in one go")
    return act
