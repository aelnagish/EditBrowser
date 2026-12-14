"""File › Batch snapshots…: a picture of many regions in one go (as IGV's batch
snapshots; GSAman gap list "batch images", qian 2026-12-14).

The regions come from a list the user can edit: typed or pasted positions
(``chr1:10,000-20,000``), gene or feature names, BED lines, or filled from a BED file,
the bookmarks or the genes selected in the Curate list. For each region the view goes
there, waits until every shown track has what it needs for that place (deep BAMs take
a while), then saves the view as File › Export image… does (PNG, PDF or SVG, every
track at full height, light also in dark mode). A page (index.html) beside them steps
through the pictures (Previous / Next, arrow keys, a list of the regions), to flip
through or send to colleagues. Pictures go only into an empty folder.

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
MIN_VIEW = 101         # a share of a short region (one position) still shows this many bases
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
        if self.end - self.start <= 1:                 # one position (a bookmark)
            return f"{self.chrom}:{self.start + 1}"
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
        n = r.end - r.start
        # at least MIN_VIEW bases in all: one position shows its neighbourhood
        extra = max(int(n * amount / 100), (MIN_VIEW - n + 1) // 2) if amount else 0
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
        label = r.name or r.locus().replace(":", "_")
        out.append(f"{i:0{width}d}_{_safe(label)}")
    return out


_PAGE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>@TITLE@</title>
<style>
* { box-sizing: border-box; }
html, body { height: 100%; margin: 0; }
body { font: 14px -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; color: #222;
       background: #fff; display: flex; flex-direction: column; }
header { display: flex; align-items: center; gap: 10px; padding: 10px 16px;
         border-bottom: 1px solid #e3e3e3; background: #f7f7f8; }
header h1 { font-size: 16px; margin: 0 12px 0 0; font-weight: 600; white-space: nowrap;
            overflow: hidden; text-overflow: ellipsis; }
button { font: inherit; padding: 4px 12px; border: 1px solid #c9c9cc; border-radius: 6px;
         background: #f2f2f3; color: #222; cursor: pointer; }
button:hover { border-color: #3d7be0; }
button:disabled { color: #aaa; border-color: #ddd; cursor: default; }
#count { color: #555; min-width: 70px; text-align: center; }
.spacer { flex: 1; }
.keys { color: #888; font-size: 12px; }
main { flex: 1; display: flex; min-height: 0; }
nav { width: 280px; border-right: 1px solid #e3e3e3; display: flex; flex-direction: column;
      min-height: 0; }
nav input { margin: 10px; padding: 5px 9px; border: 1px solid #c9c9cc; border-radius: 6px;
            font: inherit; }
nav ol { list-style: none; margin: 0; padding: 0 0 10px; overflow-y: auto; flex: 1; }
nav li { padding: 6px 12px; cursor: pointer; border-left: 3px solid transparent; }
nav li:hover { background: #f2f5fb; }
nav li.on { background: #e8f0fd; border-left-color: #3d7be0; }
nav .n { color: #999; display: inline-block; min-width: 28px; }
nav .name { font-weight: 600; }
nav .where { color: #777; font-size: 12px; margin-left: 28px; }
.note { color: #d6452f; font-size: 12px; }
#view { flex: 1; overflow: auto; padding: 16px 20px; }
#view h2 { font-size: 15px; margin: 0 0 4px; }
#view .where { color: #666; margin-bottom: 10px; }
#view img { max-width: 100%; border: 1px solid #ddd; border-radius: 6px; display: block; }
#view object { width: 100%; height: 80vh; border: 1px solid #ddd; border-radius: 6px; }
#view section { margin-bottom: 28px; }
#view section h2 { cursor: pointer; }
#view section h2:hover { color: #3d7be0; }
a { color: #3d7be0; }
</style></head><body>
<header>
  <h1>@TITLE@</h1>
  <button id="prev" title="Previous region (left arrow)">&#8249; Previous</button>
  <span id="count"></span>
  <button id="next" title="Next region (right arrow)">Next &#8250;</button>
  <button id="all" title="Every picture one under the other (A)">Show all</button>
  <span class="spacer"></span>
  <span class="keys">Keys: &#8592; &#8594; to step, A for all</span>
</header>
<main>
  <nav><input id="find" type="search" placeholder="Find a region">
  <ol id="list"></ol></nav>
  <div id="view"></div>
</main>
<script>
const SHOTS = @DATA@;
let cur = 0, all = false;
const $ = (id) => document.getElementById(id);
const esc = (t) => String(t).replace(/[&<>"]/g,
  (c) => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[c]));
function picture(s) {
  const f = encodeURI(s.file);
  if (/\\.pdf$/i.test(s.file))
    return `<object data="${f}" type="application/pdf"><a href="${f}">${esc(s.file)}</a></object>`;
  return `<a href="${f}" target="_blank"><img src="${f}" alt="${esc(s.name || s.where)}"></a>`;
}
function head(s, i) {
  const note = s.note ? ` <span class="note">(${esc(s.note)})</span>` : "";
  return `<h2 data-i="${i}">${i + 1}. ${esc(s.name || s.where)}${note}</h2>` +
         `<div class="where">${esc(s.where)}, <a href="${encodeURI(s.file)}">${esc(s.file)}</a></div>`;
}
function buildList() {
  $("list").innerHTML = SHOTS.map((s, i) =>
    `<li data-i="${i}"><span class="n">${i + 1}</span><span class="name">${esc(s.name || s.where)}</span>` +
    (s.name ? `<div class="where">${esc(s.where)}</div>` : "") +
    (s.note ? `<div class="where note">${esc(s.note)}</div>` : "") + `</li>`).join("");
  for (const li of $("list").children) li.onclick = () => show(+li.dataset.i, false);
}
function show(i, keepAll) {
  if (!SHOTS.length) { $("view").innerHTML = "<p>No pictures.</p>"; return; }
  cur = Math.max(0, Math.min(SHOTS.length - 1, i));
  if (!keepAll) all = false;
  $("count").textContent = all ? `${SHOTS.length} pictures` : `${cur + 1} of ${SHOTS.length}`;
  $("prev").disabled = all || cur === 0;
  $("next").disabled = all || cur === SHOTS.length - 1;
  $("all").textContent = all ? "One at a time" : "Show all";
  for (const li of $("list").children) li.classList.toggle("on", !all && +li.dataset.i === cur);
  const on = $("list").children[cur];
  if (on && !all) on.scrollIntoView({block: "nearest"});
  if (all) {
    $("view").innerHTML = SHOTS.map((s, k) => `<section id="s${k}">${head(s, k)}${picture(s)}</section>`).join("");
    for (const h of $("view").querySelectorAll("h2")) h.onclick = () => show(+h.dataset.i, false);
    const target = document.getElementById("s" + cur);
    if (target) target.scrollIntoView();
  } else {
    $("view").innerHTML = head(SHOTS[cur], cur) + picture(SHOTS[cur]);
    $("view").scrollTop = 0;
  }
  history.replaceState(null, "", all ? "#all" : "#" + (cur + 1));
}
$("prev").onclick = () => show(cur - 1);
$("next").onclick = () => show(cur + 1);
$("all").onclick = () => { all = !all; show(cur, true); };
$("find").oninput = () => {
  const t = $("find").value.trim().toLowerCase();
  for (const li of $("list").children) {
    const s = SHOTS[+li.dataset.i];
    li.style.display = !t || (s.name + " " + s.where).toLowerCase().includes(t) ? "" : "none";
  }
};
document.addEventListener("keydown", (e) => {
  if (e.target === $("find") || e.metaKey || e.ctrlKey || e.altKey) return;
  if (e.key === "ArrowRight" || e.key === "ArrowDown" || e.key === "j") { show(cur + 1); e.preventDefault(); }
  else if (e.key === "ArrowLeft" || e.key === "ArrowUp" || e.key === "k") { show(cur - 1); e.preventDefault(); }
  else if (e.key === "Home") show(0);
  else if (e.key === "End") show(SHOTS.length - 1);
  else if (e.key === "a" || e.key === "A") { all = !all; show(cur, true); }
});
buildList();
const h = location.hash.slice(1);
if (h === "all") { all = true; show(0, true); } else show((parseInt(h, 10) || 1) - 1);
</script>
</body></html>
"""


def write_index(folder: Path, shots: list[tuple[str, Region, str]], title: str = "") -> Path:
    """index.html: the pictures to step through one at a time (Previous / Next,
    arrow keys, "3 of 6"), a list of the regions on the left to jump to (with a find
    box), and Show all (every picture one under the other). The place in the list is
    in the address (#3), so a link opens that picture. ``shots``: (file name,
    region, note)."""
    import json

    data = [{"file": fname, "name": r.name, "where": r.locus(), "note": note}
            for fname, r, note in shots]
    blob = json.dumps(data, ensure_ascii=False).replace("</", "<\\/")
    title = title or "Snapshots"
    page = _PAGE.replace("@TITLE@", html.escape(title)).replace("@DATA@", blob)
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


def folder_problem(folder) -> str:
    """Why pictures may not go into ``folder`` ("" when they may): it must be empty
    or not made yet (qian 2026-12-14), so a run never mixes with or replaces other
    files. Hidden files (.DS_Store) do not count."""
    p = Path(folder)
    if not p.exists():
        return ""
    if not p.is_dir():
        return "This is a file, not a folder. Choose a folder."
    try:
        busy = any(not x.name.startswith(".") for x in p.iterdir())
    except OSError as exc:
        return f"Cannot open this folder ({exc})."
    if busy:
        return ("This folder is not empty. Pictures are saved only into an empty "
                "folder: click New folder, or choose another.")
    return ""


def fresh_folder(last: str = "") -> Path:
    """The folder offered when the window opens: the last one if it is still empty,
    else a new dated folder beside it (made at Start), so every run gets its own."""
    stamp = "snapshots_" + time.strftime("%Y-%m-%d_%H%M")
    if last:
        p = Path(str(last))
        if not folder_problem(p):
            return p
        base = p.parent
    else:
        base = Path(str(QSettings().value("genome_browser/image_dir", "")
                        or Path.home()))
    out, k = base / stamp, 2
    while out.exists():
        out, k = base / f"{stamp}_{k}", k + 1
    return out


_SHOWN = object()


def _bookmark_groups(p) -> list[str]:
    """The bookmark groups of the panel (empty ones too), or [] (none, or an older
    panel without groups)."""
    try:
        from editbrowser.widgets.genome_navigator import bookmark_group_names
    except ImportError:
        return []
    marks = list(getattr(p, "_bookmarks", []) or [])
    return bookmark_group_names(marks, getattr(p, "_bm_groups", ()) or ())


def _bookmarks_of(p) -> list:
    """The bookmarks of the group shown on the Bookmarks tab (all when none is picked)."""
    try:
        if hasattr(p, "shown_bookmarks"):
            return list(p.shown_bookmarks() or [])
    except Exception:  # noqa: BLE001
        pass
    return list(getattr(p, "_bookmarks", []) or [])


def _short(p) -> str:
    s, home = str(p), str(Path.home())
    return "~" + s[len(home):] if s == home or s.startswith(home + "/") else s


class _PathLabel(QLabel):
    """A folder path on one line, shortened in the middle with … when the row is
    narrow (its buttons keep their room); the full path is in the tooltip."""

    def __init__(self, parent) -> None:
        super().__init__(parent)
        self._full = ""
        from PySide6.QtWidgets import QSizePolicy

        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.setMinimumWidth(40)

    def setText(self, text: str) -> None:  # noqa: N802
        self._full = text
        self._elide()

    def full_text(self) -> str:
        return self._full

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        self._elide()

    def _elide(self) -> None:
        QLabel.setText(self, self.fontMetrics().elidedText(
            self._full, Qt.TextElideMode.ElideMiddle, max(10, self.width())))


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
        self.bm_btn.clicked.connect(self.bookmarks_clicked)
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
        self.folder = fresh_folder(s.value(KEY + "folder", "") or "")
        self.folder_lbl = _PathLabel(self)
        change = dialogs.footer_button("Change", self, self.c)
        change.clicked.connect(self.pick_folder)
        frow = QHBoxLayout()
        frow.setSpacing(8)
        frow.addWidget(self.folder_lbl, 1)
        frow.addWidget(change)
        make = dialogs.footer_button("New folder", self, self.c)
        make.setToolTip("Make a new empty folder inside the folder shown and save there")
        make.clicked.connect(self.new_folder)
        frow.addWidget(make)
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
        self.folder_note = QLabel("", self)
        self.folder_note.setWordWrap(True)
        self.folder_note.setStyleSheet(f"color: {rs.RED}; font-size: 12px;")
        self.folder_note.hide()
        grid.addWidget(self.folder_note, 3, 1, 1, 2)
        self.body.addLayout(grid)
        self.hint("Each picture shows the view as on screen, every track at full height.")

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
            self._left_out = {}
            self.count.setText("No regions yet.")
            self.count.setStyleSheet(f"color: {self.c['muted'].name()}; font-size: 12px;")
            return
        regions, skipped = self.parsed()
        text = f"{len(regions):,} region{'s' if len(regions) != 1 else ''}"
        gone = [f"{n:,} {what if n != 1 else what[:-1]} at the same place"
                for what, n in self._left_out.items() if n]
        if gone:
            text += f" ({', '.join(gone)} left out)"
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
        grouped = bool(_bookmark_groups(p)) if p is not None else False
        self.bm_btn.setText((f"Bookmarks ({n_bm})" + (" ▾" if grouped else ""))
                            if n_bm else "Bookmarks")
        self.bm_btn.setToolTip("Add the bookmarks of one group, or all of them"
                               if grouped else "Add every bookmark of the genome in front")
        self.bm_btn.setEnabled(bool(n_bm))
        n_g = len(self._selected_genes(p)) if p is not None else 0
        self.gene_btn.setText(f"Selected genes ({n_g})" if n_g else "Selected genes")
        if hasattr(self, "close_btn"):
            self._keep_button_widths()
        self.gene_btn.setEnabled(bool(n_g))
        self.bed_btn.setEnabled(p is not None)
        self.start_btn.setEnabled(p is not None and self.run is None
                                  and not folder_problem(self.folder))

    def _keep_button_widths(self) -> None:
        """Buttons never narrower than their text (qian 2026-12-14: Change and New
        folder were cut); the folder path gives way instead."""
        from PySide6.QtWidgets import QPushButton

        for b in self.findChildren(QPushButton):
            b.setMinimumWidth(max(72, b.sizeHint().width()))

    def showEvent(self, event) -> None:  # noqa: N802
        self.refresh_sources()
        self._keep_button_widths()
        super().showEvent(event)

    def changeEvent(self, event) -> None:  # noqa: N802
        from PySide6.QtCore import QEvent

        if event.type() == QEvent.Type.ActivationChange and self.isActiveWindow():
            self.refresh_sources()          # bookmarks or the Curate selection changed
        super().changeEvent(event)

    # --------------------------------------------------------------- sources
    _left_out: dict = {}

    def _append(self, regions: list[Region], what: str = "regions") -> None:
        """Add the regions as lines, each once: one already in the list (or added
        twice, e.g. bookmarks at the same place) is left out and counted, so the
        count line can say why fewer lines came than bookmarks (qian 2026-12-14)."""
        text = self.box.toPlainText().rstrip("\n")
        if not text:
            self._left_out = {}
        have = {ln.strip() for ln in text.splitlines()}
        new = []
        for r in regions:                   # each region once, also within what is added
            if r.line() not in have:
                have.add(r.line())
                new.append(r.line())
        dups = len(regions) - len(new)
        if dups:
            self._left_out = dict(self._left_out)
            self._left_out[what] = self._left_out.get(what, 0) + dups
        if new:
            lines = "\n".join(new)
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

    def add_bookmarks(self, group=_SHOWN) -> None:
        """Add the bookmarks of ``group`` (None: all, "": those without a group; by
        default the group shown on the Bookmarks tab)."""
        p = self.panel()
        if p is None:
            return
        if group is _SHOWN:
            marks = _bookmarks_of(p)
        else:
            from editbrowser.widgets.genome_navigator import bookmarks_in_group

            marks = bookmarks_in_group(list(getattr(p, "_bookmarks", []) or []), group)
        self._append([Region(b.name, b.chrom, int(b.start), int(b.end)) for b in marks],
                     "bookmarks")

    def bookmarks_clicked(self) -> None:
        """Bookmarks: with groups, a menu to pick which (qian 2026-12-14), else all."""
        p = self.panel()
        if p is None:
            return
        if not _bookmark_groups(p):
            self.add_bookmarks(None)
            return
        self.group_menu(p).popup(self.bm_btn.mapToGlobal(self.bm_btn.rect().bottomLeft()))

    def group_menu(self, p):
        """All groups, each group and No group, with their counts; the group shown on
        the Bookmarks tab is ticked. A pick adds those bookmarks to the list."""
        from PySide6.QtWidgets import QMenu

        from editbrowser.widgets.common import menu_name
        from editbrowser.widgets.genome_navigator import fill_bookmark_group_menu

        menu = QMenu(self)
        fill_bookmark_group_menu(menu, list(getattr(p, "_bookmarks", []) or []),
                                 _bookmark_groups(p), getattr(p, "_bm_shown", None),
                                 self.add_bookmarks, menu_name)
        self._group_menu = menu          # kept until the next one (popup is not modal)
        return menu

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
        why = folder_problem(self.folder)
        self.folder_note.setText(why)
        self.folder_note.setVisible(bool(why))
        if hasattr(self, "start_btn"):
            self.refresh_sources()

    def new_folder(self) -> None:
        """A new empty folder inside the one shown (its name asked, a dated one offered)."""
        base = self.folder if self.folder.is_dir() else self.folder.parent
        name = "snapshots_" + time.strftime("%Y-%m-%d_%H%M")
        k = 2
        while (base / name).exists():
            name = "snapshots_" + time.strftime("%Y-%m-%d_%H%M") + f"_{k}"
            k += 1
        text, ok = dialogs.ask_text(self, "New folder", f"Name of the new folder in "
                                    f"{_short(base)}", name)
        text = text.strip().strip("/\\")
        if not ok or not text:
            return
        target = base / text
        if target.exists() and folder_problem(target):
            QMessageBox.warning(self, TITLE, f"{text} is already there and not empty."
                                "\n\nPick another name.")
            return
        try:
            target.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            QMessageBox.warning(self, TITLE, f"Could not make the folder.\n\n{exc}")
            return
        self.folder = target
        QSettings().setValue(KEY + "folder", str(self.folder))
        self._show_folder()

    def pick_folder(self) -> None:
        got = QFileDialog.getExistingDirectory(self, "Folder for the pictures",
                                               str(self.folder))
        if got:
            self.folder = Path(got)
            QSettings().setValue(KEY + "folder", str(self.folder))
            self._show_folder()

    def reveal(self) -> None:
        from editbrowser.widgets.busco_run import reveal

        done = getattr(self, "_saved_in", None) or self.folder
        target = done / "index.html"
        reveal(target if target.exists() else done)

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
        why = folder_problem(self.folder)
        if why:                         # only into an empty folder (qian 2026-12-14)
            self._show_folder()
            QMessageBox.warning(self, TITLE, why)
            return
        suffix = str(self.fmt.currentData())
        stems = file_stems(regions)
        try:
            self.folder.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            QMessageBox.warning(self, TITLE, f"Cannot use that folder.\n\n{exc}")
            return
        s = QSettings()
        s.setValue(KEY + "pad", self.pad.currentText())
        s.setValue(KEY + "format", suffix)
        s.setValue(KEY + "folder", str(self.folder))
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
        if saved:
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
        # The folder holds this run's pictures now. No red "not empty" note for it
        # (qian 2026-12-14: it read as an error next to "Saved N pictures"): the
        # next run is offered a new dated folder beside it; Show in folder opens
        # the one just filled.
        self._saved_in = self.folder
        if saved:
            self.folder = fresh_folder(str(self.folder))
        self._show_folder()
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
    """Bookmarks › Export bookmarks to pictures…: the window, with the bookmarks
    of the group shown on the Bookmarks tab (all when none is picked) added to its
    list, each place once. The Bookmarks button picks another group (qian
    2026-12-14: no menu dropping open by itself)."""
    w = open_batch_snapshots(win)
    if w.run is None:
        w.add_bookmarks()       # the group shown on the Bookmarks tab (all: none picked)
    return w


def add_menu_action(win, menu):
    """File › Batch snapshots… (after Export image…)."""
    act = menu.addAction("Batch snapshots…", lambda: open_batch_snapshots(win))
    act.setToolTip("A picture of each region in a list (positions, gene names, a BED "
                   "file, the bookmarks or the genes selected in Curate), saved in one go")
    return act
