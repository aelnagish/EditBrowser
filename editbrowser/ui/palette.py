"""The app's colour schemes: "classic" (the colours EditBrowser always had) and
"colorblind" (safe for deuteranopia, protanopia and tritanopia; qian 2026-11-20).

Chosen in Display > Colours and kept in QSettings ``display/color_scheme``.
``apply(name)`` rebinds the colour constants of the modules that draw (read marks,
junction arcs, gene curation marks, TE classes, Team blocks, bookmarks, identity
bar), so their painting code keeps reading plain module globals. Callers
then repaint (tiles are cleared by ``_tracks_changed``).

The colour-blind scheme (review page: https://claude.ai/artifact/2ztfcyLcYrF8CwB228VVbz):
gene and read strand colours are the same in both schemes (+ gold, − blue; read fills
are fixed in alignment_style); A C G T and the insertion are picked together against
every read fill; green and red are kept only for the curation verdict, which also
always shows as a shape (see ``draw_mark``)."""

from __future__ import annotations

from PySide6.QtCore import QPointF, QRectF, QSettings, Qt
from PySide6.QtGui import QColor, QPainter, QPen

SETTINGS_KEY = "display/color_scheme"
CLASSIC = "classic"
COLORBLIND = "colorblind"
SCHEMES = ((CLASSIC, "Classic"), (COLORBLIND, "Colour-blind safe"))

_COMMON = {
    "read_fwd": "#f1dca8", "read_rev": "#b6cee7",   # fixed (alignment_style.FWD / REV)
    "approved": "#1e9e5a", "problem": "#d6452f",
    # right splice edge / intron with reads / supported drag: teal, not green, so it
    # stays apart from the red "wrong" marks for red-green colour blindness (qian)
    "match": "#00a6a6",
}
_PALETTES: dict[str, dict] = {
    CLASSIC: {
        **_COMMON,
        "problem": "#d7191c",            # a true red (qian 2026-11-20: vermilion looked orange)
        "bases": {"A": "#00C800", "C": "#7040E8", "G": "#707070", "T": "#F06090",
                  "U": "#F06090", "N": "#F0C000", "X": "#F0C000"},
        "insertion": "#f07800",
        "clip": "#8f949b",           # mid grey end cap (qian 2026-12-08: black too strong;
                                     # an earlier colour was too close to the orange insertion)
        "junctions": ("#d9a21b", "#3f7fbf", "#8a6aa8"),     # +, −, unknown
        "gene_fwd": "#d9a21b", "gene_rev": "#3f7fbf",
        "selected": "#000000",       # black dashed frame in both schemes (qian)
        "minor": "#5b2a86",          # alternative splice sites (GC-AG / AT-AC): deep violet,
                                     # far from the red "wrong site" for every vision
        "evidence": "#c77700",       # an edge dragged onto annotation only
        "review": "#c77700",         # Needs review
        "tbd": "#7a5bd3",
        "isoform": "#3d7be0",        # read suggestions
        "te": {"LTR": "#97d672", "LINE": "#d62728", "SINE": "#ffbb78",
               "Other_non-LTR": "#17becf", "DNA": "#1f77b4", "MITE": "#9467bd",
               "Helitron": "#e377c2", "Unknown": "#919697", "simple_repeat": "#8c564b",
               "Non-TE": "#919697"},
        "team": ("#3d7be0", "#1e9e5a", "#c77700", "#7a5bd3", "#d6452f", "#0e9aa7",
                 "#b0497a", "#6b8e23", "#8a6d3b", "#4b5fc0"),
        "bookmarks": ("#d9534f", "#6f5bd3", "#2a9d8f", "#e08a2c", "#3d7be0"),
        "identity": ("#5fae66", "#e0b43a", "#d0574a"),     # ok, some, many
    },
    COLORBLIND: {
        **_COMMON,
        "bases": {"A": "#00A087", "C": "#762A83", "G": "#000000", "T": "#CC3311",
                  "U": "#CC3311", "N": "#B8B8B8", "X": "#B8B8B8"},
        "insertion": "#ff00ff",      # magenta: used for nothing else
        "clip": "#8f949b",           # a mid grey end cap: red stays "problem" / T
        "junctions": ("#d9a21b", "#3f7fbf", "#999999"),
        "gene_fwd": "#d9a21b", "gene_rev": "#3f7fbf",   # strand colours: as Classic
        "selected": "#000000",       # the dashed frame: black, red means "problem"
        "minor": "#5b2a86",          # as Classic
        "evidence": "#3a3f47",
        "review": "#3a3f47",
        "tbd": "#3a3f47",
        "isoform": "#3a3f47",
        "te": {"LTR": "#117733", "LINE": "#882255", "SINE": "#ddcc77",
               "Other_non-LTR": "#88ccee", "DNA": "#332288", "MITE": "#44aa99",
               "Helitron": "#aa4499", "Unknown": "#dddddd", "simple_repeat": "#999933",
               "Non-TE": "#dddddd"},
        "team": ("#0072b2", "#e69f00", "#009e73", "#cc79a7", "#56b4e9", "#d55e00",
                 "#f0e442", "#555555"),
        "bookmarks": ("#d55e00", "#cc79a7", "#009e73", "#e69f00", "#0072b2"),
        "identity": ("#cfe0f0", "#f4a582", "#b2182b"),
    },
}

# Dark mode (Settings > Theme, ui/theme_mode.py): the few inks drawn straight on the
# page that would vanish on a dark background. Read fills stay light (IGV-like), so
# every base, insertion and deletion mark keeps its contrast on them.
_DARK: dict[str, dict] = {
    CLASSIC: {
        "selected": "#f2f2f2",       # the dashed frame of the selected transcript: white
        "minor": "#b48ae6",          # violet, light enough to read on the dark page
    },
    COLORBLIND: {
        "selected": "#f2f2f2",
        "minor": "#b48ae6",
        "evidence": "#c9ced6", "review": "#c9ced6", "tbd": "#c9ced6", "isoform": "#c9ced6",
    },
}

_current = CLASSIC
_dark = False


def set_dark(on: bool) -> None:
    """Dark page or light (set by theme_mode.apply_theme); ``apply`` rebinds the inks."""
    global _dark
    _dark = bool(on)


def is_dark() -> bool:
    return _dark


class light_export:
    """``with light_export(canvas):`` draws an exported image on the light page even in
    dark mode (figures for papers and slides stay light, qian 2026-12-11)."""

    def __init__(self, widget) -> None:
        self.widget = widget
        self.was = _dark

    def __enter__(self):
        if self.was:
            from PySide6.QtGui import QPalette

            light = QPalette(self.widget.palette())
            for role, c in ((QPalette.ColorRole.Base, "#ffffff"),
                            (QPalette.ColorRole.Window, "#ffffff"),
                            (QPalette.ColorRole.AlternateBase, "#f4f5f7"),
                            (QPalette.ColorRole.Text, "#212121"),
                            (QPalette.ColorRole.WindowText, "#212121"),
                            (QPalette.ColorRole.PlaceholderText, "#8c8c8c"),
                            (QPalette.ColorRole.Mid, "#c8c8c8"),
                            (QPalette.ColorRole.Midlight, "#dadde2")):
                light.setColor(role, QColor(c))
            self.widget.setPalette(light)
            set_dark(False)
            apply(_current)
        return self

    def __exit__(self, *exc) -> bool:
        if self.was:
            from PySide6.QtGui import QPalette

            set_dark(True)
            apply(_current)
            self.widget.setPalette(QPalette())
        return False


_VISIBLE: dict = {}


def visible(color) -> QColor:
    """A track's own colour as drawn on the page: in dark mode a colour too dark to see
    there (black GC percent, navy peaks) is drawn lighter in the same hue; on a light
    page, and for colours light enough, it is the colour itself. The track keeps its
    colour (sessions, exports)."""
    c = QColor(color)
    if not _dark:
        return c
    key = c.rgba()
    got = _VISIBLE.get(key)
    if got is None:
        lum = c.lightnessF()
        if lum >= 0.42:
            got = c
        else:
            got = QColor.fromHslF(max(0.0, c.hslHueF()), min(c.hslSaturationF(), 0.75),
                                  0.68 + (lum / 0.42) * 0.06, c.alphaF())
        if len(_VISIBLE) > 4096:
            _VISIBLE.clear()
        _VISIBLE[key] = got
    return QColor(got)


def pick(light, dark):
    """``light`` on a light page, ``dark`` in dark mode (read at paint time)."""
    return dark if _dark else light


def saved_scheme() -> str:
    try:
        name = str(QSettings().value(SETTINGS_KEY, CLASSIC) or CLASSIC)
    except Exception:  # noqa: BLE001 - no settings (tests): classic
        name = CLASSIC
    return name if name in _PALETTES else CLASSIC


def current() -> str:
    return _current


def colors(name: str | None = None) -> dict:
    name = name or _current
    if _dark:
        return {**_PALETTES[name], **_DARK.get(name, {})}
    return _PALETTES[name]


def get(key: str):
    return colors()[key]


def apply(name: str, save: bool = False) -> str:
    """Make ``name`` the scheme every drawing module uses. Returns the scheme it
    replaced. Repainting is the caller's (``refresh_all``)."""
    global _current
    if name not in _PALETTES:
        name = CLASSIC
    old, _current = _current, name
    pal = colors(name)
    if save:
        QSettings().setValue(SETTINGS_KEY, name)
    from editbrowser.backends import te_classes
    from editbrowser.widgets import common, contig_view, gene_editor, genome_navigator
    from editbrowser.widgets import genome_tracks_view as tv
    from editbrowser.widgets import team_ui

    common.NUCLEOTIDE_COLORS.update(pal["bases"])
    tv._INS = QColor(pal["insertion"])
    tv._CLIP = QColor(pal["clip"])
    tv.JUNCTION_COLORS = tuple(pal["junctions"])
    tv.GENE_FORWARD = QColor(pal["gene_fwd"])
    tv.GENE_REVERSE = QColor(pal["gene_rev"])
    tv.GENE_SELECTED = QColor(pal["selected"])
    tv.GENE_PROBLEM = QColor(pal["problem"])
    tv.GENE_MINOR = QColor(pal["minor"])
    tv.GENE_MATCH = QColor(pal["match"])
    tv.GENE_EVIDENCE = QColor(pal["evidence"])
    tv.ANN_STYLE_DEFAULT["forward"] = pal["gene_fwd"]
    tv.ANN_STYLE_DEFAULT["reverse"] = pal["gene_rev"]
    # inks drawn on the page itself (dark mode: light)
    tv._DEL_LINE = QColor(225, 225, 225) if _dark else QColor(34, 34, 34)
    tv._SEL_EDGE = QColor("#6f9ef0" if _dark else "#1f5fbf")
    tv._SEL_FILL = QColor(111, 158, 240, 34) if _dark else QColor(31, 95, 191, 22)
    contig_view._INSERT_COLOR = QColor(pal["insertion"])
    contig_view._IDENTITY_OK, contig_view._IDENTITY_SOME, contig_view._IDENTITY_MANY = (
        QColor(c) for c in pal["identity"])
    te_classes.TE_CATEGORY_COLORS.update(pal["te"])
    team_ui._BLOCK_COLORS = tuple(pal["team"])
    genome_navigator.BOOKMARK_COLORS = tuple(pal["bookmarks"])
    gene_editor._MINOR = pal["minor"]
    gene_editor._KIND_COLOR.update({"splice": pal["problem"], "minor": pal["minor"],
                                    "reads": pal["problem"], "cds": pal["problem"]}
                                   if name == COLORBLIND else
                                   {"splice": "#d7191c", "minor": pal["minor"],
                                    "reads": "#d7191c", "cds": "#d7191c"})
    return old


def map_bookmark_color(color: str, old: str, new: str) -> str:
    """A bookmark's colour from the ``old`` scheme's list as the same slot of ``new``
    (a colour the user picked by hand stays)."""
    src = [c.lower() for c in _PALETTES[old]["bookmarks"]]
    c = (color or "").lower()
    return _PALETTES[new]["bookmarks"][src.index(c)] if c in src else color


# ---- curation marks: the state is the shape, the colour only adds the verdict -----

# kind -> the shapes drawn, left to right
MARKS = {
    "approved": "o",                 # ○ green
    "problem": "x",                  # ✕ red: no read support, wrong splice site, …
    "approved_problem": "ox",        # red ✕ inside a green ○
    "review": "s",                   # □ needs review (and TBD)
    "minor": "s",                    # □ an alternative (GC-AG / AT-AC) splice site
    "isoform": "t",                  # △ the gene has other isoforms (transcripts)
    "star": "s",                     # □ violet: an alternative splice site or UTR (qian)
    "marked": "w",                   # ⚠ amber: marked a problem by hand, kept in the
                                     #   GFF3 from an earlier round (qian 2026-12-04)
    "none": ".",                     # not reviewed: a small grey dot
}


WARN_FILL, WARN_INK = "#f5b400", "#26292e"     # ⚠, the same in both schemes


def mark_color(shape: str, kind: str, ink: QColor | None = None) -> QColor:
    pal = colors()
    if shape == "o":
        return QColor(pal["approved"])
    if shape == "x":
        return QColor(pal["problem"])
    if shape == ".":
        return QColor("#9aa3ad")
    if shape == "w":
        return QColor(WARN_FILL)
    if shape == "*":
        return QColor(pal["minor"])      # violet, as the alternative-site tick (qian)
    if kind == "isoform":
        return QColor(pal["isoform"])
    if kind in ("minor", "star"):
        return QColor(pal["minor"])
    if _current == CLASSIC and kind == "review":
        return QColor(pal["review"])
    return QColor(ink) if ink is not None else QColor(pick("#3a3f47", "#c9ced6"))


def mark_width(kind: str, size: float) -> float:
    """How wide ``draw_mark`` draws ``kind`` at ``size`` (px)."""
    n = 1 if kind == "approved_problem" else len(MARKS.get(kind, "."))
    return n * size + (n - 1) * size * 0.35


def draw_mark(p: QPainter, kind: str, x: float, y: float, size: float = 9.0,
              ink: QColor | None = None) -> float:
    """Draw the curation mark ``kind`` with its top-left at (x, y), ``size`` px high.
    Returns its width. ``ink`` is the colour for the neutral shapes (□ △)."""
    shapes = MARKS.get(kind, ".")
    p.save()
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setBrush(Qt.BrushStyle.NoBrush)
    lw = max(1.2, size * 0.16)
    r = size / 2
    cx, cy = x + r, y + r
    if shapes == "ox":
        _shape(p, "o", cx, cy, r, mark_color("o", kind), lw)
        _shape(p, "x", cx, cy, r * 0.55, mark_color("x", kind), lw * 0.9)
        p.restore()
        return size
    for s in shapes:
        _shape(p, s, cx, cy, r, mark_color(s, kind, ink), lw)
        cx += size * 1.35
    p.restore()
    return mark_width(kind, size)


def _shape(p: QPainter, s: str, cx: float, cy: float, r: float, color: QColor,
           lw: float) -> None:
    pen = QPen(color, lw)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    p.setPen(pen)
    p.setBrush(Qt.BrushStyle.NoBrush)
    k = r - lw / 2
    if s == "o":
        p.drawEllipse(QPointF(cx, cy), k, k)
    elif s == "x":
        d = k * 0.8
        pen.setWidthF(lw * 1.2)
        p.setPen(pen)
        p.drawLine(QPointF(cx - d, cy - d), QPointF(cx + d, cy + d))
        p.drawLine(QPointF(cx + d, cy - d), QPointF(cx - d, cy + d))
    elif s == "w":                      # ⚠ a filled amber triangle with a dark "!"
        top, base = cy - k * 1.02, cy + k * 0.88
        p.setBrush(color)
        p.drawPolygon([QPointF(cx, top), QPointF(cx + k * 1.05, base),
                       QPointF(cx - k * 1.05, base)])
        ink = QPen(QColor(WARN_INK), max(1.0, lw * 0.95))
        ink.setCapStyle(Qt.PenCapStyle.RoundCap)
        p.setPen(ink)
        p.drawLine(QPointF(cx, top + k * 0.62), QPointF(cx, base - k * 0.62))
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(WARN_INK))
        p.drawEllipse(QPointF(cx, base - k * 0.3), lw * 0.55, lw * 0.55)
    elif s == "s":
        d = k * 0.82
        p.drawRect(QRectF(cx - d, cy - d, 2 * d, 2 * d))
    elif s == "t":
        p.drawPolygon([QPointF(cx, cy - k), QPointF(cx + k * 0.95, cy + k * 0.75),
                       QPointF(cx - k * 0.95, cy + k * 0.75)])
    elif s == "*":
        import math

        pts = []
        for i in range(10):             # a five-pointed star, point up
            rr = k * 1.05 if i % 2 == 0 else k * 0.45
            a = math.radians(-90 + 36 * i)
            pts.append(QPointF(cx + rr * math.cos(a), cy + rr * math.sin(a) + k * 0.08))
        p.drawPolygon(pts)
    else:
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(color)
        p.drawEllipse(QPointF(cx, cy), r * 0.45, r * 0.45)


def mark_kind(tag: str, problem: bool, minor_only: bool = False, *,
              isoforms: bool = False, star: bool = False, marked: bool = False) -> str:
    """The mark of a transcript (qian 2026-11-20), from its status and its checks:

    * approved: green ○, with the red ✕ inside (⊗) while an automatic check still
      fails, also when an edit after the approval made it fail;
    * amber ⚠ (``marked``): marked a problem by hand (the ✕ Problem button), saved in
      the GFF3, so it shows again when the file is opened after a round (qian
      2026-12-04); it wins over ✕;
    * red ✕ (``problem``): no read support, a splice site that is neither GT-AG nor
      GC-AG / AT-AC, or a CDS / start / stop problem;
    * violet □ (``star``): only an alternative splice site (GC-AG / AT-AC) or the UTR not
      right (✕ wins when both);
    * △ (``isoforms``): the gene has other isoforms;
    * grey dot: every other transcript (Needs review / TBD too).
    ``minor_only`` is kept for old callers and changes nothing."""
    done = tag in ("Approved", "Finished")
    if done:
        return "approved_problem" if problem or marked else "approved"
    if marked:
        return "marked"
    if problem:
        return "problem"
    if star:
        return "star"
    if isoforms:
        return "isoform"
    return "none"
