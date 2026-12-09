"""Drawing, hover, name column and right-click menu of a MAF alignment track
(``backends.maf_align.MafTrack``). Called from small hooks in genome_tracks_view.py
and contig_view.py.

One row per aligned species (the open genome is the reference and has no row):

* a bar where the species aligns, darker for higher identity (identity 60% or less
  is palest);
* a single grey line where the species has no bases (a gap inside an alignment, or an
  ``e`` line with status C), a double line where the bases between two aligned parts
  do not align (status I, n, T);
* from one pixel per base, bases that differ from the reference in their base colour;
  from ``LETTER_PPB`` pixels per base, the letters: differences bold in their base
  colour on a pale tint, matching bases grey (or a dot, track setting
  ``match_dots``);
* an orange tick where the species has bases the reference lacks (an insertion), from
  one pixel per base.

Colours: bases from ``common.NUCLEOTIDE_COLORS`` and the insertion from
``genome_tracks_view._INS``, both rebound by Display > Colours, so they are read at
paint time. The bars are neutral grey in both schemes.
"""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QImage, QPainter

from genomebrowser.backends import maf_align as ma

KIND_MAF = ma.KIND_MAF
ROW_H = 12            # one species row (Squished: SQUISH_H)
SQUISH_H = 5
TOP_PAD = 3           # above the first row
DEFAULT_ROWS = 12     # species shown before "⋯ N more rows" (Show all: every one)
LETTER_PPB = 7.0      # pixels per base from which letters are drawn
NOTE_H = 14
MIN_H = 34           # the name and note fit beside a track of one or two species

_BAR = {False: (47, 59, 76), True: (201, 209, 220)}       # light / dark theme
_LINE = {False: (125, 133, 144), True: (140, 148, 158)}


def is_maf(t) -> bool:
    return getattr(t, "kind", None) == KIND_MAF


def row_h(view, t) -> int:
    return SQUISH_H if t.settings.get("mode") == "squished" else ROW_H


def default_height(view, t) -> int:
    n = len(t.shown_species())
    if not t.settings.get("show_all"):
        n = min(n, int(t.settings.get("max_rows", DEFAULT_ROWS)))
    # room for the track name and its note beside the first rows
    return max(MIN_H, TOP_PAD + max(1, n) * row_h(view, t) + 2)


def rows_fit(view, t, h: int) -> int:
    return max(0, (h - TOP_PAD) // row_h(view, t))


def hidden_rows(view, t) -> int:
    return max(0, len(t.shown_species()) - rows_fit(view, t, view.rows_height(t)))


def note(view, t) -> str:
    m = view.model
    n = len(t.shown_species())
    text = f"{n:,} aligned species" if n != 1 else "1 aligned species"
    if m is not None and t.resolve(m.ref_id) is None:
        return "nothing on this sequence"
    span = view.visible_span() if m is not None else None
    if span is not None and span[1] - span[0] > ma.DETAIL_MAX:
        text += "; by block"
    return text


def label_rows(view, t, top: int, h: int, fm, name_line_h: int) -> list:
    """Species names beside their rows: (y0, y1, text, width)."""
    rh = row_h(view, t)
    if rh < 8:
        return []
    species = t.shown_species()
    rows = min(len(species), rows_fit(view, t, h - 6))
    out = []
    for r in range(rows):
        ya = top + TOP_PAD + r * rh - 1
        limit = view.label_w - 20 if ya > top + 3 * name_line_h + 12 \
            else int(view.label_w * 0.45)
        text = fm.elidedText(t.species_label(species[r]), Qt.TextElideMode.ElideMiddle,
                             limit)
        out.append((ya, ya + rh + 1, text, fm.horizontalAdvance(text)))
    return out


# --------------------------------------------------------------------------
# Painting
# --------------------------------------------------------------------------


def _columns(view, bp0: int, bp1: int, w: int):
    x0 = max(float(view.label_w), view.x_of(bp0))
    x1 = min(float(w), view.x_of(bp1))
    n = int(x1 - x0)
    if n <= 0:
        return None
    origin = view.x_of(0)
    ppb = float(view.ppb)
    a = max(0, int((x0 - origin) / ppb))
    b = int((x0 + n - origin) / ppb) + 1
    return x0, n, origin, ppb, a, b


def _note(view, p, top, w, text) -> None:
    pal = view.palette()
    p.setPen(pal.color(pal.ColorRole.Mid))
    p.drawText(QRectF(view.label_w + 6, top, w - view.label_w - 12, NOTE_H),
               Qt.AlignmentFlag.AlignVCenter, text)


def paint(view, p: QPainter, t, top: float, h: int, bp0: int, bp1: int, w: int) -> None:
    m = view.model
    if m is None:
        return
    if t.resolve(m.ref_id) is None:
        names = ", ".join(t.chrom_names()[:4])
        _note(view, p, top, w, f"No alignments of {m.ref_id} in this file"
              + (f" (it has {names}…)" if names else ""))
        return
    got = _columns(view, bp0, bp1, w)
    if got is None:
        return
    x0, n, origin, ppb, a, b = got
    species = t.shown_species()
    rh = row_h(view, t)
    rows = min(len(species), rows_fit(view, t, h))
    if rows <= 0:
        return
    pal = view.palette()
    dark = pal.color(pal.ColorRole.Base).lightness() < 128
    # bp at the left edge of each pixel column (and one past the last)
    edges = (x0 + np.arange(n + 1) - origin) / ppb
    detail = b - a <= ma.DETAIL_MAX
    region = t.region(m.ref_id, a, b) if detail else None
    over = None if detail else t.overview(m.ref_id, a, b)
    img = np.zeros((rows * rh, n, 4), dtype=np.uint8)
    letters = detail and ppb >= LETTER_PPB and rh >= 9
    from genomebrowser.widgets import common

    base_rgb = {ord(k): QColor(v).getRgb()[:3] for k, v in common.NUCLEOTIDE_COLORS.items()
                if len(k) == 1}
    for r in range(rows):
        sp = species[r]
        if detail:
            cols = _detail_columns(region.rows[sp], edges, ppb)
        else:
            cols = _overview_columns(over.get(sp), edges, n)
        _fill_row(img, r * rh, rh, cols, dark, base_rgb, mismatches=ppb >= 1 and detail,
                  letters=letters)
    data = np.ascontiguousarray(img)
    qimg = QImage(data.data, n, rows * rh, n * 4, QImage.Format.Format_RGBA8888)
    p.drawImage(QRectF(x0, top + TOP_PAD, n, rows * rh), qimg)
    if detail and ppb >= 1:
        _paint_insertions(view, p, t, region, species[:rows], top, rh, x0, n, origin, ppb)
    if letters:
        _paint_letters(view, p, region, species[:rows], top, rh, x0, n, origin, ppb, a, b,
                       dots=bool(t.settings.get("match_dots")), dark=dark)


def _detail_columns(sr: "ma.SpeciesRegion", edges: np.ndarray, ppb: float) -> dict:
    """Per pixel column: aligned share, identity, gap kinds, the mismatching base."""
    n = len(edges) - 1
    i0 = np.floor(edges[:-1]).astype(np.int64) - sr.a
    i1 = np.maximum(np.floor(edges[1:]).astype(np.int64) - sr.a, i0 + 1)
    size = len(sr.state)
    if ppb >= 1:
        mid = np.floor((edges[:-1] + edges[1:]) / 2).astype(np.int64) - sr.a
        ok = (mid >= 0) & (mid < size)
        idx = np.clip(mid, 0, max(0, size - 1))
        st = np.where(ok, sr.state[idx] if size else 0, ma.NONE)
        al = (st == ma.ALIGNED).astype(np.float32)
        match = np.where(ok, sr.match[idx] if size else False, False)
        base = np.where(ok & (st == ma.ALIGNED) & ~match, sr.base[idx] if size else 0, 0)
        return {"aligned": al, "ident": np.where(al > 0, match.astype(np.float32), 0),
                "gap": st == ma.GAP, "double": st == ma.DOUBLE, "base": base,
                "ident_shade": np.ones(n, dtype=np.float32)}
    # several bases per pixel: shares over each column
    lo = np.clip(i0, 0, size)
    hi = np.clip(i1, 0, size)
    al_c = np.concatenate([[0], np.cumsum(sr.state == ma.ALIGNED)])
    mt_c = np.concatenate([[0], np.cumsum(sr.match)])
    gp_c = np.concatenate([[0], np.cumsum(sr.state == ma.GAP)])
    db_c = np.concatenate([[0], np.cumsum(sr.state == ma.DOUBLE)])
    width = np.maximum(1, i1 - i0)
    n_al = al_c[hi] - al_c[lo]
    ident = np.where(n_al > 0, (mt_c[hi] - mt_c[lo]) / np.maximum(1, n_al), 0.0)
    n_gp = gp_c[hi] - gp_c[lo]
    n_db = db_c[hi] - db_c[lo]
    al = (n_al / width).astype(np.float32)
    return {"aligned": al, "ident": ident.astype(np.float32),
            "gap": (n_gp > 0) & (al < 0.5), "double": (n_db > 0) & (al < 0.5) & (n_gp == 0),
            "base": None, "ident_shade": None}


def _overview_columns(got, edges: np.ndarray, n: int) -> dict:
    """The same from the index: one bar per block, its identity as one value."""
    empty = np.zeros(n, dtype=np.float32)
    if got is None:
        return {"aligned": empty, "ident": empty, "gap": empty > 0, "double": empty > 0,
                "base": None, "ident_shade": None}
    rs, re_, ident, state = got
    bpp = float(edges[1] - edges[0]) if n else 1.0
    p0 = np.clip(np.floor((rs - edges[0]) / bpp).astype(np.int64), 0, n)
    p1 = np.clip(np.ceil((re_ - edges[0]) / bpp).astype(np.int64), 0, n)
    p1 = np.maximum(p1, np.minimum(p0 + 1, n))

    def paint_count(sel, weight=None):
        d = np.zeros(n + 1, dtype=np.float64)
        wv = np.ones(int(sel.sum())) if weight is None else weight[sel]
        np.add.at(d, p0[sel], wv)
        np.add.at(d, p1[sel], -wv)
        return np.cumsum(d[:-1])

    aligned = state == ma.ALIGNED
    known = aligned & (ident <= 100)
    cnt = paint_count(aligned)
    id_n = paint_count(known)
    id_sum = paint_count(known, ident.astype(np.float64) / 100.0)
    ident_px = np.where(id_n > 0, id_sum / np.maximum(1, id_n), 0.9)
    gap = paint_count(state == ma.GAP) > 0
    dbl = paint_count(state == ma.DOUBLE) > 0
    al = (cnt > 0).astype(np.float32)
    return {"aligned": al, "ident": ident_px.astype(np.float32), "gap": gap & (al == 0),
            "double": dbl & (al == 0) & ~gap, "base": None, "ident_shade": None}


def _fill_row(img, y0: int, rh: int, cols: dict, dark: bool, base_rgb: dict, *,
              mismatches: bool, letters: bool) -> None:
    bar = np.array(_BAR[dark], dtype=np.float32)
    line = np.array(_LINE[dark], dtype=np.uint8)
    al = cols["aligned"]
    # identity 60% or less is palest; the scale is steep near 100%, where most
    # alignments of related genomes lie
    shade = np.clip((cols["ident"] - 0.6) / 0.4, 0.0, 1.0) ** 1.5
    if cols["ident_shade"] is not None:
        shade = cols["ident_shade"]        # base level: a match is a full bar
    alpha = al * (0.22 + 0.78 * shade)
    if letters:
        alpha = np.where(al > 0, 0.14, 0.0)  # pale under the letters
    a8 = np.clip(alpha * 255, 0, 255).astype(np.uint8)
    pad = 1 if rh >= 6 else 0
    ys, ye = y0 + pad, y0 + rh - 1 if rh >= 4 else y0 + rh
    seg = img[ys:ye]
    seg[:, :, 0:3] = bar.astype(np.uint8)
    seg[:, :, 3] = a8[None, :]
    if mismatches and cols["base"] is not None:
        base = cols["base"]
        for code in np.unique(base[base > 0]).tolist():
            sel = base == code
            rgb = base_rgb.get(int(code), base_rgb.get(ord("N"), (240, 192, 0)))
            seg[:, sel, 0:3] = rgb
            seg[:, sel, 3] = 70 if letters else 255
    mid = y0 + rh // 2
    gap = cols["gap"]
    dbl = cols["double"]
    if gap.any():
        img[mid, gap, 0:3] = line
        img[mid, gap, 3] = 255
    if dbl.any():
        for y in ((mid - 2, mid + 1) if rh >= 8 else (mid - 1, mid + 1)):
            if y0 <= y < y0 + rh:
                img[y, dbl, 0:3] = line
                img[y, dbl, 3] = 255


def _paint_insertions(view, p, t, region, species, top, rh, x0, n, origin, ppb) -> None:
    from genomebrowser.widgets import genome_tracks_view as tv

    col = QColor(tv._INS)
    width = 2.0 if ppb >= 3 else 1.0
    for r, sp in enumerate(species):
        ins = region.rows[sp].ins
        if not ins:
            continue
        y = top + TOP_PAD + r * rh
        for pos in ins:
            x = origin + pos * ppb
            if x0 - 2 <= x <= x0 + n + 2:
                p.fillRect(QRectF(x - width / 2, y, width, rh - 1), col)


def _paint_letters(view, p, region, species, top, rh, x0, n, origin, ppb, a, b, *,
                   dots: bool, dark: bool) -> None:
    from genomebrowser.widgets import common

    font = QFont(p.font())
    font.setPointSize(8 if rh >= 12 else 7)
    bold = QFont(font)
    bold.setBold(True)
    pal = view.palette()
    plain = QColor(pal.color(pal.ColorRole.Mid) if not dark else QColor("#9aa3ad"))
    colors = {k: QColor(v) for k, v in common.NUCLEOTIDE_COLORS.items() if len(k) == 1}
    p.save()
    p.setClipRect(QRectF(x0, top, n, len(species) * rh + TOP_PAD + 2))
    for r, sp in enumerate(species):
        sr = region.rows[sp]
        y = top + TOP_PAD + r * rh
        lo, hi = max(a, sr.a), min(b, sr.b)
        if hi <= lo:
            continue
        sl = slice(lo - sr.a, hi - sr.a)
        st, base, match = sr.state[sl], sr.base[sl], sr.match[sl]
        for k in np.flatnonzero(st == ma.ALIGNED).tolist():
            ch = chr(int(base[k]))
            x = origin + (lo + k) * ppb
            cell = QRectF(x, y, ppb, rh - 1)
            if match[k]:
                p.setFont(font)
                p.setPen(plain)
                p.drawText(cell, Qt.AlignmentFlag.AlignCenter, "·" if dots else ch)
            else:
                p.setFont(bold)
                c = colors.get(ch)
                if c is None or c.lightness() > 200:
                    c = QColor(pal.color(pal.ColorRole.Text))
                p.setPen(c)
                p.drawText(cell, Qt.AlignmentFlag.AlignCenter, ch)
    p.restore()


# --------------------------------------------------------------------------
# Hover
# --------------------------------------------------------------------------


def hover(view, t, pos: QPointF, dy: float):
    m = view.model
    if m is None or t.resolve(m.ref_id) is None:
        return None
    rh = row_h(view, t)
    row = int((dy - TOP_PAD) // rh)
    species = t.shown_species()
    if dy < TOP_PAD or not 0 <= row < len(species):
        return None
    sp = species[row]
    bp = int(view.bp_at_pos(pos))
    lines = []
    try:
        got = t.describe(m.ref_id, sp, bp)
    except Exception:  # noqa: BLE001 - a broken block must not break the hover
        got = None
    if got:
        lines.extend(got)
    # an insertion tick within a few pixels
    reg = getattr(t, "_region", None)
    if reg is not None and view.ppb >= 1 and sp in reg.rows:
        ins = reg.rows[sp].ins
        slack = max(1, int(3 / max(view.ppb, 1e-9)))
        near = [q for q in range(bp - slack, bp + slack + 2) if q in ins]
        if near:
            q = min(near, key=lambda q: abs(q - bp - 0.5))
            lines.append(("Insertion", f"{ins[q]:,} bases before {q + 1:,}"))
    if not lines:
        return [("Species", t.species_label(sp)), ("Here", "no alignment")]
    lines.append(("Position", f"{bp + 1:,}"))
    return lines


# --------------------------------------------------------------------------
# Right-click menu
# --------------------------------------------------------------------------


def fill_menu(cv, menu, i: int) -> None:
    """Reference species, shown species, and how matching bases look."""
    t = cv.canvas.tracks[i]
    menu.addSection("Alignment")
    every = t.all_species()
    ref = t.ref_species
    sub = menu.addMenu("Reference species")
    auto = sub.addAction("Match the open genome (automatic)")
    auto.setCheckable(True)
    auto.setChecked(not t.settings.get("ref_species"))
    auto.triggered.connect(lambda: _set(cv, i, "ref_species", None))
    sub.addSeparator()
    for sp in every:
        act = sub.addAction(t.species_label(sp) if not sp.startswith("#")
                            else f"Row {sp[1:]}")
        act.setCheckable(True)
        act.setChecked(bool(t.settings.get("ref_species")) and sp == ref)
        act.triggered.connect(lambda _c=False, s=sp: _set(cv, i, "ref_species", s))
    show = menu.addMenu("Show species")
    hidden = set(t.settings.get("hidden_species") or ())
    for sp in every:
        if sp == ref:
            continue
        act = show.addAction(t.species_label(sp))
        act.setCheckable(True)
        act.setChecked(sp not in hidden)
        act.toggled.connect(lambda on, s=sp: _toggle_species(cv, i, s, bool(on)))
    act = menu.addAction("Matching bases as dots")
    act.setCheckable(True)
    act.setChecked(bool(t.settings.get("match_dots")))
    act.toggled.connect(lambda on: _set(cv, i, "match_dots", True if on else None))


def _set(cv, i: int, key: str, value) -> None:
    try:
        t = cv.canvas.tracks[i]
        if value is None:
            t.settings.pop(key, None)
        else:
            t.settings[key] = value
        t._region = None
        t._alias = {}
        cv.canvas._tracks_changed()
        cv._remember_tracks()
    except Exception:  # noqa: BLE001 - Qt slots must not raise
        pass


def _toggle_species(cv, i: int, sp: str, on: bool) -> None:
    t = cv.canvas.tracks[i]
    hidden = [s for s in (t.settings.get("hidden_species") or ()) if s != sp]
    if not on:
        hidden.append(sp)
    _set(cv, i, "hidden_species", hidden or None)


def file_filter() -> str:
    return "*.maf *.maf.gz *.maf.bgz"
