"""ChIP-seq / ATAC-seq / CUT&RUN extras for signal and peak tracks.

Signal tracks (bigWig, bedGraph):
- shared autoscale: tracks with the same ``scale_group`` setting are scaled to the
  highest value any of them has in view ("all" = every signal track that chose
  "Autoscale with all signal tracks"), so treatment and input read on one axis;
- overlay: ``overlay`` (the path of another signal track in the view) draws that
  track's values as a line over the bars, e.g. the input / control over the
  treatment, and its value joins the hover card.

Peak tracks (``backends.peaks.PeakTrack``): the peak colour of the current colour
scheme, weak peaks lighter (by signal, score, q- or p-value) and a mark at each
summit.

Drawing code calls these from ``genome_tracks_view``; menus from ``contig_view``.
Everything here is drawing or a menu, so nothing raises into a Qt handler: a
failure leaves the plain track.
"""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QRectF
from PySide6.QtGui import QColor

from genomebrowser.backends import genome_tracks as gt
from genomebrowser.widgets.common import menu_name

ALL = "all"

# per colour scheme (Display > Colours); blue peaks and an orange control line are
# told apart with every kind of colour blindness
_COLORS = {
    "classic": {"peak": "#1f4e79", "overlay": "#e07b00", "summit": "#ffd23f",
                "summit_edge": "#1a1a1a"},
    "colorblind": {"peak": "#0072b2", "overlay": "#d55e00", "summit": "#f0e442",
                   "summit_edge": "#000000"},
}


def _scheme() -> dict:
    try:
        from genomebrowser.ui import palette

        return _COLORS.get(palette.current(), _COLORS["classic"])
    except Exception:  # noqa: BLE001 - palette not set up (tests, scripts)
        return _COLORS["classic"]


def peak_color() -> QColor:
    return QColor(_scheme()["peak"])


def overlay_color() -> QColor:
    return QColor(_scheme()["overlay"])


# ---------------------------------------------------------------- peaks


def is_peak_track(t) -> bool:
    return getattr(t, "format", "") == "peaks"


def shaded(color: QColor, it, base: QColor) -> QColor:
    """``color`` for a peak of strength ``info['_shade']`` (0..1): the weakest a
    quarter of the way from the background, the strongest the full colour."""
    s = it.info.get("_shade")
    if s is None or s >= 1.0:
        return color
    w = 0.25 + 0.75 * max(0.0, float(s))
    return QColor(round(base.red() + (color.red() - base.red()) * w),
                  round(base.green() + (color.green() - base.green()) * w),
                  round(base.blue() + (color.blue() - base.blue()) * w))


def paint_summit(p, it, x_of, y: float, body_h: float) -> None:
    """A short bright bar with a dark edge at the peak's summit (readable on light
    and dark peaks), when the peak is wide enough on screen to hold it."""
    s = it.info.get("_summit")
    if s is None:
        return
    x0, x1 = x_of(it.start), x_of(it.end)
    if x1 - x0 < 5:
        return
    c = _scheme()
    x = x_of(s + 0.5)
    p.fillRect(QRectF(x - 2, y, 4, body_h + 2), QColor(c["summit_edge"]))
    p.fillRect(QRectF(x - 1, y + 1, 2, body_h), QColor(c["summit"]))


# ---------------------------------------------------------------- shared scale, overlay


def _signal_tracks(view) -> list:
    return [x for x in getattr(view, "tracks", ()) if x.kind == gt.KIND_SIGNAL]


def group_members(view, t) -> list:
    """The other signal tracks that share ``t``'s autoscale."""
    g = t.settings.get("scale_group")
    if not g:
        return []
    return [x for x in _signal_tracks(view) if x is not t and x.settings.get("scale_group") == g]


def overlay_track(view, t):
    """The signal track drawn over ``t`` as a line, or None."""
    want = t.settings.get("overlay")
    if not want:
        return None
    for x in _signal_tracks(view):
        if x is not t and str(x.path) == str(want):
            return x
    return None


def _values(view, x, ref_id: str, a: int, b: int, n: int):
    """``x.signal`` for a window, remembered for the draw (each track is read once
    even when several tracks share its scale)."""
    memo = view.__dict__.setdefault("_sx_memo", {})
    key = (id(x), str(x.path), ref_id, int(a), int(b), int(n))
    got = memo.get(key, ...)
    if got is ...:
        if len(memo) > 96:
            memo.clear()
        try:
            fn = getattr(view, "_signal_values", None)   # kept tiles while scrolling
            got = fn(x, ref_id, a, b, n) if fn is not None else x.signal(ref_id, a, b, n)
        except Exception:  # noqa: BLE001 - a broken file draws nothing
            got = None
        memo[key] = got
    return got


def scale_values(view, t, vals, a: int, b: int, n: int):
    """The values ``t``'s autoscale is fitted to: its own, its overlay's, and those
    of the tracks (and their overlays) sharing its scale."""
    try:
        m = view.model
        if m is None:
            return vals
        others = []
        ov = overlay_track(view, t)
        if ov is not None:
            others.append(ov)
        for x in group_members(view, t):
            others.append(x)
            ov2 = overlay_track(view, x)
            if ov2 is not None and ov2 is not t:
                others.append(ov2)
        if not others:
            return vals
        parts = [np.asarray(vals, dtype=np.float32)] if vals is not None else []
        for x in others:
            got = _values(view, x, m.ref_id, a, b, n)
            if got is not None and len(got):
                parts.append(np.asarray(got, dtype=np.float32))
        return np.concatenate(parts) if parts else vals
    except Exception:  # noqa: BLE001 - fall back to the track's own scale
        return vals


def paint_overlay(view, p, t, x0: float, a: int, b: int, n: int, to_y) -> None:
    """The overlay track's values as a step line over ``t``'s bars (gaps where it
    has no data). ``to_y(values)`` maps values to y on ``t``'s axis."""
    try:
        ov = overlay_track(view, t)
        if ov is None or view.model is None:
            return
        vals = _values(view, ov, view.model.ref_id, a, b, n)
        if vals is None or not len(vals):
            return
        from PySide6.QtCore import QPointF, Qt
        from PySide6.QtGui import QPen, QPolygonF

        vals = np.asarray(vals, dtype=np.float64)
        has = np.isfinite(vals)
        ys = to_y(np.where(has, vals, 0.0))
        pen = QPen(overlay_color(), 1.5)
        pen.setJoinStyle(Qt.PenJoinStyle.MiterJoin)
        p.setPen(pen)
        p.setBrush(Qt.BrushStyle.NoBrush)
        idx = np.flatnonzero(np.diff(np.concatenate(([0], has.view(np.int8), [0]))))
        for r0, r1 in zip(idx[::2].tolist(), idx[1::2].tolist()):
            pts = []
            for i, y in enumerate(ys[r0:r1].tolist(), start=r0):
                pts.append(QPointF(x0 + i, y))
                pts.append(QPointF(x0 + i + 1, y))
            p.drawPolyline(QPolygonF(pts))
    except Exception:  # noqa: BLE001 - the bars stay drawn without the line
        return


def overlay_hover(view, t, a: int, b: int) -> str | None:
    """'<overlay name>: value' under the pointer, or None."""
    try:
        ov = overlay_track(view, t)
        if ov is None or view.model is None:
            return None
        got = ov.signal(view.model.ref_id, a, b, 1)
        if got is None or not len(got) or not np.isfinite(got[0]):
            return f"{ov.name}: no value"
        v = float(got[0])
        return f"{ov.name}: {v:,.0f}" if abs(v) >= 100 else f"{ov.name}: {v:.4g}"
    except Exception:  # noqa: BLE001
        return None


def name_note(t) -> str:
    """Extra words for the track's note in the name column."""
    bits = []
    if t.settings.get("scale_group") and t.settings.get("range_max") is None:
        bits.append("shared scale")
    return ", ".join(bits)


# ---------------------------------------------------------------- menus (contig_view)


def fill_range_menu(panel, rng, i: int) -> None:
    """Data range submenu of a signal track: its own autoscale, shared with every
    signal track, shared with chosen tracks, or a fixed range."""
    tracks = panel.canvas.tracks
    t = tracks[i]
    fixed = t.settings.get("range_max") is not None
    group = t.settings.get("scale_group")
    act = rng.addAction("Autoscale to the view", lambda: set_autoscale(panel, i, None))
    act.setCheckable(True)
    act.setChecked(not fixed and not group)
    act = rng.addAction("Autoscale with all signal tracks",
                        lambda: set_autoscale(panel, i, ALL))
    act.setCheckable(True)
    act.setChecked(not fixed and group == ALL)
    others = [(k, x) for k, x in enumerate(tracks) if x.kind == gt.KIND_SIGNAL and k != i]
    sub = rng.addMenu("Autoscale together with")
    sub.setEnabled(bool(others))
    for k, x in others:
        a = sub.addAction(menu_name(sub, x.name), lambda k=k: join_scale(panel, i, k))
        a.setToolTip(x.name)
        a.setCheckable(True)
        a.setChecked(not fixed and bool(group) and x.settings.get("scale_group") == group)
    act = rng.addAction("Set range…", lambda: panel._ask_signal_range(i))
    act.setCheckable(True)
    act.setChecked(fixed)


def fill_overlay_menu(panel, menu, i: int) -> None:
    """Overlay submenu: draw another signal track (input / control) as a line."""
    tracks = panel.canvas.tracks
    t = tracks[i]
    cur = str(t.settings.get("overlay") or "")
    sub = menu.addMenu("Overlay a control")
    act = sub.addAction("None", lambda: set_overlay(panel, i, None))
    act.setCheckable(True)
    act.setChecked(not cur)
    others = [x for k, x in enumerate(tracks) if x.kind == gt.KIND_SIGNAL and k != i]
    if others:
        sub.addSeparator()
    for x in others:
        a = sub.addAction(menu_name(sub, x.name), lambda x=x: set_overlay(panel, i, str(x.path)))
        a.setToolTip(x.name)
        a.setCheckable(True)
        a.setChecked(cur == str(x.path))


def fill_peak_menu(panel, menu, i: int) -> None:
    """Peak track: what weak and strong peaks are shaded by."""
    from genomebrowser.backends.peaks import SHADE_CHOICES

    t = panel.canvas.tracks[i]
    cur = t.shade_by()
    sub = menu.addMenu("Shade peaks by")
    for value, label in SHADE_CHOICES:
        a = sub.addAction(label, lambda v=value: set_shade(panel, i, v))
        a.setCheckable(True)
        a.setChecked(cur == value)
        a.setEnabled(value == "none" or t.has(value))
    menu.addSeparator()


def _changed(panel) -> None:
    panel.canvas._tracks_changed()
    panel._remember_tracks()


def set_autoscale(panel, i: int, group: str | None) -> None:
    """Autoscale the menu's tracks on their own (``None``) or in ``group``. "all"
    puts every signal track in the shared scale."""
    try:
        tracks = panel.canvas.tracks
        targets = panel._menu_targets(i)
        if group == ALL:
            targets = [k for k, x in enumerate(tracks) if x.kind == gt.KIND_SIGNAL]
        for k in targets:
            s = tracks[k].settings
            s.pop("range_min", None)
            s.pop("range_max", None)
            if group:
                s["scale_group"] = group
            else:
                s.pop("scale_group", None)
        _changed(panel)
    except Exception:  # noqa: BLE001 - a menu action must not raise
        return


def join_scale(panel, i: int, k: int) -> None:
    """Share the autoscale of the menu's tracks with track ``k`` (its group, or a new
    one for both)."""
    try:
        tracks = panel.canvas.tracks
        other = tracks[k]
        group = other.settings.get("scale_group")
        if not group:
            used = {x.settings.get("scale_group") for x in tracks}
            n = 1
            while f"g{n}" in used:
                n += 1
            group = f"g{n}"
        for j in set(panel._menu_targets(i)) | {k}:
            s = tracks[j].settings
            s.pop("range_min", None)
            s.pop("range_max", None)
            s["scale_group"] = group
        _changed(panel)
    except Exception:  # noqa: BLE001
        return


def set_overlay(panel, i: int, path: str | None) -> None:
    try:
        for j in panel._menu_targets(i):
            t = panel.canvas.tracks[j]
            if t.kind != gt.KIND_SIGNAL or (path and str(t.path) == path):
                continue
            if path:
                t.settings["overlay"] = path
            else:
                t.settings.pop("overlay", None)
        _changed(panel)
    except Exception:  # noqa: BLE001
        return


def set_shade(panel, i: int, value: str) -> None:
    try:
        for j in panel._menu_targets(i):
            t = panel.canvas.tracks[j]
            if is_peak_track(t):
                t.settings["shade_by"] = value
                t.shade()
        _changed(panel)
    except Exception:  # noqa: BLE001
        return


def peak_file_names() -> str:
    """File dialog patterns for peak files."""
    return "*.narrowPeak *.broadPeak *.gappedPeak"

