"""Menu bar entries shared by the window (qian 2026-12-13, plan "Menus and side panel"):
the menu bar is the complete index of the commands, and each side panel tab has a
menu of the same name (Browse: File and Tracks; Bookmarks; Display: View › Display;
Find: Edit › Find; Curate; Team).

This module holds the Edit menu, the navigation and Display / Appearance parts of
View, and the Team menu. The window keeps its own File, Tracks, Bookmarks and Help.
Every slot here is wrapped: a Qt slot must never raise (PySide 6.12 aborts)."""

from __future__ import annotations

import logging
import sys

from PySide6.QtGui import QAction, QGuiApplication, QKeySequence
from PySide6.QtWidgets import QComboBox, QMenu

log = logging.getLogger(__name__)


def _safe(fn):
    def run(*_a) -> None:
        try:
            fn()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("menu command")
    return run


def _panel(win):
    """The view in front (None for a blank tab or while closing)."""
    try:
        tab = win._tab()                                   # noqa: SLF001
        return tab.panel if tab is not None and not tab.blank else None
    except Exception:  # noqa: BLE001
        return None


def _action(win, text: str, slot, keys=(), tip: str = "") -> QAction:
    """A window action: its keys work everywhere in the window, also with the menu
    closed (the menus add these same actions)."""
    act = QAction(text, win)
    seqs = []
    for k in keys:
        seq = QKeySequence(k) if isinstance(k, QKeySequence.StandardKey) else k
        seq = seq if isinstance(seq, QKeySequence) else QKeySequence(seq)
        if not seq.isEmpty() and seq.toString() not in [s.toString() for s in seqs]:
            seqs.append(seq)
    if seqs:
        act.setShortcuts(seqs)
    if tip:
        act.setToolTip(tip)
    act.setMenuRole(QAction.MenuRole.NoRole)
    act.triggered.connect(_safe(slot))
    win.addAction(act)
    return act


# --------------------------------------------------------------------- the actions

def make_actions(win) -> dict[str, QAction]:
    """The window's keys for find, go to, zoom, back / forward and the side panel."""
    mac = sys.platform == "darwin"
    a: dict[str, QAction] = {}
    a["find_gene"] = _action(win, "Find gene…", lambda: find(win, sequence=False),
                             (QKeySequence("Ctrl+F"),),
                             "The Find tab, with the cursor in its search box")
    a["find_seq"] = _action(win, "Find sequence…", lambda: find(win, sequence=True),
                            (QKeySequence("Ctrl+Shift+F"),),
                            "The Find tab, searching the bases of the genome")
    a["goto"] = _action(win, "Go to position…", lambda: go_to_position(win),
                        (QKeySequence("Ctrl+L"),),
                        "The cursor in the position box (a place, a range or a gene)")
    a["zoom_in"] = _action(win, "Zoom in", lambda: _zoom(win, 1.5),
                           (QKeySequence(QKeySequence.StandardKey.ZoomIn),
                            QKeySequence("Ctrl+=")))
    a["zoom_out"] = _action(win, "Zoom out", lambda: _zoom(win, 0.66),
                            (QKeySequence(QKeySequence.StandardKey.ZoomOut),))
    a["fit"] = _action(win, "Show the whole sequence", lambda: _fit(win),
                       tip="As the Fit button, or a double-click on empty space")
    a["bases"] = _action(win, "Zoom to bases", lambda: _bases(win),
                         tip="Zoom in until every base is written as a letter")
    # ⌘[ / ⌘]: the window owns these keys (the view's own copies are gone, two
    # shortcuts on one key would cancel each other out)
    back = [QKeySequence("Ctrl+["), QKeySequence(QKeySequence.StandardKey.Back)]
    fwd = [QKeySequence("Ctrl+]"), QKeySequence(QKeySequence.StandardKey.Forward)]
    if mac:
        back.insert(1, QKeySequence("Meta+["))
        fwd.insert(1, QKeySequence("Meta+]"))
    a["back"] = _action(win, "Back", lambda: _nav(win, back=True), back,
                        "The previous place in view")
    a["forward"] = _action(win, "Forward", lambda: _nav(win, back=False), fwd,
                           "The next place in view")
    a["side"] = _action(win, "Hide side panel", lambda: _toggle_rail(win),
                        (QKeySequence("Ctrl+0"),))
    a["new_tab"] = _action(win, "New tab", lambda: win._new_tab_in(win.active_pane),
                           (QKeySequence("Ctrl+T"),), "A blank tab, as the + after the tabs")
    return a


def find(win, sequence: bool) -> None:
    panel = _panel(win)
    rail = getattr(panel, "_rail", None) if panel is not None else None
    if rail is None:
        return
    rail.show_page("find")
    rail.set_folded(False)
    combo = getattr(rail, "find_track", None)
    if isinstance(combo, QComboBox):
        from editbrowser.widgets.genome_navigator import FIND_SEQUENCE_NAME

        i = combo.findText(FIND_SEQUENCE_NAME)
        if sequence and i >= 0:
            combo.setCurrentIndex(i)
        elif not sequence and combo.currentText() == FIND_SEQUENCE_NAME:
            combo.setCurrentIndex(0)
    box = getattr(rail, "find_box", None)
    if box is not None:
        box.setFocus()
        box.selectAll()


def go_to_position(win) -> None:
    panel = _panel(win)
    if panel is not None:
        panel._nav_edit_range()                            # noqa: SLF001


def _zoom(win, factor: float) -> None:
    panel = _panel(win)
    if panel is not None and panel.canvas.model is not None:
        panel.canvas.zoom(factor, panel.canvas.view_middle_x())


def _fit(win) -> None:
    panel = _panel(win)
    if panel is not None and panel.canvas.model is not None:
        panel.canvas.fit()


def _bases(win) -> None:
    panel = _panel(win)
    c = panel.canvas if panel is not None else None
    if c is not None and c.model is not None:
        c.show_base(c.bp_at(c.label_w + c._data_w() / 2), zoom_to_letters=True)  # noqa: SLF001


def _nav(win, back: bool) -> None:
    panel = _panel(win)
    if panel is None or not panel._nav_mode_on():         # noqa: SLF001
        return
    (panel._nav_back if back else panel._nav_forward)()   # noqa: SLF001


def _toggle_rail(win) -> None:
    rail = win._front_rail()                                # noqa: SLF001
    if rail is not None:
        rail.set_folded(not rail.folded)


def _marked_or_view(panel):
    """(start, end, words) of the marked region, else of the view."""
    c = panel.canvas
    m = c.model
    if m is None:
        return None
    sel = c.region_sel
    if sel:
        return int(sel[0]), int(sel[1]), "marked region"
    span = c.visible_span()
    if span is None:
        return None
    return span[0], min(span[1], m.length), "view"


def _copy_region(win, reverse: bool) -> None:
    panel = _panel(win)
    got = _marked_or_view(panel) if panel is not None else None
    if got is None:
        return
    a, b, _w = got
    m = panel.canvas.model
    ref = m.reference or ""
    if not ref or b <= a:
        return
    where = f"{m.ref_id}:{a + 1}-{b}"
    if reverse:
        from editbrowser.backends.alignment_style import reverse_complement

        text = f">{where}(-)\n{reverse_complement(ref[a:b])}\n"
    else:
        text = f">{where}\n{ref[a:b]}\n"
    QGuiApplication.clipboard().setText(text)


# --------------------------------------------------------------------- Edit

def fill_edit_menu(win, menu: QMenu) -> None:
    """Edit: Undo / Redo (the gene edits), copying bases, Find and Go to."""
    menu.clear()
    panel = _panel(win)
    genes = getattr(panel, "genes", None) if panel is not None else None
    if genes is not None:
        try:
            genes._update_actions()                        # noqa: SLF001
        except Exception:  # noqa: BLE001
            pass
        menu.addAction(genes.actions["undo"])
        menu.addAction(genes.actions["redo"])
    else:
        for text in ("Undo", "Redo"):
            menu.addAction(text).setEnabled(False)
    menu.addSeparator()
    got = _marked_or_view(panel) if panel is not None else None
    words = got[2] if got else "view"
    copy = menu.addMenu("Copy sequence")
    ok = bool(got and got[1] > got[0] and panel.canvas.model.reference)
    copy.addAction(f"Of the {words}", _safe(lambda: _copy_region(win, False))).setEnabled(ok)
    copy.addAction(f"Reverse complement of the {words}",
                   _safe(lambda: _copy_region(win, True))).setEnabled(ok)
    copy.setEnabled(ok)
    menu.addSeparator()
    # window actions stay enabled (a greyed one would also lose its key until the
    # menu is opened again); with nothing to act on they do nothing
    acts = win.menu_actions
    for key in ("find_gene", "find_seq", "goto"):
        menu.addAction(acts[key])


# --------------------------------------------------------------------- View

def _combo_menu(menu: QMenu, title: str, combo) -> None:
    """A submenu with the choices of a side panel drop-down (the drop-down changes,
    so the panel and the menu always agree)."""
    sub = menu.addMenu(title)
    if not isinstance(combo, QComboBox):
        sub.setEnabled(False)
        return
    from editbrowser.widgets.common import menu_name

    sub.setToolTipsVisible(True)
    for i in range(combo.count()):
        text = combo.itemText(i)
        act = sub.addAction(menu_name(sub, text), _safe(lambda i=i: combo.setCurrentIndex(i)))
        if menu_name(sub, text) != text.replace("&", "&&"):
            act.setToolTip(text)                # the full name (qian 2026-12-14)
        act.setCheckable(True)
        act.setChecked(i == combo.currentIndex())


def _check_entry(menu: QMenu, box) -> None:
    act = menu.addAction(box.text())
    act.setCheckable(True)
    act.setChecked(box.isChecked())
    act.toggled.connect(_safe(lambda: box.setChecked(act.isChecked())))


def fill_view_navigation(win, menu: QMenu) -> None:
    """View: the side panel, then zoom and Back / Forward."""
    panel = _panel(win)
    rail = win._front_rail()                                # noqa: SLF001
    acts = win.menu_actions
    acts["side"].setText("Show side panel" if rail is not None and rail.folded
                         else "Hide side panel")
    menu.addAction(acts["side"])
    side = menu.addMenu("Side panel tabs")
    for act in win.rail_actions:
        side.addAction(act)
    menu.addSeparator()
    # the window's actions stay enabled, so their keys always work
    for key in ("zoom_in", "zoom_out", "fit", "bases"):
        menu.addAction(acts[key])
    marked = menu.addAction("Zoom to the marked region\tS",
                            _safe(lambda: _zoom_marked(win)))
    marked.setEnabled(bool(panel is not None and panel.canvas.region_sel))
    for key in ("back", "forward"):
        menu.addAction(acts[key])


def _zoom_marked(win) -> None:
    panel = _panel(win)
    if panel is None:
        return
    c = panel.canvas
    sel = c.region_sel
    if sel:
        c.show_range(int(sel[0]), int(sel[1]))


def fill_display_menu(win, menu: QMenu) -> None:
    """View › Display: the quick choices of the Display tab, and the tab itself."""
    panel = _panel(win)
    lp = getattr(panel, "layout_panel", None) if panel is not None else None
    if lp is None:
        menu.setEnabled(False)
        return
    _combo_menu(menu, "Gene labels", lp.label)
    _check_entry(menu, lp.arrows)
    _combo_menu(menu, "Coverage", lp.coverage_scale)
    _check_entry(menu, lp.hover_info)
    from editbrowser.widgets import genome_navigator as _gn

    dots = menu.addAction("Show bookmark dots")         # Genome list bars
    dots.setCheckable(True)
    dots.setChecked(_gn.bookmark_dots_shown())
    dots.toggled.connect(_safe(lambda: _gn.set_bookmark_dots_shown(dots.isChecked())))
    menu.addSeparator()
    c = panel.canvas
    rc = menu.addAction("Reverse complement")
    rc.setCheckable(True)
    rc.setChecked(bool(getattr(c, "seq_revcomp", False)))
    rc.toggled.connect(_safe(lambda: panel._set_sequence_rows(revcomp=rc.isChecked())))  # noqa: SLF001
    tr = menu.addMenu("Translation")
    for label, key in (("Off", "off"), ("Forward frames (+1, +2, +3)", "forward"),
                       ("Reverse frames (−1, −2, −3)", "reverse"),
                       ("All six frames", "all")):
        act = tr.addAction(label, _safe(lambda k=key: panel._set_sequence_rows(frames=k)))  # noqa: SLF001
        act.setCheckable(True)
        act.setChecked(getattr(c, "seq_frames", "off") == key)
    menu.addSeparator()
    menu.addAction("Display settings…", _safe(lambda: _show_tab(win, "display")))


def _show_tab(win, key: str) -> None:
    rail = win._front_rail()                                # noqa: SLF001
    if rail is not None:
        rail.show_page(key)
        rail.set_folded(False)


def fill_appearance_menu(win, menu: QMenu) -> None:
    """View › Appearance: the theme (its home is Settings) and the colours (their home
    is the Display tab); both places show the same choice."""
    from editbrowser.ui import palette
    from editbrowser.ui import theme_mode as tm

    now = tm.load_theme_mode()
    for label, key in tm.THEME_LABELS:
        act = menu.addAction(label, _safe(lambda k=key: _set_theme(k)))
        act.setCheckable(True)
        act.setChecked(key == now)
    menu.addSeparator()
    panel = _panel(win)
    lp = getattr(panel, "layout_panel", None) if panel is not None else None
    for key, text in palette.SCHEMES:
        act = menu.addAction(f"{text} colours",
                             _safe(lambda k=key: _set_scheme(lp, k)))
        act.setCheckable(True)
        act.setChecked(palette.current() == key)
        act.setEnabled(lp is not None)


def _set_theme(key: str) -> None:
    from editbrowser.ui import theme_mode as tm

    tm.switch_theme(key)
    from editbrowser.widgets import settings_window as sw

    for w in list(sw._OPEN):                               # noqa: SLF001
        try:
            w.sync()
        except RuntimeError:
            pass


def _set_scheme(lp, key: str) -> None:
    if lp is None:
        return
    i = lp.color_scheme.findData(key)
    if i >= 0:
        lp.color_scheme.setCurrentIndex(i)


# --------------------------------------------------------------------- Tracks

def add_density_menu(win, menu: QMenu) -> None:
    """Tracks › Density in the overview: the Browse tab's "Density of" choice."""
    panel = _panel(win)
    rail = getattr(panel, "_rail", None) if panel is not None else None
    _combo_menu(menu, "Density in the overview",
                getattr(rail, "density_track", None) if rail is not None else None)


# --------------------------------------------------------------------- Team

def fill_team_menu(win, menu: QMenu) -> None:
    """Team: the twin of the Team tab. Sync first, then the team's windows, you, the
    team's files, its settings and its export; Start / Join without a team."""
    menu.clear()
    panel = _panel(win)
    genes = getattr(panel, "genes", None) if panel is not None else None
    team = getattr(genes, "team", None) if genes is not None else None
    if team is None:
        for text in ("Start a team project…", "Join a team…"):
            menu.addAction(text).setEnabled(False)
        return
    team.fill_team_menu(menu)
