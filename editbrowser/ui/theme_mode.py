"""Application theme (light/dark) built on Fusion + QPalette.

Default look (what forks should see):
  1. Qt "Fusion" style  -> consistent chrome on macOS / Windows / Linux
  2. Fusion QPalette    -> light/dark colours
  3. MainWindow QSS     -> accents in ``editbrowser.ui.theme`` on top of that

Optional flat theme: set env ``REPEATVIEWER_USE_QDARKTHEME=1`` and install
``pyqtdarktheme-fork`` — not used by default so installs match across machines.

Corners are always rounded (no sharp option).
"""

from __future__ import annotations

import os
import re

from PySide6.QtCore import QEvent, QObject, Qt, QSettings
from PySide6.QtGui import QColor, QGuiApplication, QPalette
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QComboBox,
    QMenu,
    QProxyStyle,
    QStyle,
    QStyledItemDelegate,
    QStyleFactory,
    QWidget,
)

THEME_SETTINGS_GROUP = "appearance"
DEFAULT_THEME_MODE = "auto"
THEME_MODES = ("auto", "light", "dark")
THEME_LABELS = (("Same as system", "auto"), ("Light", "light"), ("Dark", "dark"))

# The colour of the panels (side panel, top bar, name column, every window and dialog;
# the track area stays white, or the dark base in dark mode). qian 2026-12-11: a few
# chosen tones rather than a colour picker, so text, lines and fields always read well.
# key -> (label, window colour, edge colour for fields and hairlines)
LIGHT_TONES = {
    "white": ("White", "#ffffff", "#dadde2"),
    "warm": ("Warm white", "#faf8f3", "#dedad1"),
    "cool": ("Cool grey", "#edf1f6", "#d3d9e1"),
    "grey": ("Grey", "#f0f0f0", "#d7d7d7"),        # the panels until December 2026
}
DARK_TONES = {
    "graphite": ("Graphite", "#2b2d31", "#45484e"),
    "charcoal": ("Charcoal", "#2d2d2d", "#474747"),   # Fusion's dark grey (RepeatViewer)
    "black": ("Near black", "#1c1d20", "#3a3c41"),
}
DEFAULT_LIGHT_TONE = "white"
DEFAULT_DARK_TONE = "black"

DEFAULT_ACCENT_COLOR = "#3d6ea8"
DEFAULT_CORNER_SHAPE = "rounded"
CORNER_SHAPES = ("rounded", "sharp")
CORNER_LABELS = (("Rounded", "rounded"), ("Sharp", "sharp"))


def load_theme_mode() -> str:
    s = QSettings()
    s.beginGroup(THEME_SETTINGS_GROUP)
    value = str(s.value("theme_mode", DEFAULT_THEME_MODE))
    s.endGroup()
    return value if value in THEME_MODES else DEFAULT_THEME_MODE


def save_theme_mode(mode: str) -> None:
    if mode not in THEME_MODES:
        mode = DEFAULT_THEME_MODE
    s = QSettings()
    s.beginGroup(THEME_SETTINGS_GROUP)
    s.setValue("theme_mode", mode)
    s.endGroup()


def load_tone(dark: bool) -> str:
    key, table, default = (("dark_tone", DARK_TONES, DEFAULT_DARK_TONE) if dark
                           else ("light_tone", LIGHT_TONES, DEFAULT_LIGHT_TONE))
    s = QSettings()
    value = str(s.value(f"{THEME_SETTINGS_GROUP}/{key}", default) or default)
    return value if value in table else default


def save_tone(dark: bool, tone: str) -> None:
    table = DARK_TONES if dark else LIGHT_TONES
    if tone in table:
        QSettings().setValue(f"{THEME_SETTINGS_GROUP}/{'dark_tone' if dark else 'light_tone'}",
                             tone)


def concrete_mode(mode: str | None = None) -> str:
    """'light' or 'dark': the saved (or given) mode with Same as system worked out."""
    mode = mode if mode in THEME_MODES else load_theme_mode()
    return _resolve_os_theme() if mode == "auto" else mode


def _valid_hex(value: str) -> bool:
    if not isinstance(value, str) or not value.startswith("#") or len(value) != 7:
        return False
    try:
        int(value[1:], 16)
    except ValueError:
        return False
    return True


def load_accent_color() -> str:
    s = QSettings()
    s.beginGroup(THEME_SETTINGS_GROUP)
    value = str(s.value("accent_color", DEFAULT_ACCENT_COLOR))
    s.endGroup()
    return value if _valid_hex(value) else DEFAULT_ACCENT_COLOR


def save_accent_color(value: str) -> None:
    if not _valid_hex(value):
        value = DEFAULT_ACCENT_COLOR
    s = QSettings()
    s.beginGroup(THEME_SETTINGS_GROUP)
    s.setValue("accent_color", value)
    s.endGroup()


def load_corner_shape() -> str:
    """Always rounded — sharp corners are no longer offered."""
    return DEFAULT_CORNER_SHAPE


def save_corner_shape(value: str) -> None:
    s = QSettings()
    s.beginGroup(THEME_SETTINGS_GROUP)
    s.setValue("corner_shape", DEFAULT_CORNER_SHAPE)
    s.endGroup()
    del value


_APP_STYLE = None


# Popups drawn by the stylesheet with rounded corners (theme.py). Their window must be
# transparent or the corners stay square behind the rounded border.
_ROUNDED_POPUP_CLASSES = ("QComboBoxPrivateContainer", "QTipLabel")
_ROUNDED_POPUP_NAMES = ("previewScaleSliderPopup",)
POPUP_RADIUS = 8

# Completer lists are stand-alone popup views the app stylesheet can't single out,
# so they get this sheet directly. The rounded panel behind them is painted by
# _POPUP_PAINTER; the list itself is transparent on top.
_POPUP_LIST_CSS = (
    "QAbstractItemView { background: transparent; border: none; padding: 5px;"
    " outline: 0; }"
    "QAbstractItemView::item { padding: 3px 8px; border-radius: 5px; min-height: 18px; }"
    "QAbstractItemView::item:selected { background: palette(highlight);"
    " color: palette(highlighted-text); }"
)


def paint_rounded_popup(widget) -> None:
    """Background for a hand-made popup frame: rounded, base colour, hairline border."""
    from PySide6.QtCore import QRectF
    from PySide6.QtGui import QPainter, QPen

    p = QPainter(widget)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    # app palette: a popup list's own stylesheet ('transparent') overrides its palette
    pal = QApplication.palette()
    p.setPen(QPen(pal.color(pal.ColorRole.Midlight), 1))
    p.setBrush(pal.color(pal.ColorRole.Base))
    p.drawRoundedRect(QRectF(widget.rect()).adjusted(0.5, 0.5, -0.5, -0.5),
                      POPUP_RADIUS, POPUP_RADIUS)
    p.end()


class _PopupPainter(QObject):
    """Paints the rounded panel for popup windows whose own painting is square: the
    combo-box list container (Fusion draws a square frame there) and completer lists."""

    def eventFilter(self, obj, event) -> bool:  # noqa: N802 (Qt API)
        if event.type() == QEvent.Type.Paint and isinstance(obj, QWidget):
            paint_rounded_popup(obj)
            return True
        return False


_POPUP_PAINTER: _PopupPainter | None = None


def _popup_painter() -> _PopupPainter:
    """One shared painter, owned by the application so Qt deletes it with the app
    (a module-level QObject outliving QApplication crashed Python at exit)."""
    global _POPUP_PAINTER
    try:
        from shiboken6 import isValid

        alive = _POPUP_PAINTER is not None and isValid(_POPUP_PAINTER)
    except Exception:  # noqa: BLE001
        alive = _POPUP_PAINTER is not None
    if not alive:
        _POPUP_PAINTER = _PopupPainter(QApplication.instance())
    return _POPUP_PAINTER


class _MenuStyle(QProxyStyle):
    """Fusion, with every popup (menus, combo-box lists, tooltips, completer lists, the
    preview zoom slider) on a transparent window, so the stylesheet's rounded corners
    show. One look for all popups across the app."""

    SUBMENU_DELAY_MS = 30      # a submenu opens this soon after its item is hovered

    def styleHint(self, hint, option=None, widget=None, returnData=None):  # noqa: N802
        if hint == QStyle.StyleHint.SH_Menu_SubMenuPopupDelay:
            return self.SUBMENU_DELAY_MS
        return super().styleHint(hint, option, widget, returnData)

    def polish(self, target):  # Qt override: QWidget, QPalette or QApplication
        if isinstance(target, QWidget):
            rounded = (
                isinstance(target, QMenu)
                or type(target).__name__ in _ROUNDED_POPUP_CLASSES
                or target.metaObject().className() in _ROUNDED_POPUP_CLASSES
                or target.objectName() in _ROUNDED_POPUP_NAMES
            )
            if (not rounded and isinstance(target, QAbstractItemView)
                    and target.isWindow()
                    and target.windowType() == Qt.WindowType.Popup):
                # QCompleter list: a stand-alone popup view
                rounded = True
                if not target.styleSheet():
                    target.setStyleSheet(_POPUP_LIST_CSS)
                target.installEventFilter(_popup_painter())
            if isinstance(target, QComboBox):
                # The internal combo delegates ignore the stylesheet's rounded item
                # highlight; the standard one follows it. Custom delegates are kept.
                name = target.itemDelegate().metaObject().className()
                if name in ("QComboMenuDelegate", "QComboBoxDelegate"):
                    target.setItemDelegate(QStyledItemDelegate(target))
            if target.metaObject().className() == "QComboBoxPrivateContainer":
                target.installEventFilter(_popup_painter())
            if rounded and not target.testAttribute(
                    Qt.WidgetAttribute.WA_TranslucentBackground):
                target.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground, True)
        return super().polish(target)


def apply_theme(mode: str | None = None) -> None:
    """Apply the theme to the current QApplication.

    Safe to call at startup and again whenever the setting changes.
    """
    if mode is None:
        mode = load_theme_mode()
    if mode not in THEME_MODES:
        mode = DEFAULT_THEME_MODE

    app = QApplication.instance()
    if app is None:
        return

    global _APP_STYLE
    if _APP_STYLE is None or app.style() is not _APP_STYLE:
        fusion = QStyleFactory.create("Fusion")
        if fusion is not None:
            _APP_STYLE = _MenuStyle(fusion)
            app.setStyle(_APP_STYLE)

    _apply_color_scheme(mode)
    concrete = _resolve_os_theme() if mode == "auto" else mode
    from editbrowser.ui import palette as _inks

    _inks.set_dark(concrete == "dark")

    # Default: Fusion palette (stable look for all platforms / forks).
    # Opt-in flat theme only when explicitly requested.
    use_qdark = os.environ.get("REPEATVIEWER_USE_QDARKTHEME", "").strip().lower() in {
        "1",
        "true",
        "yes",
        "on",
    }
    if use_qdark:
        try:
            import qdarktheme
        except ImportError:
            use_qdark = False
        else:
            _patch_qdarktheme_icon_engine()
            qdarktheme.setup_theme(
                concrete,
                corner_shape="rounded",
                custom_colors={"primary": load_accent_color()},
            )
            _repolish(app)
            return

    _apply_fusion_palette(app, concrete)
    _repolish(app)


def _apply_fusion_palette(app: QApplication, concrete: str) -> None:
    """Dark/light Fusion palette when pyqtdarktheme is not installed."""
    palette = QPalette()
    accent = QColor(load_accent_color())
    dark = concrete == "dark"
    _label, tone, edge = (DARK_TONES if dark else LIGHT_TONES)[load_tone(dark)]
    window, edge = QColor(tone), QColor(edge)
    if dark:
        base = QColor(window).darker(118)          # the track area: a step deeper
        alt = QColor(window).lighter(112)
        text = QColor(224, 224, 226)
        disabled = QColor(127, 127, 127)
        mid = QColor(edge).lighter(115)
        highlight = accent
        highlighted_text = QColor(255, 255, 255)
        button = alt
        link = accent.lighter(130)
        placeholder = QColor(150, 154, 160)
    else:
        base = QColor(255, 255, 255)
        # a white panel still needs its fields and alternate rows to show
        alt = QColor(window).darker(103) if window.lightness() > 250 else \
            QColor(window).lighter(103)
        text = QColor(33, 33, 33)
        disabled = QColor(160, 160, 160)
        mid = QColor(edge).darker(108)
        highlight = accent
        highlighted_text = QColor(255, 255, 255)
        button = window
        link = accent.darker(110)
        placeholder = QColor(140, 140, 140)

    palette.setColor(QPalette.ColorRole.Window, window)
    palette.setColor(QPalette.ColorRole.WindowText, text)
    palette.setColor(QPalette.ColorRole.Base, base)
    palette.setColor(QPalette.ColorRole.AlternateBase, alt)
    palette.setColor(QPalette.ColorRole.ToolTipBase, base)
    palette.setColor(QPalette.ColorRole.ToolTipText, text)
    palette.setColor(QPalette.ColorRole.Text, text)
    palette.setColor(QPalette.ColorRole.Button, button)
    palette.setColor(QPalette.ColorRole.ButtonText, text)
    palette.setColor(QPalette.ColorRole.BrightText, QColor(255, 255, 255))
    palette.setColor(QPalette.ColorRole.Link, link)
    palette.setColor(QPalette.ColorRole.Highlight, highlight)
    palette.setColor(QPalette.ColorRole.HighlightedText, highlighted_text)
    palette.setColor(QPalette.ColorRole.PlaceholderText, placeholder)
    palette.setColor(QPalette.ColorRole.Mid, mid)
    palette.setColor(QPalette.ColorRole.Midlight, edge)
    palette.setColor(QPalette.ColorRole.Dark, mid)
    palette.setColor(QPalette.ColorRole.Light, window.lighter(110))
    palette.setColor(QPalette.ColorRole.Shadow, QColor(20, 20, 20))
    palette.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Text, disabled)
    palette.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.WindowText, disabled)
    palette.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.ButtonText, disabled)
    app.setPalette(palette)


def _patch_qdarktheme_icon_engine() -> None:
    """Work around a pyqtdarktheme bug: its SvgIconEngine.pixmap() builds a
    QPainter on a zero-size pixmap (during layout/resize) and never ends it,
    spamming 'QPainter not active' errors and rendering some icons — notably the
    QToolBar overflow chevron — empty. Guard zero sizes and close the painter.
    """
    try:
        from qdarktheme._icon.icon_engine import SvgIconEngine
    except Exception:
        return
    if getattr(SvgIconEngine, "_editbrowser_patched", False):
        return

    from PySide6.QtCore import QPoint, QRect, Qt
    from PySide6.QtGui import QImage, QPainter, QPixmap

    def pixmap(self, size, mode, state):
        min_size = min(size.width(), size.height())
        if min_size <= 0:
            return QPixmap()
        size.setWidth(min_size)
        size.setHeight(min_size)
        image = QImage(size, QImage.Format.Format_ARGB32)
        image.fill(Qt.GlobalColor.transparent)
        result = QPixmap.fromImage(image)
        painter = QPainter(result)
        try:
            self.paint(painter, QRect(QPoint(0, 0), size), mode, state)
        finally:
            painter.end()
        return result

    SvgIconEngine.pixmap = pixmap
    SvgIconEngine._editbrowser_patched = True


def _resolve_os_theme() -> str:
    """Return 'dark' or 'light' for the current OS appearance (for 'auto')."""
    hints = QGuiApplication.styleHints()
    scheme = hints.colorScheme() if hasattr(hints, "colorScheme") else None
    if scheme == Qt.ColorScheme.Dark:
        return "dark"
    if scheme == Qt.ColorScheme.Light:
        return "light"
    try:
        import darkdetect

        return "dark" if darkdetect.isDark() else "light"
    except Exception:
        return "dark"


def _apply_color_scheme(mode: str) -> None:
    """Drive Qt's colour-scheme hint (Qt 6.8+) so native chrome follows the theme."""
    hints = QGuiApplication.styleHints()
    if not hasattr(hints, "setColorScheme"):
        return
    if mode == "light":
        hints.setColorScheme(Qt.ColorScheme.Light)
    elif mode == "dark":
        hints.setColorScheme(Qt.ColorScheme.Dark)
    else:  # auto -> follow the operating system
        hints.unsetColorScheme()


def _repolish(app: QApplication) -> None:
    from PySide6.QtWidgets import QWidget

    for widget in app.allWidgets():
        try:
            style = widget.style()
            style.unpolish(widget)
            style.polish(widget)
            # Call the base QWidget.update() explicitly: some custom widgets
            # shadow update() with a different signature (e.g. progress panels).
            QWidget.update(widget)
        except Exception:
            continue


# ---------------------------------------------------------------- live switching


def switch_theme(mode: str | None = None, *, save: bool = True) -> None:
    """Settings > Theme or Panels changed (or the system's look while on Same as system):
    the new palette everywhere at once, no restart. Inks drawn by hand are rebound
    (palette.apply), every window's style sheet is set again, and the browsers drop
    their cached tiles and repaint."""
    global _SWITCHING
    if _SWITCHING:
        return
    if mode is None:
        mode = load_theme_mode()
    if save:
        save_theme_mode(mode)
    app = QApplication.instance()
    if app is None:
        return
    _SWITCHING = True
    try:
        _switch(app, mode)
    finally:
        _SWITCHING = False


_SWITCHING = False


# ---- style sheets made with fixed colours -------------------------------------
# Many panels work their colours out of the palette once, when they are built, and
# write them into a style sheet as #rrggbb. On a switch those greys are carried over:
# each neutral colour is placed on the new palette by its lightness between the
# palette's own greys (track area, panel, edges, muted text, text). Colours with a hue
# (blue, red, amber...) stay as they are, and so does the text on a coloured fill.

_HEX = re.compile(r"#[0-9a-fA-F]{6}\b|#[0-9a-fA-F]{3}\b|rgba?\([^)]*\)")
_BLOCK = re.compile(r"\{[^{}]*\}")


def _anchors() -> list[tuple[float, float]]:
    """(lightness 0..1) of the palette's greys, from the track area to the text."""
    pal = QApplication.palette()
    roles = (QPalette.ColorRole.Base, QPalette.ColorRole.Window,
             QPalette.ColorRole.AlternateBase, QPalette.ColorRole.Midlight,
             QPalette.ColorRole.Mid, QPalette.ColorRole.PlaceholderText,
             QPalette.ColorRole.Text)
    out = [pal.color(r).lightnessF() for r in roles]
    dark = out[0] < 0.5
    out.insert(6, QColor("#9aa3ad" if dark else "#6b7480").lightnessF())   # muted text
    return out


def _lightness_map(src: list[float], dst: list[float]):
    pairs = sorted(zip(src, dst))
    xs, ys = [], []
    for x, y in pairs:
        if xs and abs(x - xs[-1]) < 1e-3:
            continue
        xs.append(x)
        ys.append(y)
    if xs[0] > 0:            # darker than the text: as the new text
        xs.insert(0, 0.0)
        ys.insert(0, ys[0])
    if xs[-1] < 1:
        xs.append(1.0)
        ys.append(ys[-1])

    def f(x: float) -> float:
        for i in range(1, len(xs)):
            if x <= xs[i]:
                t = (x - xs[i - 1]) / max(1e-6, xs[i] - xs[i - 1])
                return ys[i - 1] + t * (ys[i] - ys[i - 1])
        return ys[-1]

    return f


def _parse(token: str) -> tuple[QColor, bool] | None:
    if token.startswith("#"):
        c = QColor(token)
        return (c, False) if c.isValid() else None
    nums = token[token.index("(") + 1:-1].split(",")
    try:
        vals = [float(v) for v in nums]
    except ValueError:
        return None
    if len(vals) < 3:
        return None
    c = QColor(int(vals[0]), int(vals[1]), int(vals[2]))
    if len(vals) > 3:
        a = vals[3]
        c.setAlphaF(a if a <= 1 else a / 255)
    return c, True


def _neutral(c: QColor) -> bool:
    return c.hslSaturationF() < 0.2 or c.lightnessF() > 0.96 or c.lightnessF() < 0.06


def _map_sheet(sheet: str, f) -> str:
    def one(tok: str) -> str:
        got = _parse(tok)
        if got is None:
            return tok
        c, func = got
        if not _neutral(c):
            return tok
        n = QColor.fromHslF(max(0.0, c.hslHueF()), c.hslSaturationF(),
                            max(0.0, min(1.0, f(c.lightnessF()))), c.alphaF())
        if func:
            return f"rgba({n.red()},{n.green()},{n.blue()},{round(n.alphaF(), 3)})"
        return n.name()

    def block(m: re.Match) -> str:
        text = m.group(0)
        # text on a coloured fill (white on the blue button) keeps its colour
        fill = re.search(r"background(?:-color)?\s*:\s*(#[0-9a-fA-F]{3,6}|rgba?\([^)]*\))",
                         text)
        coloured = False
        if fill:
            got = _parse(fill.group(1))
            coloured = got is not None and not _neutral(got[0]) and got[0].alphaF() > 0.6
        if coloured:
            parts = re.split(r"(;)", text)
            return "".join(p if re.match(r"\s*color\s*:", p) else _HEX.sub(
                lambda mm: one(mm.group(0)), p) for p in parts)
        return _HEX.sub(lambda mm: one(mm.group(0)), text)

    if "{" not in sheet:
        return _HEX.sub(lambda mm: one(mm.group(0)), sheet)
    return _BLOCK.sub(block, sheet)


def _carry_sheets(app, before: list[float]) -> None:
    after = _anchors()
    for w in app.allWidgets():
        try:
            sheet = w.styleSheet()
            if not sheet or not _HEX.search(sheet):
                continue
            src = w.property("_ebSheetSrc")
            out = w.property("_ebSheetOut")
            ref = w.property("_ebSheetRef")
            if not src or sheet != out or not ref:
                src, ref = sheet, before          # built on the palette until now
            new = _map_sheet(src, _lightness_map(list(ref), after))
            w.setProperty("_ebSheetSrc", src)
            w.setProperty("_ebSheetRef", list(ref))
            w.setProperty("_ebSheetOut", new)
            if new != sheet:
                w.setStyleSheet(new)
        except Exception:  # noqa: BLE001 - a widget going away
            continue


def _switch(app, mode: str) -> None:
    before = _anchors()
    apply_theme(mode)
    _carry_sheets(app, before)
    from editbrowser.ui import palette as _inks

    _inks.apply(_inks.current())
    for w in list(app.topLevelWidgets()):
        try:
            hook = getattr(w, "theme_changed", None)
            if callable(hook):
                hook()
            sheet = w.styleSheet()
            if sheet:
                w.setStyleSheet("")
                w.setStyleSheet(sheet)
        except Exception:  # noqa: BLE001 - a window going away: skip it
            continue
    try:
        from editbrowser.widgets.contig_view import ContigViewPanel

        cur = _inks.current()
        for panel in [w for w in app.allWidgets() if isinstance(w, ContigViewPanel)]:
            try:
                panel._color_scheme_applied(cur, cur)
            except Exception:  # noqa: BLE001
                continue
    except Exception:  # noqa: BLE001 - no browser yet
        pass
    for w in app.allWidgets():
        try:
            QWidget.update(w)
        except Exception:  # noqa: BLE001
            continue


_WATCHING = False


def watch_system_theme() -> None:
    """On Same as system, follow the system's light / dark switch while running."""
    global _WATCHING
    if _WATCHING:
        return
    hints = QGuiApplication.styleHints()
    sig = getattr(hints, "colorSchemeChanged", None)
    if sig is None:
        return

    def changed(*_a) -> None:
        try:
            if load_theme_mode() == "auto":
                switch_theme("auto", save=False)
        except Exception:  # noqa: BLE001 - Qt handlers must not raise
            pass

    sig.connect(changed)
    _WATCHING = True
