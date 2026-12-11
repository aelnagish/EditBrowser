"""Settings (EditBrowser > Settings… on macOS, Tools > Settings… elsewhere; Ctrl/Cmd+,):
the look of the app, as RepeatViewer's Settings > Appearance (qian 2026-12-11).

Theme: Same as system / Light / Dark. Background: the colour of the side panel, top
bar, name column and every window, from the tones of the theme in effect (light tones
in light mode, dark tones in dark mode; qian 2026-12-11: one plain row, no Colours row,
that choice stays in Display). Every change shows at once (theme_mode.switch_theme);
exported images stay light."""

from __future__ import annotations

from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import QColor, QIcon, QPainter, QPen, QPixmap
from PySide6.QtWidgets import QGridLayout, QLabel, QWidget

from editbrowser.ui import theme_mode as tm
from editbrowser.widgets import rail_style as rs
from editbrowser.widgets.dialogs import Dialog

_OPEN: list = []


def _swatch(fill: str, edge: str) -> QIcon:
    pix = QPixmap(28, 28)
    pix.fill(Qt.GlobalColor.transparent)
    p = QPainter(pix)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setPen(QPen(QColor("#8a8f96"), 1.2))
    p.setBrush(QColor(fill))
    p.drawRoundedRect(QRectF(3, 3, 22, 22), 6, 6)
    p.end()
    return QIcon(pix)


class SettingsWindow(Dialog):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent, "Settings", width=420)
        self.setModal(False)
        self.heading("Appearance")
        grid = QGridLayout()
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(8)
        grid.setColumnStretch(1, 1)
        self.body.addLayout(grid)

        self.theme = rs.combo(self)
        for label, key in tm.THEME_LABELS:
            self.theme.addItem(label, key)
        self.tone = rs.combo(self)
        self.tone.setToolTip("The colour of the side panel, the top bar, the name column "
                             "and the windows. The tracks stay white (dark in dark mode).")
        for r, (label, w) in enumerate((("Theme", self.theme), ("Background", self.tone))):
            lab = QLabel(label, self)
            if w is self.tone:
                lab.setToolTip(self.tone.toolTip())
            grid.addWidget(lab, r, 0, Qt.AlignmentFlag.AlignVCenter)
            grid.addWidget(w, r, 1)
        self.hint("Exported images stay light.")
        self.button("Close", self.accept, default=True)
        self.sync()
        self.theme.currentIndexChanged.connect(self._theme_picked)
        self.tone.currentIndexChanged.connect(self._tone_picked)

    def _dark(self) -> bool:
        """Dark mode in effect now (Same as system: what the system shows)."""
        from editbrowser.ui import palette

        return palette.is_dark()

    def _fill_tones(self) -> None:
        """The tones of the theme in effect: light ones in light mode, dark in dark."""
        dark = self._dark()
        c = self.tone
        c.blockSignals(True)
        c.clear()
        for key, (label, fill, edge) in (tm.DARK_TONES if dark else tm.LIGHT_TONES).items():
            c.addItem(_swatch(fill, edge), label, key)
        c.setCurrentIndex(max(0, c.findData(tm.load_tone(dark))))
        c.blockSignals(False)

    def sync(self) -> None:
        """Show the saved choices."""
        self.theme.blockSignals(True)
        self.theme.setCurrentIndex(max(0, self.theme.findData(tm.load_theme_mode())))
        self.theme.blockSignals(False)
        self._fill_tones()

    # Qt slots: never raise (PySide 6.12 aborts on an exception in a handler)
    def _theme_picked(self, _i: int) -> None:
        try:
            tm.switch_theme(str(self.theme.currentData()))
        except Exception:  # noqa: BLE001
            pass

    def _tone_picked(self, _i: int) -> None:
        try:
            tm.save_tone(self._dark(), str(self.tone.currentData()))
            tm.switch_theme(tm.load_theme_mode(), save=False)
        except Exception:  # noqa: BLE001
            pass

    def theme_changed(self) -> None:
        """Called by theme_mode.switch_theme: the window's own look again."""
        from editbrowser.widgets.dialogs import colors, restyle
        from PySide6.QtWidgets import QPushButton

        self.c = colors(self)
        self._fill_tones()          # Same as system: the system may have switched
        for b in self.findChildren(QPushButton):
            restyle(b, self.c)
        for lab in self.findChildren(QLabel, "dialogHint"):
            lab.setStyleSheet(f"color: {self.c['muted'].name()}; font-size: 12px;")
        line = self.c["edge"].name()
        from PySide6.QtWidgets import QFrame

        for fr in self.findChildren(QFrame):
            if fr.height() == 1 and "background" in fr.styleSheet():
                fr.setStyleSheet(f"background: {line};")


def show_settings(owner: QWidget | None) -> SettingsWindow:
    """One Settings window; shown again in front if it is open."""
    for w in list(_OPEN):
        try:
            if w.isVisible():
                w.sync()
                w.raise_()
                w.activateWindow()
                return w
        except RuntimeError:
            pass
        _OPEN.remove(w)
    w = SettingsWindow(owner)
    w.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
    _OPEN.append(w)
    w.finished.connect(lambda _r, w=w: _OPEN.remove(w) if w in _OPEN else None)
    w.show()
    return w
