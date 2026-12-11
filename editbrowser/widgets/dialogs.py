"""One look for every small window (qian 2026-11-24, after "Start a team project").

A bold title in a header band with a hairline under it, the body in clear sections
(grey hint text under a control), a hairline above the footer and light grey rounded
buttons at the bottom right (no blue primary). The window is exactly as tall as what
it shows.

- ``Dialog``: the base class for a window of our own (``body``, ``foot``, ``hint``,
  ``heading``, ``text``, ``row``, ``button``, ``fit``).
- ``frame`` / ``footer_button`` / ``fit_height``: the same look for a QDialog built
  elsewhere (the team windows use these through ``team_live._help_frame``).
- ``install``: once, on the app. Every ``QMessageBox`` (its static ``question`` /
  ``warning`` / ``information`` / ``critical`` and ``QMessageBox(...).exec()``) and
  every ``QInputDialog.getText`` / ``getItem`` / ``getInt`` / ``getDouble`` is then
  shown in this look. Callers keep the Qt API, so tests that patch those Qt
  functions still do.
"""

from __future__ import annotations

import re

from PySide6.QtCore import Qt
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QAbstractButton,
    QApplication,
    QDialog,
    QDoubleSpinBox,
    QFrame,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

WIDTH = 460          # a message or a one-field window
WIDE = 540           # a message with a long list or a path
MAX_WIDTH = 640


# ----------------------------------------------------------------------- the frame


def colors(w: QWidget) -> dict:
    from editbrowser.widgets.help_dialogs import _colors

    return _colors(w)


def px_font(w: QWidget, px: float, weight: QFont.Weight = QFont.Weight.Normal) -> QFont:
    from editbrowser.widgets.help_dialogs import _px_font

    return _px_font(w, px, weight)


def frame(dlg: QDialog, title: str, subtitle: str = ""):
    """The look on ``dlg``: title band, hairline, body, hairline, footer.
    Returns (body layout, footer layout, colours)."""
    from editbrowser.widgets import rail_style as rs

    c = colors(dlg)
    dlg.setStyleSheet(rs.RAIL_QSS)        # the rail's rounded fields and combo
    outer = QVBoxLayout(dlg)
    outer.setContentsMargins(0, 0, 0, 0)
    outer.setSpacing(0)
    head = QVBoxLayout()
    head.setContentsMargins(22, 16, 22, 12)
    head.setSpacing(2)
    t = QLabel(title, dlg)
    t.setObjectName("dialogTitle")
    t.setWordWrap(True)
    t.setFont(px_font(dlg, 18, QFont.Weight.DemiBold))
    head.addWidget(t)
    if subtitle:
        sub = QLabel(subtitle, dlg)
        sub.setWordWrap(True)
        sub.setFont(px_font(dlg, 12))
        sub.setStyleSheet(f"color: {c['muted'].name()};")
        sub.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        head.addWidget(sub)
    outer.addLayout(head)

    def line() -> None:
        ln = QFrame(dlg)
        ln.setFixedHeight(1)
        ln.setStyleSheet(f"background: {c['edge'].name()};")
        outer.addWidget(ln)

    line()
    body = QVBoxLayout()
    body.setContentsMargins(22, 14, 22, 14)
    body.setSpacing(10)
    outer.addLayout(body, 1)
    line()
    foot = QHBoxLayout()
    foot.setContentsMargins(22, 10, 16, 12)
    foot.setSpacing(8)
    outer.addLayout(foot)
    return body, foot, c


def footer_button(text: str, dlg: QWidget, c: dict | None = None) -> QPushButton:
    """A footer button: light grey, grey edge, rounded (no blue, qian)."""
    from editbrowser.widgets import rail_style as rs
    from editbrowser.widgets.genome_navigator import RAIL_FIELD_H
    from editbrowser.widgets.help_dialogs import _button_qss

    c = c or colors(dlg)
    b = QPushButton(text, dlg)
    b.setObjectName("helpButton")
    b.setAutoDefault(False)
    b.setDefault(False)
    b.setFont(rs.small_font(dlg, 0))      # the body text size (qian: smaller was too small)
    b.setFixedHeight(RAIL_FIELD_H + 2)
    b.setMinimumWidth(72)
    b.setCursor(Qt.CursorShape.PointingHandCursor)
    b.setStyleSheet(_button_qss("helpButton", c).replace("border-radius: 6px",
                                                         "border-radius: 5px"))
    return b


def footer(dlg: QDialog, foot: QHBoxLayout, *items) -> None:
    """Put a button row (a layout) or a QDialogButtonBox in the footer, its buttons
    in the footer look."""
    from PySide6.QtWidgets import QDialogButtonBox, QLayout

    c = colors(dlg)
    for it in items:
        if isinstance(it, QLayout):
            foot.addLayout(it, 1)
            buttons = [it.itemAt(i).widget() for i in range(it.count())]
        else:
            foot.addWidget(it, 1)
            buttons = it.buttons() if isinstance(it, QDialogButtonBox) else [it]
        for b in buttons:
            if isinstance(b, QPushButton):
                restyle(b, c)


def restyle(b: QPushButton, c: dict | None = None) -> None:
    """An existing button in the footer look."""
    from editbrowser.widgets import rail_style as rs
    from editbrowser.widgets.genome_navigator import RAIL_FIELD_H
    from editbrowser.widgets.help_dialogs import _button_qss

    c = c or colors(b)
    b.setObjectName(b.objectName() or "helpButton")
    name = b.objectName()
    b.setAutoDefault(False)
    b.setFont(rs.small_font(b, 0))
    b.setFixedHeight(RAIL_FIELD_H + 2)
    b.setMinimumWidth(72)
    b.setCursor(Qt.CursorShape.PointingHandCursor)
    b.setStyleSheet(_button_qss(name, c).replace("border-radius: 6px",
                                                 "border-radius: 5px"))


def fit_height(dlg: QDialog, width: int) -> None:
    """Fixed width; the height of what it shows (no blank region, qian)."""
    lay = dlg.layout()
    if lay is None:
        return
    lay.activate()
    dlg.setFixedWidth(width)
    h = lay.totalHeightForWidth(width) if lay.hasHeightForWidth() else \
        lay.totalSizeHint().height()
    dlg.setFixedHeight(max(h, lay.totalMinimumSize().height()))


def hint_label(text: str, parent: QWidget, c: dict | None = None) -> QLabel:
    """Grey small text under a control."""
    c = c or colors(parent)
    lab = QLabel(text, parent)
    lab.setWordWrap(True)
    lab.setObjectName("dialogHint")
    lab.setStyleSheet(f"color: {c['muted'].name()}; font-size: 12px;")
    lab.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    return lab


class Dialog(QDialog):
    """A window in the one look. Add widgets to ``self.body`` (or use ``text``,
    ``hint``, ``heading``, ``row``), buttons with ``button`` (Cancel first, the
    action last), then ``exec``: it is as tall as it needs.
    ``width=0`` keeps the window resizable (lists, tables)."""

    def __init__(self, parent: QWidget | None, title: str, *, subtitle: str = "",
                 width: int = WIDTH, window_title: str = "") -> None:
        super().__init__(parent)
        self.setWindowTitle(window_title or title)
        self.body, self.foot, self.c = frame(self, title, subtitle)
        self.title_label = self.findChild(QLabel, "dialogTitle")
        self._width = width
        self._stretch = False

    # body ---------------------------------------------------------------------
    def text(self, text: str, *, rich: bool = False, layout=None) -> QLabel:
        lab = QLabel(text, self)
        lab.setWordWrap(True)
        lab.setTextFormat(Qt.TextFormat.RichText if rich else Qt.TextFormat.PlainText)
        lab.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction if rich
                                    else Qt.TextInteractionFlag.TextSelectableByMouse)
        lab.setOpenExternalLinks(rich)
        (layout or self.body).addWidget(lab)
        return lab

    def hint(self, text: str, layout=None) -> QLabel:
        lab = hint_label(text, self, self.c)
        (layout or self.body).addWidget(lab)
        return lab

    def heading(self, text: str, layout=None) -> QLabel:
        """A section title, as "Shared folder" in Start a team project."""
        lab = QLabel(text, self)
        f = lab.font()
        f.setBold(True)
        lab.setFont(f)
        lay = layout or self.body
        if lay.count():
            lay.addSpacing(6)
        lay.addWidget(lab)
        return lab

    def row(self, label: str, *widgets, layout=None, stretch: bool = True) -> QHBoxLayout:
        """``Label  [control]`` on one line, as "Block size" in Start a team project."""
        r = QHBoxLayout()
        r.setSpacing(8)
        if label:
            r.addWidget(QLabel(label, self))
        for w in widgets:
            r.addWidget(w)
        if stretch:
            r.addStretch(1)
        (layout or self.body).addLayout(r)
        return r

    # footer -------------------------------------------------------------------
    def button(self, text: str, slot=None, *, default: bool = False,
               left: bool = False) -> QPushButton:
        """A footer button; ``left`` puts it on the left (e.g. Help, Delete)."""
        b = footer_button(text, self, self.c)
        if left:
            self.foot.insertWidget(0, b)
        else:
            if not self._stretch:
                self.foot.addStretch(1)
                self._stretch = True
            self.foot.addWidget(b)
        if default:
            b.setDefault(True)
        if slot is not None:
            b.clicked.connect(slot)
        return b

    def ok_cancel(self, ok: str = "OK", cancel: str = "Cancel") -> QPushButton:
        self.button(cancel, self.reject)
        return self.button(ok, self.accept, default=True)

    # size ---------------------------------------------------------------------
    def fit(self) -> None:
        if self._width:
            fit_height(self, self._width)

    def showEvent(self, event) -> None:  # noqa: N802
        if self._width and not getattr(self, "_fitted", False):
            self._fitted = True
            self.fit()
        super().showEvent(event)


# ------------------------------------------------------------------ progress


class ProgressDialog(Dialog):
    """Long work in the one look: what runs in the band, the file in grey, a status
    line with the percent, a thin bar and Cancel. ``_file_lbl``, ``_chrom_lbl``,
    ``_pct_lbl``, ``_bar``, ``_cancel_btn`` and ``_canceled`` as the older progress
    windows had. ``busy=True``: a moving bar with no percent and no Cancel."""

    def __init__(self, parent: QWidget | None, title: str, heading: str = "", *,
                 busy: bool = False, cancel: bool = True) -> None:
        from PySide6.QtWidgets import QProgressBar

        from editbrowser.widgets import rail_style as rs

        super().__init__(parent, heading or title, width=440, window_title=title)
        self.setObjectName("progressDialog")
        self.setWindowModality(Qt.WindowModality.WindowModal if parent is not None
                               else Qt.WindowModality.ApplicationModal)
        muted = self.c["muted"].name()
        self._file_lbl = _FileLabel(self)
        self._file_lbl.setStyleSheet(f"color: {muted}; font-size: 12px;")
        self._file_lbl.hide()
        self.body.addWidget(self._file_lbl)
        row = QHBoxLayout()
        row.setSpacing(8)
        self._chrom_lbl = QLabel("", self)
        self._chrom_lbl.setStyleSheet(f"color: {muted}; font-size: 12px;")
        self._pct_lbl = QLabel("" if busy else "0%", self)
        self._pct_lbl.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self._pct_lbl.setStyleSheet(f"color: {muted}; font-size: 12px;")
        row.addWidget(self._chrom_lbl, 1)
        row.addWidget(self._pct_lbl)
        self.body.addLayout(row)
        self._bar = QProgressBar(self)
        self._bar.setRange(0, 0 if busy else 1000)
        self._bar.setTextVisible(False)
        self._bar.setFixedHeight(6)
        track = self.c["edge"].name()
        self._bar.setStyleSheet(
            f"QProgressBar {{ background: {track}; border: none; border-radius: 3px; }}"
            f"QProgressBar::chunk {{ background: {rs.ACCENT}; border-radius: 3px; }}")
        self.body.addWidget(self._bar)
        self._canceled = False
        self._cancel_btn = self.button("Cancel", self._mark_cancel)
        if not (cancel and not busy):
            self._cancel_btn.hide()
            lines = [f for f in self.findChildren(QFrame) if f.maximumHeight() == 1]
            if lines:
                lines[-1].hide()                 # no footer: no hairline above it
            self.foot.setContentsMargins(0, 0, 0, 0)
        self.fit()

    def set_file(self, text: str) -> None:
        self._file_lbl.setText(text)

    def set_status(self, text: str) -> None:
        self._chrom_lbl.setText(text)

    def set_fraction(self, frac: float) -> None:
        frac = max(0.0, min(1.0, float(frac)))
        self._bar.setValue(int(round(frac * 1000)))
        self._pct_lbl.setText(f"{int(frac * 100)}%")

    def _mark_cancel(self) -> None:
        self._canceled = True
        self._cancel_btn.setEnabled(False)
        self._chrom_lbl.setText("Cancelling…")

    def keyPressEvent(self, event) -> None:  # noqa: N802 - Esc is Cancel, never a close
        if event.key() == Qt.Key.Key_Escape:
            if self._cancel_btn.isVisible() and self._cancel_btn.isEnabled():
                self._cancel_btn.click()
            return
        super().keyPressEvent(event)


class _FileLabel(QLabel):
    """A file name in a progress window: wraps anywhere (paths have no spaces), at
    most 3 lines; the window keeps its fit."""

    def setText(self, text: str) -> None:  # noqa: N802
        try:
            super().setText(_breakable(text or "") if len(text or "") > 40 else text or "")
            self.setWordWrap(True)
            self.setToolTip(text or "")
            self.setVisible(bool(text))
            win = self.window()
            if isinstance(win, Dialog):
                win.fit()
        except Exception:  # noqa: BLE001 - Qt handlers must not raise
            pass


# ------------------------------------------------------------------- message boxes

_LONG_TOKEN = re.compile(r"\S{44,}")


def _breakable(text: str) -> str:
    """Long paths wrap at / and _ (a zero-width space after them)."""
    return _LONG_TOKEN.sub(lambda m: re.sub(r"([/\\_.-])", "\\1\u200b", m.group(0)), text)


def split_message(text: str) -> tuple[str, str]:
    """(headline, the rest) of a plain message; the rest is "" when it has one part."""
    head, sep, rest = text.partition("\n\n")
    if not sep or not head.strip() or not rest.strip():
        return text, ""
    return head, rest


def _is_rich(box: QMessageBox, text: str) -> bool:
    fmt = box.textFormat()
    if fmt == Qt.TextFormat.RichText:
        return True
    if fmt == Qt.TextFormat.PlainText:
        return False
    return bool(re.search(r"<\s*(b|i|br|p|a|div|span|ul|li|table|font|h\d)\b", text, re.I))


_ROLE_ORDER = {
    QMessageBox.ButtonRole.HelpRole: 0,
    QMessageBox.ButtonRole.ResetRole: 1,
    QMessageBox.ButtonRole.DestructiveRole: 2,
    QMessageBox.ButtonRole.ActionRole: 3,
    QMessageBox.ButtonRole.NoRole: 4,
    QMessageBox.ButtonRole.RejectRole: 5,
    QMessageBox.ButtonRole.ApplyRole: 6,
    QMessageBox.ButtonRole.YesRole: 7,
    QMessageBox.ButtonRole.AcceptRole: 8,
}
# Help, Reset and a destructive choice (Replace, Delete) sit apart, on the left
_LEFT_ROLES = (QMessageBox.ButtonRole.HelpRole, QMessageBox.ButtonRole.ResetRole,
               QMessageBox.ButtonRole.DestructiveRole)
_ESCAPE_ROLES = (QMessageBox.ButtonRole.RejectRole, QMessageBox.ButtonRole.NoRole)


class MessageDialog(Dialog):
    """A QMessageBox's content in the one look: the headline as the title, the
    explanation as the body, the box's own buttons in the footer."""

    def __init__(self, box: QMessageBox) -> None:
        head, info = box.text(), box.informativeText()
        rich = _is_rich(box, head)
        if not info and not rich:
            head, info = split_message(head)
        title = _title_of(box)
        # a long headline (a whole paragraph) goes to the body, the window's own
        # title to the band
        if not rich and (len(head) > 90 or "\n" in head.strip()):
            head, info = title, head + ("\n\n" + info if info else "")
        if rich:
            head, info = title, head + (("<br><br>" + info) if info else "")
        elif not info and head.strip().rstrip(".") != title.strip():
            # one line: the window's name in the band, the line under it
            head, info = title, head
        plain = head if not rich else title
        long_text = len(info) > 420 or any(len(x) > 60 for x in info.split())
        super().__init__(box.parentWidget(), plain, width=WIDE if long_text else WIDTH,
                         window_title=title)
        self.setObjectName("messageDialog")
        self.chosen: QAbstractButton | None = None
        if info:
            if rich:
                self.text(info, rich=True)
            else:
                for para in info.split("\n\n"):
                    if para.strip():
                        self.text(_breakable(para.strip("\n")))
        else:
            # nothing but the headline: no empty body between the two hairlines
            self.body.setContentsMargins(22, 0, 22, 0)
        buttons = list(box.buttons())
        if not buttons:
            buttons = [box.addButton(QMessageBox.StandardButton.Ok)]
        roles = {id(b): box.buttonRole(b) for b in buttons}
        ordered = sorted(buttons, key=lambda b: _ROLE_ORDER.get(roles[id(b)], 4))
        default = box.defaultButton()
        if default is None:
            accept = [b for b in ordered if roles[id(b)] in (
                QMessageBox.ButtonRole.AcceptRole, QMessageBox.ButtonRole.YesRole)]
            default = accept[-1] if accept else ordered[-1]
        self.escape = box.escapeButton()
        if self.escape is None:
            esc = [b for b in ordered if roles[id(b)] in _ESCAPE_ROLES]
            self.escape = esc[0] if esc else (ordered[0] if len(ordered) == 1 else None)
        self.mine: dict[int, QPushButton] = {}
        for b in ordered:
            label = b.text().replace("&&", "\0").replace("&", "").replace("\0", "&")
            mine = self.button(label, left=roles[id(b)] in _LEFT_ROLES,
                               default=b is default)
            mine.clicked.connect(lambda _c=False, real=b: self._pick(real))
            self.mine[id(b)] = mine
        if default is not None and id(default) in self.mine:
            self.mine[id(default)].setFocus()
        # QMessageBox.setCheckBox (e.g. "Don't ask again"): bottom left, as on macOS
        self.tick = None
        real_tick = box.checkBox()
        if real_tick is not None:
            from PySide6.QtWidgets import QCheckBox

            self.tick = QCheckBox(real_tick.text(), self)
            self.tick.setChecked(real_tick.isChecked())
            self.tick.setFont(px_font(self, 12))
            self.foot.insertWidget(0, self.tick)
            self.tick.toggled.connect(real_tick.setChecked)

    def _pick(self, real: QAbstractButton) -> None:
        self.chosen = real
        self.accept()

    def reject(self) -> None:  # Esc or the window's close button
        if self.chosen is None:
            self.chosen = self.escape
        super().reject()


def _title_of(box: QMessageBox) -> str:
    """The title the code asked for. Qt drops a QMessageBox's title on macOS, so
    ``install`` keeps a copy in the "gbTitle" property."""
    kept = box.property("gbTitle")
    return (str(kept) if kept else "") or box.windowTitle() or \
        QApplication.applicationName() or "EditBrowser"


def _set_title(box: QMessageBox, title: str) -> None:
    box.setProperty("gbTitle", title or "")
    QDialog.setWindowTitle(box, title or "")


def _styled_exec(box: QMessageBox) -> int:
    """QMessageBox.exec in the one look: the box itself stays hidden; the button
    picked is clicked on it, so clickedButton() and the return value are Qt's."""
    d = MessageDialog(box)
    d.exec()
    if d.chosen is not None:
        d.chosen.click()
    d.deleteLater()
    return box.result()


def _static(icon: QMessageBox.Icon, plain: QMessageBox.StandardButton):
    def show(parent, title, text, buttons=plain,
             defaultButton=QMessageBox.StandardButton.NoButton):  # noqa: N803
        box = QMessageBox(parent)
        box.setIcon(icon)
        box.setWindowTitle(title)
        box.setText(text)
        box.setStandardButtons(buttons)
        if defaultButton != QMessageBox.StandardButton.NoButton:
            box.setDefaultButton(defaultButton)
        box.exec()
        clicked = box.clickedButton()
        if clicked is None:
            return QMessageBox.StandardButton.NoButton
        return box.standardButton(clicked)
    return staticmethod(show)


# -------------------------------------------------------------------- input boxes


class InputDialog(Dialog):
    """One value in the one look: a short label sits left of the field, a long
    one is the text above it."""

    def __init__(self, parent, title: str, label: str, field: QWidget) -> None:
        super().__init__(parent, title, width=WIDTH)
        self.setObjectName("inputDialog")
        self.field = field
        field.setParent(self)
        from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

        field.setFixedHeight(RAIL_FIELD_H + 8)
        lab = (label or "").strip()
        short = lab and len(lab) <= 28 and "\n" not in lab
        if short:
            self.row(lab.rstrip(":"), field, stretch=not isinstance(field, QLineEdit))
        else:
            if lab:
                head, more = split_message(lab)
                self.text(head)
                if more:
                    self.hint(more)
            if isinstance(field, QLineEdit):
                self.body.addWidget(field)
            else:
                self.row("", field)
        self.ok_cancel()


def _ask(d: InputDialog) -> bool:
    ok = d.exec() == QDialog.DialogCode.Accepted
    d.deleteLater()
    return ok


def _get_text(parent, title, label, echo=QLineEdit.EchoMode.Normal, text="", *_a, **k):
    f = QLineEdit(k.get("text", text) or "")
    f.setEchoMode(k.get("echo", echo))
    f.selectAll()
    d = InputDialog(parent, title, label, f)
    f.returnPressed.connect(d.accept)
    ok = _ask(d)
    return f.text(), ok


def _get_int(parent, title, label, value=0, minValue=-2147483647,  # noqa: N803
             maxValue=2147483647, step=1, *_a, **k):
    f = QSpinBox()
    f.setRange(int(k.get("minValue", minValue)), int(k.get("maxValue", maxValue)))
    f.setSingleStep(int(k.get("step", step)))
    f.setValue(int(k.get("value", value)))
    f.setMinimumWidth(130)
    d = InputDialog(parent, title, label, f)
    ok = _ask(d)
    return f.value(), ok


def _get_double(parent, title, label, value=0.0, minValue=-2147483647.0,  # noqa: N803
                maxValue=2147483647.0, decimals=1, *_a, **k):
    f = QDoubleSpinBox()
    f.setDecimals(int(k.get("decimals", decimals)))
    f.setRange(float(k.get("minValue", minValue)), float(k.get("maxValue", maxValue)))
    if "step" in k:
        f.setSingleStep(float(k["step"]))
    f.setValue(float(k.get("value", value)))
    f.setMinimumWidth(130)
    d = InputDialog(parent, title, label, f)
    ok = _ask(d)
    return f.value(), ok


def _get_item(parent, title, label, items, current=0, editable=True, *_a, **k):
    from editbrowser.widgets import rail_style as rs

    holder = QWidget()                       # rs.combo takes its font from a parent
    f = rs.combo(holder)
    f.addItems([str(x) for x in items])
    f.setEditable(bool(k.get("editable", editable)))
    cur = int(k.get("current", current))
    if 0 <= cur < f.count():
        f.setCurrentIndex(cur)
    f.setMinimumWidth(220)
    d = InputDialog(parent, title, label, f)
    ok = _ask(d)
    return f.currentText(), ok


def ask_text(parent, title: str, label: str, text: str = "", *,
             width: int = WIDTH) -> tuple[str, bool]:
    """A text box (e.g. a file name) at ``width``."""
    from PySide6.QtGui import QFontMetrics

    f = QLineEdit(text)
    f.selectAll()
    d = InputDialog(parent, title, label, f)
    need = QFontMetrics(f.font()).horizontalAdvance(text) + 200
    d._width = max(width, min(need, 900))
    f.returnPressed.connect(d.accept)
    ok = _ask(d)
    return f.text(), ok


# ----------------------------------------------------------------------- install

_QT: dict = {}
_PATCHED = (
    (QMessageBox, "exec"), (QMessageBox, "setWindowTitle"), (QMessageBox, "question"),
    (QMessageBox, "warning"),
    (QMessageBox, "information"), (QMessageBox, "critical"),
    (QInputDialog, "getText"), (QInputDialog, "getInt"), (QInputDialog, "getDouble"),
    (QInputDialog, "getItem"),
)


def install(app: QApplication | None = None) -> None:
    """Every QMessageBox and QInputDialog.get* of the app in the one look."""
    if _QT:
        return
    for cls, name in _PATCHED:
        _QT[(cls, name)] = cls.__dict__.get(name)     # None: inherited (exec)
    q = QMessageBox.StandardButton
    QMessageBox.exec = _styled_exec
    QMessageBox.setWindowTitle = _set_title
    QMessageBox.question = _static(QMessageBox.Icon.Question, q.Yes | q.No)
    QMessageBox.warning = _static(QMessageBox.Icon.Warning, q.Ok)
    QMessageBox.information = _static(QMessageBox.Icon.Information, q.Ok)
    QMessageBox.critical = _static(QMessageBox.Icon.Critical, q.Ok)
    QInputDialog.getText = staticmethod(_get_text)
    QInputDialog.getInt = staticmethod(_get_int)
    QInputDialog.getDouble = staticmethod(_get_double)
    QInputDialog.getItem = staticmethod(_get_item)


def uninstall() -> None:
    """Qt's own boxes again (tests)."""
    for (cls, name), old in _QT.items():
        if old is None:
            delattr(cls, name)
        else:
            setattr(cls, name, old)
    _QT.clear()


__all__ = ["Dialog", "MessageDialog", "InputDialog", "frame", "footer_button",
           "fit_height", "hint_label", "install", "uninstall", "ask_text",
           "split_message"]
