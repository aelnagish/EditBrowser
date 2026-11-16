"""Message boxes: only the question or headline in bold, the rest in normal weight.

On macOS Qt draws a QMessageBox's text in bold, and a box whose whole message is one
text is bold from top to bottom. ``install_message_box_style`` (once, on the app)
splits such a message at its first blank line: the first paragraph stays the bold
headline, the rest becomes the informative text, drawn in normal weight.
"""

from __future__ import annotations

from PySide6.QtCore import QEvent, QObject, Qt
from PySide6.QtWidgets import QApplication, QLabel, QMessageBox


def split_message(text: str) -> tuple[str, str]:
    """(headline, the rest) of a plain message; the rest is "" when it has one part."""
    head, sep, rest = text.partition("\n\n")
    if not sep or not head.strip() or not rest.strip():
        return text, ""
    return head, rest


def tidy_message_box(box: QMessageBox) -> None:
    """Bold headline, normal-weight explanation (see the module notes)."""
    rich = box.textFormat() == Qt.TextFormat.RichText or "<" in box.text()
    if not box.informativeText() and not rich:
        head, rest = split_message(box.text())
        if rest:
            box.setText(head)
            box.setInformativeText(rest)
    info = box.findChild(QLabel, "qt_msgbox_informativelabel")
    if info is not None:
        f = info.font()
        f.setBold(False)
        info.setFont(f)
        info.setStyleSheet("font-weight: normal;")


class _MessageBoxStyle(QObject):
    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        if event.type() == QEvent.Type.Polish and isinstance(obj, QMessageBox):
            try:
                tidy_message_box(obj)
            except RuntimeError:
                pass
        return False


def install_message_box_style(app: QApplication) -> None:
    if getattr(app, "_message_box_style", None) is None:
        app._message_box_style = _MessageBoxStyle(app)
        app.installEventFilter(app._message_box_style)
