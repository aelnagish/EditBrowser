"""Message boxes and input boxes in the app's one dialog look.

``install_message_box_style`` (once, on the app) routes every ``QMessageBox`` and
``QInputDialog.get*`` through ``genomebrowser.widgets.dialogs``: the headline as a
bold title in a header band, the explanation in normal weight under it, light grey
buttons at the bottom right. A plain message is split at its first blank line: the
first paragraph is the headline, the rest the explanation.
"""

from __future__ import annotations

from PySide6.QtWidgets import QApplication


def split_message(text: str) -> tuple[str, str]:
    """(headline, the rest) of a plain message; the rest is "" when it has one part."""
    from genomebrowser.widgets.dialogs import split_message as split

    return split(text)


def install_message_box_style(app: QApplication) -> None:
    from genomebrowser.widgets import dialogs

    dialogs.install(app)
