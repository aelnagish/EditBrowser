"""Message and input boxes in the one dialog look (widgets/dialogs.py)."""

import pytest
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QInputDialog, QLabel, QMessageBox, QPushButton


@pytest.fixture
def styled(qapp, monkeypatch):
    from genomebrowser.widgets import dialogs

    # conftest answers QMessageBox statics at once: take Qt's own back first
    for name in ("question", "warning", "information", "critical"):
        monkeypatch.delattr(QMessageBox, name, raising=False)
    dialogs.uninstall()
    dialogs.install(qapp)
    yield dialogs
    dialogs.uninstall()


def _look(qapp, seen, press=None):
    def go():
        from genomebrowser.widgets.dialogs import MessageDialog, InputDialog

        w = qapp.activeModalWidget()
        seen["kind"] = type(w).__name__
        seen["title"] = w.findChild(QLabel, "dialogTitle").text()
        seen["texts"] = [x.text() for x in w.findChildren(QLabel)
                         if x.objectName() != "dialogTitle" and x.text()]
        seen["buttons"] = [b.text() for b in w.findChildren(QPushButton)]
        if press is None:
            w.reject()
        else:
            next(b for b in w.findChildren(QPushButton) if b.text() == press).click()
        assert isinstance(w, (MessageDialog, InputDialog))
    QTimer.singleShot(150, go)


def test_split_message():
    from genomebrowser.ui.message_boxes import split_message

    assert split_message("One line") == ("One line", "")
    assert split_message("Question?\n\nWhy.\n\nMore.") == ("Question?", "Why.\n\nMore.")


def test_question_is_styled_and_answers_like_qt(qapp, styled):
    seen = {}
    _look(qapp, seen, press="Yes")
    got = QMessageBox.question(None, "Remove track", "Remove the track x.gtf?\n\n"
                               "The file itself stays.")
    assert got == QMessageBox.StandardButton.Yes
    assert seen["title"] == "Remove the track x.gtf?"
    assert seen["texts"] == ["The file itself stays."]
    assert seen["buttons"] == ["No", "Yes"]          # the action last, at the right
    seen.clear()
    _look(qapp, seen)                                  # Esc: No
    assert QMessageBox.question(None, "T", "Sure?") == QMessageBox.StandardButton.No


def test_box_with_own_buttons(qapp, styled):
    box = QMessageBox()
    box.setWindowTitle("Edit gene models")
    box.setText("Only one track can be edited at a time.")
    box.setInformativeText("Close a.gff3 and edit b.gtf?")
    ok = box.addButton("Edit b.gtf", QMessageBox.ButtonRole.AcceptRole)
    box.addButton(QMessageBox.StandardButton.Cancel)
    seen = {}
    _look(qapp, seen, press="Edit b.gtf")
    box.exec()
    assert box.clickedButton() is ok
    assert seen["buttons"] == ["Cancel", "Edit b.gtf"]
    assert seen["title"] == "Only one track can be edited at a time."


def test_one_line_message_keeps_the_window_name_on_top(qapp, styled):
    seen = {}
    _look(qapp, seen)
    QMessageBox.information(None, "Insertions", "No insertions in the selection.")
    assert seen["title"] == "Insertions"
    assert seen["texts"] == ["No insertions in the selection."]


def test_input_boxes(qapp, styled):
    seen = {}
    _look(qapp, seen, press="OK")
    assert QInputDialog.getText(None, "Rename", "New name:", text="abc") == ("abc", True)
    assert seen["kind"] == "InputDialog" and seen["title"] == "Rename"
    _look(qapp, seen, press="OK")
    assert QInputDialog.getInt(None, "Size", "Size:", 5, 1, 9, 1) == (5, True)
    _look(qapp, seen, press="Cancel")
    assert QInputDialog.getItem(None, "Pick", "Name:", ["a", "b"], 1, False) == ("b", False)


def test_the_window_title_survives_macos(qapp, styled, monkeypatch):
    """Qt drops a QMessageBox's title on macOS; the styled window keeps the one asked for."""
    seen = {}

    def look():
        w = qapp.activeModalWidget()
        seen["window"] = w.windowTitle()
        w.reject()
    from genomebrowser.widgets import dialogs

    box = QMessageBox()
    box.setWindowTitle("Shared team file not found")
    monkeypatch.setattr(QMessageBox, "windowTitle", lambda self: "")   # as on macOS
    box.setText("Find it?")
    QTimer.singleShot(150, look)
    box.exec()
    assert seen["window"] == "Shared team file not found"
    assert dialogs._title_of(box) == "Shared team file not found"


def test_dont_ask_again_tick_and_the_load_annotation_question(qapp, styled, tmp_path):
    """A QMessageBox check box shows bottom left; ticked, "Load annotation" is not
    asked again and the button pressed is used (qian 2026-11-25)."""
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QCheckBox

    from genomebrowser.widgets import gene_editor

    key = gene_editor._LOAD_MODE_KEY
    QSettings().remove(key)

    class Owner:
        owner = None

    def press_edit_ticked():
        w = qapp.activeModalWidget()
        w.findChild(QCheckBox).setChecked(True)
        next(b for b in w.findChildren(QPushButton) if b.text() == "View and edit").click()

    QTimer.singleShot(150, press_edit_ticked)
    path = tmp_path / "a.gff3"
    try:
        assert gene_editor.GeneEditor.ask_mode(Owner(), path) is True
        assert QSettings().value(key) == "edit"
        # asked no more: the answer comes at once (a window would wait here)
        assert gene_editor.GeneEditor.ask_mode(Owner(), path) is True
    finally:
        QSettings().remove(key)
