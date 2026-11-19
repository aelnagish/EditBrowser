"""Message boxes: a bold headline, the explanation in normal weight."""

from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QLabel, QMessageBox


def test_long_message_splits_into_headline_and_normal_text(qapp):
    from genomebrowser.ui.message_boxes import install_message_box_style, split_message

    assert split_message("One line") == ("One line", "")
    assert split_message("Question?\n\nWhy.\n\nMore.") == ("Question?", "Why.\n\nMore.")
    install_message_box_style(qapp)
    seen = {}

    def look():
        box = qapp.activeModalWidget()
        if isinstance(box, QMessageBox):
            seen["text"] = box.text()
            seen["info"] = box.informativeText()
            info = box.findChild(QLabel, "qt_msgbox_informativelabel")
            seen["bold"] = info.font().bold() if info is not None else None
            box.accept()

    QTimer.singleShot(200, look)
    QMessageBox.warning(None, "Sort and index", "Could not sort x.bam\n\nThe disk is full.")
    assert seen == {"text": "Could not sort x.bam", "info": "The disk is full.",
                    "bold": False}

    box = QMessageBox()
    box.setText("Sort and index it before opening?")
    box.setInformativeText("GenomeBrowser needs a sorted BAM.")
    QTimer.singleShot(200, lambda: (look(), None))
    seen.clear()
    box.exec()
    assert seen["text"] == "Sort and index it before opening?"
    assert seen["bold"] is False
