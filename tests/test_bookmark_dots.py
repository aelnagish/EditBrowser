"""Bookmark dots on the Genome list: smaller, and View › Display › Show bookmark dots."""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QCoreApplication, QSettings
from PySide6.QtWidgets import QApplication

from editbrowser.widgets import genome_navigator as gn


def _app():
    app = QApplication.instance() or QApplication([])
    QCoreApplication.setOrganizationName("EditBrowserTest")
    QCoreApplication.setApplicationName("bookmark_dots_test")
    QSettings().remove(gn.BOOKMARK_DOTS_KEY)
    return app


def _dot_pixels(m) -> int:
    img = m.grab().toImage()
    n = 0
    for y in range(img.height()):
        for x in range(img.width()):
            c = img.pixelColor(x, y)
            if c.red() > 180 and c.green() < 90 and c.blue() < 90:
                n += 1
    return n


def test_dots_are_small_and_can_be_hidden():
    _app()
    assert gn.bookmark_dots_shown() is True          # default on
    m = gn.ChromosomeMap()
    m.resize(300, 60)
    m.set_chroms([("chr1", 1000), ("chr2", 500)])
    m.marks = [("chr1", 500, "#e03030")]
    on = _dot_pixels(m)
    assert 0 < on <= 30                               # radius 2.5: about 20 px
    gn.set_bookmark_dots_shown(False)
    assert gn.bookmark_dots_shown() is False
    assert _dot_pixels(m) == 0
    gn.set_bookmark_dots_shown(True)
    assert _dot_pixels(m) == on


def test_display_tab_has_no_dots_row():
    """qian 2026-12-15: no row on the Display tab; the switch is View › Display."""
    _app()
    from editbrowser.widgets.layout_panel import LayoutPanel

    lp = LayoutPanel()
    assert not hasattr(lp, "bm_dots")
    lp._restore_defaults()                            # noqa: SLF001
    assert gn.bookmark_dots_shown()
