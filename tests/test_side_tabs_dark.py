"""The rail's side tabs can be read on a dark window as on a light one."""

import pytest

pytest.importorskip("PySide6")

from PySide6.QtGui import QColor, QPalette  # noqa: E402

from genomebrowser.widgets import genome_navigator as gn  # noqa: E402


def _ink(tabs, index):
    """How far the pixels of one tab stray from its background (0: nothing drawn)."""
    img = tabs.grab().toImage()
    r = tabs._rects()[index].adjusted(3, 3, -3, -3)
    base = tabs.palette().color(QPalette.ColorRole.Base)
    far = 0
    for y in range(int(r.top()), int(r.bottom())):
        for x in range(int(r.left()), int(r.right())):
            c = img.pixelColor(x, y)
            far = max(far, abs(c.lightness() - base.lightness()))
    return far


@pytest.mark.parametrize("window,base,text", [("#ececec", "#ffffff", "#000000"),
                                              ("#1e1e1e", "#2b2b2b", "#f0f0f0")])
def test_names_of_the_tabs_behind_stand_out_from_their_background(qapp, window, base, text):
    tabs = gn._SideTabs(["Browse", "Bookmarks", "Display", "Find"])
    pal = tabs.palette()
    pal.setColor(QPalette.ColorRole.Window, QColor(window))
    pal.setColor(QPalette.ColorRole.Base, QColor(base))
    pal.setColor(QPalette.ColorRole.WindowText, QColor(text))
    pal.setColor(QPalette.ColorRole.Mid, QColor("#808080"))
    tabs.setPalette(pal)
    tabs.resize(tabs.minimumSizeHint().width() + 4, tabs.minimumSizeHint().height() + 10)
    tabs.show()
    qapp.processEvents()
    for i in (1, 2, 3):                     # the tabs behind the one in front
        assert _ink(tabs, i) > 90, (window, i)
    tabs.close()
