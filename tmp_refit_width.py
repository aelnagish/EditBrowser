import sys
p = sys.argv[1]
s = open(p, encoding="utf-8").read()
edits = [
('''class _OrfWatch(QObject):
''', '''class _WidthWatch(QObject):
    """Calls ``on_width`` (once, after the event) when a watched widget's width
    changes: wrapped rows need another height then (qian 2026-12-05: a wider side
    panel left a gap under the card's warnings)."""

    def __init__(self, on_width, parent=None) -> None:
        super().__init__(parent)
        self._on_width = on_width

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        if event.type() == QEvent.Type.Resize and \\
                event.size().width() != event.oldSize().width():
            QTimer.singleShot(0, self._fire)
        return False

    def _fire(self) -> None:
        try:
            self._on_width()
        except Exception:                 # noqa: BLE001 - a Qt handler must not raise
            pass


class _OrfWatch(QObject):
'''),
('''        self._fix_preview = None          # (track, transcript id) of a grey preview
''', '''        self._fix_preview = None          # (track, transcript id) of a grey preview
        # the warnings' rows wrap: their lists fit again when the panel gets wider
        # or narrower (else a gap, or a scroll bar, is left under them)
        self._width_watch = _WidthWatch(self._fit_warnings, self)
        self.issues.installEventFilter(self._width_watch)
        self.fixes.installEventFilter(self._width_watch)
'''),
]
for old, new in edits:
    assert s.count(old) == 1, old[:60]
    s = s.replace(old, new)
open(p, "w", encoding="utf-8").write(s)
print("ok")
