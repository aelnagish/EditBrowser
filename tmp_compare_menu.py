import sys
p = sys.argv[1]
s = open(p, encoding="utf-8").read()
edits = [
('''            act.toggled.connect(lambda on: self._set_te_track(i, bool(on)))
            menu.setToolTipsVisible(True)
''', '''            act.toggled.connect(lambda on: self._set_te_track(i, bool(on)))
            menu.setToolTipsVisible(True)
        from genomebrowser.backends import other_models

        if other_models.can_compare(t) and any(
                getattr(x, "doc", None) is not None for x in self.canvas.tracks):
            # its gene models weighed against the editing track's (qian 2026-12-05:
            # the user picks which GFF tracks are compared)
            act = menu.addAction("Compare with editing track")
            act.setCheckable(True)
            act.setChecked(other_models.is_compared(t))
            act.setToolTip("Weigh this track's gene models against the editing track's\\n"
                           "A better supported model shows on the Curate card and in\\n"
                           "the problem list (Better model in another track)\\n"
                           "Remembered for this file")
            act.toggled.connect(lambda on: self._set_compare_track(i, bool(on)))
            menu.setToolTipsVisible(True)
'''),
('''    def _sync_track_inspector(self) -> None:
''', '''    def _set_compare_track(self, i: int, on: bool) -> None:
        """Track right-click › Compare with editing track, on this track (or the
        selected ones): the Curate card and the problem list follow."""
        from genomebrowser.backends import other_models

        for j in self._menu_targets(i) or [i]:
            if 0 <= j < len(self.canvas.tracks) and \\
                    other_models.can_compare(self.canvas.tracks[j]):
                other_models.set_compared(self.canvas.tracks[j], on)
        self._remember_tracks()
        genes = getattr(self, "genes", None)
        if genes is not None:
            try:
                genes.recheck()
                genes.refresh()
            except Exception:             # noqa: BLE001 - a Qt handler must not raise
                pass

    def _sync_track_inspector(self) -> None:
'''),
]
for old, new in edits:
    assert s.count(old) == 1, old[:60]
    s = s.replace(old, new)
open(p, "w", encoding="utf-8").write(s)
print("ok")
