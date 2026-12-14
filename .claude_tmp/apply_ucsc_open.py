import sys
from pathlib import Path
R = Path(sys.argv[1])
EDITS = {
"editbrowser/widgets/web_open.py": [
("""USE_SESSION = "This is a UCSC session: open it with File › Open genome from the web….\"""",
"""def is_ucsc_session_file(path) -> bool:
    \"\"\"A UCSC session saved to this computer (My Sessions › Save settings to a
    local file).\"\"\"
    return _ucsc_settings_file(str(path)) is not None


def open_ucsc_session_file(parent: QWidget | None, path) -> None:
    \"\"\"Open Session… (or a dropped file) on a UCSC session file: its genome, place
    and tracks, as Open genome from the web does with it.\"\"\"
    win = _window_of(parent)
    line = str(Path(path))
    current = _current_genome_name(win)
    run_with_progress(win or parent, _title(GENOME), "Reading the UCSC session",
                      lambda p, c: resolve([line], current, p, c, GENOME),
                      lambda plan, err: _after_resolve(win or parent, plan, err))


USE_SESSION = "This is a UCSC session: open it with File › Open genome from the web….\""""),
],
"editbrowser/widgets/genome_browser_window.py": [
("""    _SESSION_FILTER = "Session (*.rvgb *.xml);;All files (*)\"""",
"""    _SESSION_FILTER = "Session (*.rvgb *.xml *.txt);;All files (*)\""""),
("""        if not path:
            return
        from editbrowser.backends import web_sessions as _wsx3
""",
"""        if not path:
            return
        from editbrowser.widgets import web_open as _wo

        if _wo.is_ucsc_session_file(path):     # a UCSC session saved to a file
            _wo.open_ucsc_session_file(self, Path(path))
            return
        from editbrowser.backends import web_sessions as _wsx3
"""),
("""        from editbrowser.backends import genome_tracks as gt

        try:
            session, reference = session_for(
                Path(path), self, is_open=lambda s: self._tab_of_session(s) is not None)""",
"""        from editbrowser.backends import genome_tracks as gt
        from editbrowser.widgets import web_open as _wo

        if not gt.is_session_path(Path(path)) and _wo.is_ucsc_session_file(path):
            _wo.open_ucsc_session_file(self, Path(path))   # dropped UCSC session file
            return None
        try:
            session, reference = session_for(
                Path(path), self, is_open=lambda s: self._tab_of_session(s) is not None)"""),
],
"editbrowser/widgets/contig_view.py": [
("""                self, "Open Session", start,
                "Session (*.rvgb *.xml);;All files (*)")""",
"""                self, "Open Session", start,
                "Session (*.rvgb *.xml *.txt);;All files (*)")"""),
],
"editbrowser/widgets/help_dialogs.py": [
("""        ("Online sessions",
         "A session whose genome is a web address is still saved as before (.rvgb); "
         "IGV cannot open it."),""",
"""        ("UCSC sessions",
         "Open Session… also opens a UCSC session saved to a file (UCSC: My Data › "
         "My Sessions › Save settings to a local file): its genome, place and tracks "
         "open from the web, as with File › Open genome from the web…."),
        ("Online sessions",
         "A session whose genome is a web address is still saved as before (.rvgb); "
         "IGV cannot open it."),"""),
],
}
bad = 0
for rel, edits in EDITS.items():
    p = R / rel
    s = p.read_text(encoding="utf-8")
    for old, new in edits:
        if new in s:
            continue
        if s.count(old) != 1:
            print("ANCHOR", rel, s.count(old), old.splitlines()[0][:70]); bad += 1
            continue
        s = s.replace(old, new)
    p.write_text(s, encoding="utf-8")
print("bad", bad)
