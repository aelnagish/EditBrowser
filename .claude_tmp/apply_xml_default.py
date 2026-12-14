import sys
from pathlib import Path
R = Path(sys.argv[1])
EDITS = {
"editbrowser/widgets/genome_browser_window.py": [
('    _SAVE_FILTER = "EditBrowser session (*.rvgb);;IGV session (*.xml)"',
 '    _SAVE_FILTER = "IGV session (*.xml);;EditBrowser session (*.rvgb)"'),
('            start = self.session.parent / f"{self.reference.name}_session.rvgb"',
 '            # saved as IGV sessions, so named like IGV names them (qian 2026-12-13)\n'
 '            start = self.session.parent / f"{self.reference.name}_session.xml"'),
("""            if path and not web and chosen.startswith("IGV") \\
                    and not path.lower().endswith(gt.IGV_SESSION_SUFFIX):
                path = str(Path(path).with_suffix("")) + gt.IGV_SESSION_SUFFIX \\
                    if path.lower().endswith(gt.SESSION_SUFFIX) else path + gt.IGV_SESSION_SUFFIX""",
"""            if path and not web and chosen.startswith("IGV") and not path.lower().endswith(
                    (gt.IGV_SESSION_SUFFIX, gt.SESSION_SUFFIX)):
                path += gt.IGV_SESSION_SUFFIX"""),
],
"editbrowser/widgets/contig_view.py": [
("""            self, "Save genome browser session", str(gt.session_path_for(ref)),
            "EditBrowser session (*.rvgb);;IGV session (*.xml)")""",
"""            self, "Save genome browser session",
            str(gt.session_path_for(ref).with_suffix(gt.IGV_SESSION_SUFFIX)),
            "IGV session (*.xml);;EditBrowser session (*.rvgb)")"""),
],
"editbrowser/widgets/help_dialogs.py": [
("""         "A session whose genome is a file on this computer is saved as an IGV "
         "session (XML), whether its name ends in .rvgb or .xml. IGV opens it with "
         "File › Open Session…; for drag and drop into IGV, save it as an IGV "
         "session (.xml). Files in the session's folder are written relative to it, "
         "so IGV still finds them when the folder is moved."),""",
"""         "A session whose genome is a file on this computer is saved as an IGV "
         "session (.xml), which IGV opens with File › Open Session… or by drag and "
         "drop. Older .rvgb sessions still open, and are written in the same IGV "
         "format when saved. Files in the session's folder are written relative to "
         "it, so IGV still finds them when the folder is moved."),"""),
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
