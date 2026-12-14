"""Hooks for IGV sessions: python apply_hooks.py <repo root>. Each edit is a plain
string replacement; an edit already applied is skipped; a missing anchor stops."""
import sys
from pathlib import Path

R = Path(sys.argv[1])
EDITS = {
"editbrowser/app.py": [
("""        if suffix == gt.SESSION_SUFFIX:
            reference = session_reference(path)""",
"""        if gt.is_session_path(path):     # .rvgb, or a session IGV saved (.xml)
            reference = session_reference(path)"""),
("""        if path.suffix.lower() == gt.SESSION_SUFFIX:
            self.open_path(path)""",
"""        if gt.is_session_path(path):
            self.open_path(path)"""),
],
"editbrowser/widgets/genome_browser_window.py": [
("""                ".vcf.gz", ".gff", ".gff3", ".gtf", ".bed", ".rvgb", ".rvmap")""",
"""                ".vcf.gz", ".gff", ".gff3", ".gtf", ".bed", ".rvgb", ".rvmap", ".xml")"""),
("""    path = Path(path).expanduser()
    if path.suffix.lower() == gt.SESSION_SUFFIX:
        ref = session_reference(path)""",
"""    path = Path(path).expanduser()
    if gt.is_session_path(path):        # .rvgb, or a session IGV saved (.xml)
        ref = session_reference(path)"""),
("""    _SESSION_FILTER = "Genome browser session (*.rvgb);;All files (*)\"""",
"""    _SESSION_FILTER = "Session (*.rvgb *.xml);;All files (*)"
    # local sessions are written in IGV's format whatever the name; .xml is what IGV
    # itself names them (an online session, genome from the web, stays .rvgb)
    _SAVE_FILTER = "EditBrowser session (*.rvgb);;IGV session (*.xml)\""""),
("""            path, _ = QFileDialog.getSaveFileName(self, "Save Session", str(start),
                                                  self._SESSION_FILTER)
        if not path:
            return None
        out = Path(path)
        if out.suffix.lower() != gt.SESSION_SUFFIX:
            out = out.with_name(out.name + gt.SESSION_SUFFIX)""",
"""            web = _wf.is_web_path(self.reference)
            path, chosen = QFileDialog.getSaveFileName(
                self, "Save Session", str(start),
                "EditBrowser session (*.rvgb)" if web else self._SAVE_FILTER)
            if path and not web and chosen.startswith("IGV") \\
                    and not path.lower().endswith(gt.IGV_SESSION_SUFFIX):
                path = str(Path(path).with_suffix("")) + gt.IGV_SESSION_SUFFIX \\
                    if path.lower().endswith(gt.SESSION_SUFFIX) else path + gt.IGV_SESSION_SUFFIX
        if not path:
            return None
        out = Path(path)
        if out.suffix.lower() not in (gt.SESSION_SUFFIX, gt.IGV_SESSION_SUFFIX):
            out = out.with_name(out.name + gt.SESSION_SUFFIX)"""),
    ("""        if session_reference(Path(path)) is None:
            QMessageBox.warning(self, "Open Session",""",
"""        from editbrowser.backends import web_sessions as _wsx3

        # (an IGV session naming a genome such as hg38 opens it from UCSC)
        if session_reference(Path(path)) is None and not _wsx3.genome_url_of(Path(path)):
            QMessageBox.warning(self, "Open Session","""),
],
"editbrowser/widgets/contig_view.py": [
("""        if self._path.suffix.lower() == gt.SESSION_SUFFIX:
            self._load_session(self._path)""",
"""        if gt.is_session_path(self._path):
            self._load_session(self._path)"""),
("""            "Genome browser session (*.rvgb)")
        if not target:
            return
        if not target.endswith(gt.SESSION_SUFFIX):
            target += gt.SESSION_SUFFIX""",
"""            "EditBrowser session (*.rvgb);;IGV session (*.xml)")
        if not target:
            return
        if not target.lower().endswith((gt.SESSION_SUFFIX, gt.IGV_SESSION_SUFFIX)):
            target += gt.IGV_SESSION_SUFFIX if _f.startswith("IGV") else gt.SESSION_SUFFIX"""),
("""                self, "Open Session", start,
                "Genome browser session (*.rvgb);;All files (*)")""",
"""                self, "Open Session", start,
                "Session (*.rvgb *.xml);;All files (*)")"""),
],
"editbrowser/widgets/sessions_panel.py": [
("""                         "The genome, tracks, view and bookmarks, as a .rvgb file",""",
"""                         "The genome, tracks, view and bookmarks, as a session file "
                         "that IGV can open too","""),
("""                         "Open a saved genome browser session (.rvgb)", compact=False)""",
"""                         "Open a saved session (.rvgb, or an IGV session .xml)",
                         compact=False)"""),
("""        self.empty = QLabel("No stored sessions yet. Save the current view, or Load… "
                            "a .rvgb file.", self)""",
"""        self.empty = QLabel("No stored sessions yet. Save the current view, or Load… "
                            "a session file.", self)"""),
("""                           "No stored sessions yet. Save the current view, or Load… "
                           "a .rvgb file.")""",
"""                           "No stored sessions yet. Save the current view, or Load… "
                           "a session file.")"""),
("""        if not name.endswith(gt.SESSION_SUFFIX):
            name += gt.SESSION_SUFFIX
        target = path.with_name(name)""",
"""        keep = path.suffix if path.suffix.lower() == gt.IGV_SESSION_SUFFIX \\
            else gt.SESSION_SUFFIX
        if not name.lower().endswith(keep.lower()):
            name += keep
        target = path.with_name(name)"""),
],
"tests/test_web_files.py": [
("""    data = json.loads(sess.read_text())
    assert data["tracks"][0]["url"] == url""",
"""    data = gt.load_session_data(sess)      # an IGV session file with our part inside
    assert data["tracks"][0]["url"] == url"""),
],
"tests/test_genome_tabs.py": [
("""    data = json.loads(first.session.read_text())""",
"""    data = gt.load_session_data(first.session)"""),
],
"tests/test_regions_and_sessions.py": [
("""    assert json.loads(session.read_text())["written_in"]""",
"""    assert gt.load_session_data(session)["written_in"]"""),
("""    data = json.loads((new / "g.rvgb").read_text())""",
"""    data = gt.load_session_data(new / "g.rvgb")"""),
],
"editbrowser/cli.py": [
("""help="reference FASTA or browser session (.rvgb)")""",
"""help="reference FASTA or browser session (.rvgb, or IGV .xml)")"""),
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

# ---- Help › Manual topic (help_dialogs.py) and its test
MANUAL_TOPIC = '''MANUAL.append(
    ("Sessions and IGV", "File › Save Session…, Open Session…, and the Sessions tab", [
        ("Saved in IGV's format",
         "A session whose genome is a file on this computer is saved as an IGV "
         "session (XML), whether its name ends in .rvgb or .xml. IGV opens it with "
         "File › Open Session…; for drag and drop into IGV, save it as an IGV "
         "session (.xml). Files in the session's folder are written relative to it, "
         "so IGV still finds them when the folder is moved."),
        ("What IGV shows",
         "The genome, the place in view, and the tracks IGV can read from this "
         "computer: GFF, GTF, BED, VCF, BAM and CRAM with their index, bigWig, "
         "bedGraph, bigBed and peak files, with their names, order, colours, heights, "
         "display mode, data range and shown or hidden. Bookmarks become IGV regions "
         "of interest."),
        ("What only EditBrowser shows",
         "Files from the web, missing files, BAM files without an index, and formats "
         "IGV cannot read (RepeatMasker .out, MAF, PAF, BLAST tables, methylation "
         "calls, GenBank) are left out of the IGV part, so IGV opens the session "
         "without an error. They are kept with bookmark notes, recent places and all "
         "EditBrowser track settings in a part of the file that IGV skips."),
        ("Opening IGV sessions",
         "Open Session… and the Sessions tab also open sessions IGV saved (.xml). "
         "EditBrowser shows the genome, the place, the tracks it can read, their "
         "names, colours, heights, display mode and data range, and IGV's regions of "
         "interest as bookmarks. An IGV genome name such as hg38, or a GenArk "
         "accession, opens from UCSC. What EditBrowser cannot show (for example "
         ".seg or .tdf files) stays in the file for IGV when EditBrowser saves it."),
        ("Online sessions",
         "A session whose genome is a web address is still saved as before (.rvgb); "
         "IGV cannot open it."),
    ]))


'''
p = R / "editbrowser/widgets/help_dialogs.py"
s = p.read_text(encoding="utf-8")
if '("Sessions and IGV",' not in s:
    anchor = "\n\ndef show_manual(owner"
    assert s.count(anchor) == 1, "manual anchor"
    s = s.replace(anchor, "\n\n" + MANUAL_TOPIC.rstrip("\n") + "\n" + anchor, 1)
    p.write_text(s, encoding="utf-8")
p = R / "tests/test_help_dialogs.py"
s = p.read_text(encoding="utf-8")
old = '''                                                  "Dark mode and background"]'''
new = '''                                                  "Dark mode and background",
                                                  "Sessions and IGV"]'''
if new not in s:
    assert s.count(old) == 1, "test anchor"
    s = s.replace(old, new)
    p.write_text(s, encoding="utf-8")
print("manual ok")
