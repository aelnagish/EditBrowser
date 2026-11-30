import ast, hashlib, sys
write = "--write" in sys.argv
EDITS = {
 "genomebrowser/widgets/help_dialogs.py": [
  ('''        ("Two people on one computer?",
''', '''        ("I already curated some genes alone, then start a team. What happens?",
         "Nothing is lost. Start a team project saves your edits and copies the "
         "annotation as it is now into your own folder; that copy, with every edit "
         "and status you made alone, is the team's starting version, and the shared "
         "file is made from it. You become the manager. If you had approved genes, "
         "you are asked once whether they count as confirmed (✓✓); if not, they stay "
         "approved by you. Blocks that hold your earlier work become yours, and a "
         "block whose genes are all approved is marked finished. Members who join "
         "get this starting version, so they see your edits and statuses from the "
         "first moment. History begins at the start of the team: the edits you made "
         "alone are part of the first save point and are not listed one by one. The "
         "file you edited alone stays where it was, unchanged from then on."),
        ("Two people on one computer?",
'''),
 ],
 "tests/test_help_dialogs.py": [
  ('''    assert any("lines in History" in q for q in questions)      # the tree (qian)
''', '''    assert any("lines in History" in q for q in questions)      # the tree (qian)
    # solo curation first, a team later (qian 2026-11-30)
    assert any("curated some genes alone" in q for q in questions)
'''),
 ],
}
for f, pairs in EDITS.items():
    s = open(f, encoding="utf-8").read()
    bad = [a[:60] for a, b in pairs if s.count(a) != 1]
    if bad:
        print("NOT APPLIED", f, bad); continue
    for a, b in pairs:
        s = s.replace(a, b)
    ast.parse(s)
    if write:
        open(f, "w", encoding="utf-8").write(s)
    print("ok", f, hashlib.md5(s.encode("utf-8")).hexdigest())
