import sys, pathlib
root = pathlib.Path(sys.argv[1])
def rep(rel, pairs):
    f = root / rel; s = f.read_text()
    for old, new in pairs:
        assert s.count(old) == 1, (rel, old[:60], s.count(old))
        s = s.replace(old, new)
    f.write_text(s); print("ok", rel)

rep("genomebrowser/ui/palette.py", [
('''    "star": "s",                     # □ violet: an alternative splice site or UTR (qian)
''','''    "star": "s",                     # □ violet: an alternative splice site or UTR (qian)
    "marked": "w",                   # ⚠ amber: marked a problem by hand, kept in the
                                     #   GFF3 from an earlier round (qian 2026-12-04)
'''),
('''    if shape == ".":
        return QColor("#9aa3ad")
''','''    if shape == ".":
        return QColor("#9aa3ad")
    if shape == "w":
        return QColor(WARN_FILL)
'''),
('''    elif s == "s":
        d = k * 0.82''','''    elif s == "w":                      # ⚠ a filled amber triangle with a dark "!"
        top, base = cy - k * 1.02, cy + k * 0.88
        p.setBrush(color)
        p.drawPolygon([QPointF(cx, top), QPointF(cx + k * 1.05, base),
                       QPointF(cx - k * 1.05, base)])
        ink = QPen(QColor(WARN_INK), max(1.0, lw * 0.95))
        ink.setCapStyle(Qt.PenCapStyle.RoundCap)
        p.setPen(ink)
        p.drawLine(QPointF(cx, top + k * 0.62), QPointF(cx, base - k * 0.62))
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(WARN_INK))
        p.drawEllipse(QPointF(cx, base - k * 0.3), lw * 0.55, lw * 0.55)
    elif s == "s":
        d = k * 0.82'''),
('''def mark_color(shape: str, kind: str, ink: QColor | None = None) -> QColor:''',
'''WARN_FILL, WARN_INK = "#f5b400", "#26292e"     # ⚠, the same in both schemes


def mark_color(shape: str, kind: str, ink: QColor | None = None) -> QColor:'''),
('''              isoforms: bool = False, star: bool = False) -> str:''',
'''              isoforms: bool = False, star: bool = False, marked: bool = False) -> str:'''),
('''    * red ✕ (``problem``):''','''    * amber ⚠ (``marked``): marked a problem by hand (the ✕ Problem button), saved in
      the GFF3, so it shows again when the file is opened after a round (qian
      2026-12-04); it wins over ✕;
    * red ✕ (``problem``):'''),
('''        return "approved_problem" if problem else "approved"
    if problem:''','''        return "approved_problem" if problem or marked else "approved"
    if marked:
        return "marked"
    if problem:'''),
])

ge = "genomebrowser/widgets/gene_editor.py"
s = (root / ge).read_text()
old1 = '''                bad, star = _flag_marks(f)
                mk = palette.mark_kind(tr.tag, bad,
                                       isoforms=len(g.transcripts) > 1, star=star)'''
old2 = '''                bad, star = _flag_marks(flag)
                mk = palette.mark_kind(tr.tag, bad,
                                       isoforms=len(g.transcripts) > 1, star=star)'''
for o in (old1, old2):
    assert s.count(o) == 1, o
    s = s.replace(o, o[:-1] + ",\n                                       marked=is_weak(tr))")
old3 = '''        mk = palette.mark_kind(tr.tag, bad, isoforms=len(g.transcripts) > 1, star=star)'''
assert s.count(old3) == 1
s = s.replace(old3, '''        mk = palette.mark_kind(tr.tag, bad, isoforms=len(g.transcripts) > 1, star=star,
                               marked=is_weak(tr))''')
old4 = '''    return "mark:star" if kind == "minor" else "mark:problem"'''
assert s.count(old4) == 1
s = s.replace(old4, '''    if kind == "marked":                # ⚠ marked a problem by hand (qian 2026-12-04)
        return "mark:marked"
    return "mark:star" if kind == "minor" else "mark:problem"''')
old5 = '''                "star": f"<span style='color:{palette.get('minor')}'>□</span> ",
                "isoform": "△ "}.get(palette.mark_kind(
                    t.tag, any(issue_kind(i.text) != "minor" for i in found),
                    isoforms=len(g.transcripts) > 1,'''
assert s.count(old5) == 1
s = s.replace(old5, '''                "star": f"<span style='color:{palette.get('minor')}'>□</span> ",
                "marked": f"<span style='color:{palette.WARN_FILL}'>⚠\\ufe0e</span> ",
                "isoform": "△ "}.get(palette.mark_kind(
                    t.tag, any(issue_kind(i.text) != "minor" for i in found),
                    isoforms=len(g.transcripts) > 1, marked=is_weak(t),''')
(root / ge).write_text(s); print("ok", ge)

rep("genomebrowser/widgets/genome_tracks_view.py", [
('''        kind = palette.mark_kind(tag, bool(kinds - {"minor"}), isoforms=isoforms,
                                 star="minor" in kinds)''',
'''        kind = palette.mark_kind(tag, bool(kinds - {"minor"}), isoforms=isoforms,
                                 star="minor" in kinds, marked="marked" in kinds)'''),
])

rep("genomebrowser/widgets/help_dialogs.py", [
('''        marks = [   # qian 2026-11-20: every mark turns into the green ○ once approved
''','''        marks = [   # qian 2026-11-20: every mark turns into the green ○ once approved
            ("marked", "Marked as a problem before",
             "A curator marked this transcript a problem by hand (✕ Problem), for "
             "example in an earlier round. Kept in the GFF3, so it shows again when "
             "the file is opened. Click ✕ Problem to clear it."),
'''),
])

rep("tests/test_palette.py", [
('''    assert palette.mark_kind("Approved", False, star=True) == "approved"
''','''    assert palette.mark_kind("Approved", False, star=True) == "approved"
    # ⚠ marked a problem by hand, from an earlier round (qian 2026-12-04)
    assert palette.mark_kind("", True, marked=True) == "marked"
    assert palette.mark_kind("", False, isoforms=True, star=True, marked=True) == "marked"
    assert palette.mark_kind("Approved", False, marked=True) == "approved_problem"
'''),
('''                                  "isoform", "minor", "star"])''',
'''                                  "isoform", "minor", "star", "marked"])'''),
('''    if kind in ("problem", "approved_problem"):
        assert any(QColor(c).red() > QColor(c).green() + 60 for c in seen)''',
'''    if kind in ("problem", "approved_problem"):
        assert any(QColor(c).red() > QColor(c).green() + 60 for c in seen)
    if kind == "marked":                # amber fill and the dark "!"
        assert any(QColor(c).red() > 200 and QColor(c).blue() < 80 for c in seen)
        assert any(QColor(c).lightness() < 80 for c in seen)'''),
])
