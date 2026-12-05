"""Make the editing track's name cell stand out (tint, edge, pencil, bold name)."""
import sys
from pathlib import Path

f = Path(sys.argv[1]) / "genomebrowser/widgets/genome_tracks_view.py"
s = f.read_text()
assert "EDIT_ACCENT" not in s, "already applied"

def rep(old, new):
    global s
    assert s.count(old) == 1, old[:80]
    s = s.replace(old, new)

rep('NAME_LINE_H = 14        # from one line of a wrapped name to the next\n',
    'NAME_LINE_H = 14        # from one line of a wrapped name to the next\n'
    '# the track being edited: a warm edge and a light tint on its name cell, a pencil\n'
    '# before its bold name (shape and weight too, so it never rests on colour alone)\n'
    'EDIT_ACCENT = "#d9932b"\n'
    'EDIT_TINT_ALPHA = 30\n'
    'EDIT_PENCIL_W = 15      # room the pencil takes before the name\n'
    '\n'
    '\n'
    'def _paint_pencil(p: QPainter, x: float, y: float, color: QColor) -> None:\n'
    '    """A small pencil, 11 px across, pointing down-left, its box at (x, y)."""\n'
    '    p.save()\n'
    '    p.setRenderHint(QPainter.RenderHint.Antialiasing, True)\n'
    '    p.translate(x + 5.5, y + 5.5)\n'
    '    p.rotate(-45)\n'
    '    body = QPainterPath()\n'
    '    body.addRect(QRectF(-2.5, -1.9, 7.0, 3.8))     # the shaft\n'
    '    tip = QPainterPath(QPointF(-2.5, -1.9))\n'
    '    tip.lineTo(QPointF(-6.0, 0.0))\n'
    '    tip.lineTo(QPointF(-2.5, 1.9))\n'
    '    tip.closeSubpath()\n'
    '    p.setPen(Qt.PenStyle.NoPen)\n'
    '    p.setBrush(color)\n'
    '    p.drawPath(body)\n'
    '    p.drawRect(QRectF(5.3, -1.9, 1.4, 3.8))        # the eraser end\n'
    '    p.setPen(QPen(color, 0.9))\n'
    '    p.setBrush(Qt.BrushStyle.NoBrush)\n'
    '    p.drawPath(tip)\n'
    '    p.restore()\n')

# the name without " (editing)": the pencil, edge and note say it
rep('''        name = f"Pinned: {t.name}" if t.settings.get("frozen") else t.name
        samples = tuple(self._sample_label_rows(t, 0, h, fm_small))''',
'''        name = t.name
        if _is_gene_edit(t):
            from genomebrowser.backends.gene_models import TRACK_SUFFIX

            name = name.removesuffix(" " + TRACK_SUFFIX)
        name = f"Pinned: {name}" if t.settings.get("frozen") else name
        samples = tuple(self._sample_label_rows(t, 0, h, fm_small))''')

rep('''            note = f"{n:,} features" if n else "none on this sequence"
        return note''',
'''            note = f"{n:,} features" if n else "none on this sequence"
            if _is_gene_edit(t):
                note = f"Editing, {note}"
        return note''')

rep('''        name, samples, note, legend, rule_below = spec
        p.setFont(font)
        p.setPen(fg)
''',
'''        name, samples, note, legend, rule_below = spec
        editing = _is_gene_edit(t)
        indent = 0
        if editing:
            # a light warm tint over the cell, a solid edge on its left, the pencil,
            # and the name in bold
            accent = QColor(EDIT_ACCENT)
            tint = QColor(accent)
            tint.setAlpha(EDIT_TINT_ALPHA)
            cell_h = max(0.0, h - 2.0)
            p.fillRect(QRectF(0, top, self.label_w - 1, cell_h), tint)
            p.fillRect(QRectF(0, top, 3, cell_h), accent)
            _paint_pencil(p, 6, top + 2.5, QColor(fg))
            indent = EDIT_PENCIL_W
            font = QFont(font)
            font.setBold(True)
            fm = QFontMetrics(font)
        p.setFont(font)
        p.setPen(fg)
''')

rep('''        name_w = self.label_w - 12
        if samples:''',
'''        name_w = self.label_w - 12 - indent
        if samples:''')

rep('''            line = fm.elidedText(line, Qt.TextElideMode.ElideRight,
                                 int(min(self.label_w - 10, room(y_ + 2, y_ + 14))))
            p.drawText(QRectF(6, y_, self.label_w - 10, 16),''',
'''            line = fm.elidedText(line, Qt.TextElideMode.ElideRight,
                                 int(min(self.label_w - 10, room(y_ + 2, y_ + 14)) - indent))
            p.drawText(QRectF(6 + indent, y_, self.label_w - 10 - indent, 16),''')

f.write_text(s)
print("applied to", f)
