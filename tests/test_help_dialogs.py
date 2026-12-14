"""Help menu: the Shortcuts window lists every shortcut in the code, and the Colour
and symbol scheme window follows the palette."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parents[1] / "editbrowser"


def _listed() -> set[str]:
    from editbrowser.widgets.help_dialogs import SHORTCUTS

    out: set[str] = set()
    for _title, _when, rows in SHORTCUTS:
        for _what, keys in rows:
            out.update(keys)
    return out


def _std(name: str) -> str:
    return f"std:{name}"


def test_every_action_shortcut_in_the_code_is_listed():
    """Scan the sources for QAction / QShortcut keys: each must be in SHORTCUTS."""
    listed = _listed()
    found: set[str] = set()
    for path in SRC.rglob("*.py"):
        if path.name == "help_dialogs.py":
            continue
        text = path.read_text(encoding="utf-8")
        for m in re.finditer(r'QKeySequence\("([^"]+)"\)', text):
            found.add(m.group(1).replace("\\\\", "\\"))
        for m in re.finditer(r"StandardKey\.(\w+)", text):
            if m.group(1) != "StandardKey":
                found.add(_std(m.group(1)))
        # the gene editor's act(key, text, slot, *keys)
        for m in re.finditer(r'\bact\("\w+", "[^"]+", .+?\)\n', text):
            line = m.group(0)
            for k in re.findall(r'std\.(\w+)', line):
                found.add(_std(k))
            parts = line.split(",", 3)
            tail = parts[3] if len(parts) == 4 else ""      # the keys, after the slot
            for k in re.findall(r'"([^"]+)"', tail):
                found.add(k)
    # macOS also takes ⌘[ / ⌘] as Meta+[ / Meta+]: listed as Ctrl+[ / Ctrl+]
    found -= {"Meta+[", "Meta+]"}
    missing = sorted(found - listed)
    assert not missing, f"shortcuts missing from Help > Shortcuts: {missing}"


def test_every_key_handler_is_listed():
    """Keys handled in keyPressEvent (tracks, sessions, pop-ups) are listed too."""
    listed = _listed()
    names = {"Key_B": "B", "Key_S": "S", "Key_Escape": "Esc", "Key_Delete": "Delete",
             "Key_Backspace": "Backspace", "Key_Return": "Return", "Key_Enter": "Return"}
    for path in SRC.rglob("*.py"):
        for key in re.findall(r"Qt\.Key\.(Key_\w+)", path.read_text(encoding="utf-8")):
            assert key in names, f"{path.name}: {key} not described in Help > Shortcuts"
            want = names[key]
            assert any(want == k or k.endswith("+" + want) or ("+" + want + "+") in k
                       for k in listed), f"{want} ({key}) missing from Help > Shortcuts"


def test_key_caps_follow_the_platform():
    from editbrowser.widgets.help_dialogs import caps_for, shortcut_text

    assert shortcut_text("Ctrl+Shift+E", mac=True) == "⇧⌘E"
    assert shortcut_text("Alt+Shift+J", mac=True) == "⌥⇧J"
    assert shortcut_text("Ctrl+Shift+E", mac=False) == "Ctrl+Shift+E"
    assert caps_for("Alt+Wheel", mac=True) == [("⌥", "key"), ("Wheel", "mouse")]
    assert caps_for("Ctrl+\\", mac=False) == [("Ctrl", "key"), ("\\", "key")]


def test_help_menu_after_view(qapp, tmp_path):
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    win = GenomeBrowserWindow(None, None)
    try:
        titles = [a.text() for a in win.menuBar().actions()]
        # macOS order: File, Edit, View, the app's own menus, Help last (qian 2026-12-13)
        assert titles[-1] == "&Help"
        items = [a.text() for a in win.help_menu.actions()]
        assert items == ["Manual", "Shortcuts", "Colour and symbol scheme", "Gene checks"]
        sc = win.show_shortcuts()
        assert sc.isVisible() and len(sc.sections) >= 6
        assert win.show_shortcuts() is sc            # brought forward, not a second one
        sc.search.setText("approve")
        shown = [s.title for s in sc.sections if not s.isHidden()]
        assert shown == ["Gene editing: changes"]
        sc.search.setText("zzzz-nothing")
        assert not sc.empty.isHidden()
        sc.close()
        cw = win.show_colour_scheme()
        assert cw.isVisible()
        # the checks are apart from the colours (qian 2026-11-24)
        assert not {"Intron checks", "CDS checks"} & {s.title for s in cw.sections}
        cw.close()
        gc = win.show_gene_checks()
        assert [s.title for s in gc.sections] == ["Intron checks", "CDS checks",
                                                  "TE checks", "Protein checks",
                                                  "Predicted isoforms"]
        gc.search.setText("deletes intron")
        assert [s.title for s in gc.sections if not s.isHidden()] == ["Predicted isoforms"]
        gc.close()
        # Help › Manual: one topic per entry on the left, searched (qian 2026-11-24)
        mw = win.show_manual()
        assert mw.isVisible() and win.show_manual() is mw
        assert [s.title for s in mw.sections] == ["Predict isoforms from reads",
                                                  "How isoforms are predicted",
                                                  "Check genes against proteins",
                                                  "Files the gene editor makes",
                                                  "Q&A: team gene curation",
                                                  "Compare two genomes (synteny)",
                                                  "Show a genome alignment (MAF)",
                                                  "Open files from the web",
                                                  "Genome and annotation files",
                                                  "The top bar",
                                                  "Menus and side panel",
                                                  "Dark mode and background",
                                                  "Sessions and IGV",
                                                  "Pictures of many regions"]
        mw.search.setText("pre-mRNA")
        assert [s.title for s in mw.sections if not s.isHidden()] == [
            "How isoforms are predicted"]
        # the team Q&A (qian 2026-11-26): the questions curators ask, searchable
        mw.search.setText("deleted many genes")
        assert [s.title for s in mw.sections if not s.isHidden()] == [
            "Q&A: team gene curation"]
        mw.search.setText("_history_db.sqlite")         # qian 2026-12-05
        assert [s.title for s in mw.sections if not s.isHidden()] == [
            "Files the gene editor makes"]
        mw.close()
    finally:
        win.close()
        win.deleteLater()


def test_team_questions_answer_the_two_asked_and_use_no_dot_separator():
    """qian 2026-11-26: two members on one gene, and many genes deleted and synced."""
    from editbrowser.widgets.help_dialogs import MANUAL

    qa = next(steps for title, _n, steps in MANUAL if title.startswith("Q&A"))
    questions = [q for q, _a in qa]
    assert any("same gene at the same time" in q for q in questions)
    assert any("deleted many genes" in q for q in questions)
    assert any("lines in History" in q for q in questions)      # the tree (qian)
    # solo curation first, a team later (qian 2026-11-30)
    assert any("curated some genes alone" in q for q in questions)
    assert any("splits" in q for q in questions) and any("join" in q for q in questions)
    assert all(q.endswith("?") and a for q, a in qa)
    assert not any("·" in q + a for q, a in qa)


@pytest.mark.parametrize("scheme", ["classic", "colorblind"])
def test_colour_window_follows_the_palette(qapp, scheme):
    from editbrowser.ui import palette
    from editbrowser.widgets.help_dialogs import ColourSchemeWindow, Swatch

    old = palette.apply(scheme)
    try:
        w = ColourSchemeWindow(None, ("#112233", "#445566"))
        assert w.scheme == scheme
        sw = [s for s in w.findChildren(Swatch) if s.kind == "base" and s.text == "C"]
        assert sw and sw[0].colors[0].name() == palette.colors(scheme)["bases"]["C"].lower()
        genes = [s for s in w.findChildren(Swatch) if s.kind == "gene"]
        assert genes[0].colors[0].name() == "#112233"
        # the other scheme can be looked at without changing the one in use
        other = [k for k, _ in palette.SCHEMES if k != scheme][0]
        w.show_scheme(other)
        assert palette.current() == scheme
        ins = [s for s in w.findChildren(Swatch) if s.kind == "insertion" and not s.isHidden()]
        assert ins[-1].colors[0].name() == palette.colors(other)["insertion"].lower()
        w.search.setText("helitron")
        assert [s.title for s in w.sections if not s.isHidden()] == ["Repeats (TE classes)"]
        w.close()
    finally:
        palette.apply(old)
