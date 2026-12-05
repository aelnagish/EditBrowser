"""Any feature track can be marked as transposable elements (track right-click ›
Denote as TEs), as a RepeatMasker .out is: TE colours and colour key, and
the TE overlap check of genes (qian 2026-12-05)."""

from __future__ import annotations

import pytest

from tests.test_genome_tracks_view import genome  # noqa: F401 - fixture

from genomebrowser.backends import gene_models as gm
from genomebrowser.backends import genome_tracks as gt
from genomebrowser.backends import te_classes as tc

TE_GFF = (
    "##gff-version 3\n"
    "chr1\tEDTA\tLTR_retrotransposon\t1101\t1250\t.\t+\t.\t"
    "ID=te1;Name=TE_00001;Classification=LTR/Gypsy\n"
    "chr1\tEDTA\tTIR_transposon\t1251\t1300\t.\t-\t.\tID=te2;Classification=DNA/DTA\n"
    "chr1\tRepeatMasker\tsimilarity\t1401\t1450\t.\t+\t.\t"
    "ID=te3;Target=Motif:Tad1-20_BG 1 50\n"
    "chr1\tTRF\tsimple_repeat\t1451\t1600\t.\t+\t.\tID=sr1\n"
)


@pytest.fixture(autouse=True)
def _own_settings(tmp_path, monkeypatch):
    from PySide6.QtCore import QSettings

    ini = str(tmp_path / "te.ini")
    monkeypatch.setattr(tc, "_settings", lambda: QSettings(ini, QSettings.Format.IniFormat))


def _track(tmp_path):
    p = tmp_path / "repeats.gff3"
    p.write_text(TE_GFF)
    return gt.open_track(p)


def test_a_gff_counts_as_tes_only_when_marked_and_is_remembered(tmp_path):
    t = _track(tmp_path)
    assert tc.can_mark_te(t) and not tc.is_te_track(t)
    tx = gm.Transcript("t", strand="+", exons=[(1000, 1300), (1400, 1600)],
                       cds=[(1000, 1300), (1400, 1600)])
    assert gm.te_hits([t], "chr1", tx.start, tx.end) is None       # check off
    tc.set_te_track(t, True)
    hits = gm.te_hits([t], "chr1", tx.start, tx.end)
    # class from Classification=; no class known: Unknown (still a TE); simple repeat out
    assert sorted(h[2] for h in hits) == ["DNA/DTA", "LTR/Gypsy", "Unknown"]
    texts = [i.text for i in gm.check_transcript(tx, None, None, te=hits)]
    assert any(x.startswith("Overlaps TE: 50% of CDS") for x in texts), texts
    # opened again (no session setting): remembered for the file
    again = gt.open_track(t.path)
    assert tc.is_te_track(again)
    tc.set_te_track(again, False)
    assert not tc.is_te_track(gt.open_track(t.path))
    # the session's own setting wins
    third = gt.open_track(t.path)
    third.settings["te"] = True
    assert tc.is_te_track(third)


def test_marked_gff_is_coloured_and_keyed_by_te_class(tmp_path):
    from genomebrowser.widgets.genome_tracks_view import GenomeTracksMixin

    t = _track(tmp_path)
    tc.set_te_track(t, True)
    counts = tc.te_kind_counts(t)
    assert counts["LTR/Gypsy"] == 1 and counts["Unknown"] == 1

    class V:
        type_colors: dict = {}
        _repeat_legend = GenomeTracksMixin._repeat_legend
        _ann_color_ids = GenomeTracksMixin._ann_color_ids

    rows = V()._repeat_legend(t)
    assert rows[0] == (tc.TE_CATEGORY_COLORS["LTR"], "LTR")
    ix = t.index("chr1")
    v = V()
    plain = v._ann_color_ids(ix)
    assert "LTR_retrotransposon" in ix._ann_kind_names.values()
    te = v._ann_color_ids(ix, te=True)          # rebuilt when the mark changes
    names = ix._ann_kind_names
    assert {names[c] for c in te.tolist()} >= {"LTR/Gypsy", "DNA/DTA", "Unknown"}
    assert len(plain) == len(te)


def test_repeatmasker_and_gene_edit_tracks_have_no_menu_tick():
    class Rm:
        kind, format = gt.KIND_ANNOTATION, "repeatmasker"
        settings: dict = {}

    class Edit:
        kind, format, editable = gt.KIND_ANNOTATION, "annotation", True
        settings: dict = {}

    assert tc.is_te_track(Rm()) and not tc.can_mark_te(Rm())
    assert not tc.can_mark_te(Edit()) and not tc.is_te_track(Edit())


def test_track_menu_has_the_transposable_elements_tick(qapp, genome, tmp_path):
    from PySide6.QtWidgets import QMenu

    from tests.test_genome_tracks_view import _browser

    _session, panel = _browser(qapp, genome)
    i = next(k for k, t in enumerate(panel.canvas.tracks) if t.name == "a.gff3")
    t = panel.canvas.tracks[i]
    menu = QMenu()
    panel._fill_track_menu(menu, i)
    act = next(a for a in menu.actions() if a.text() == "Denote as TEs")
    assert act.isCheckable() and not act.isChecked()
    act.toggle()
    assert t.settings["te"] is True and tc.is_te_track(t)
    panel.canvas.viewport().grab()            # paints with TE colours, no error
    menu2 = QMenu()
    panel._fill_track_menu(menu2, i)
    assert next(a for a in menu2.actions()
                if a.text() == "Denote as TEs").isChecked()
    # the PAF track has no such tick
    j = next(k for k, x in enumerate(panel.canvas.tracks) if x.name == "r.paf")
    menu3 = QMenu()
    panel._fill_track_menu(menu3, j)
    assert not [a for a in menu3.actions() if a.text() == "Denote as TEs"]
    panel.close()


def test_menu_item_tip_shows_as_the_hover_card(qapp):
    """A menu item's tooltip is the app's rounded hover card, beside the menu (qian:
    the system box looked out of place); items without their own tip show none."""
    from PySide6.QtCore import QPoint
    from PySide6.QtGui import QHelpEvent
    from PySide6.QtCore import QEvent
    from PySide6.QtWidgets import QApplication, QMenu

    from genomebrowser.widgets.track_item_popup import install_tooltip_cards

    cards = install_tooltip_cards(qapp)
    menu = QMenu()
    plain = menu.addAction("Expanded")
    act = menu.addAction("Denote as TEs")
    act.setToolTip("Treat this track as transposable elements\nRemembered for this file")
    menu.setToolTipsVisible(True)
    menu.popup(QPoint(100, 100))
    qapp.processEvents()
    at = menu.actionGeometry(act).center()
    ev = QHelpEvent(QEvent.Type.ToolTip, at, menu.mapToGlobal(at))
    QApplication.sendEvent(menu, ev)
    assert cards._tip is not None and cards._tip.lines[0].startswith("Treat this track")
    assert cards._tip.isWindow() and cards._tip.isVisible()
    at2 = menu.actionGeometry(plain).center()
    QApplication.sendEvent(menu, QHelpEvent(QEvent.Type.ToolTip, at2, menu.mapToGlobal(at2)))
    assert cards._tip is None                    # its text only: no card
    menu.close()
