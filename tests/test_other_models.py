"""Other tracks' models on the Curate card (qian 2026-12-04: edit one GFF, copy models
from the others easily): listed with how they differ, previewed on hover, put in place
of the transcript (double-click) or added as an isoform (Alt+double-click), undoable."""

from genomebrowser.backends import gene_models as gm

OTHER = (
    # two exons where the edit track's g2 has one: differs
    "c\thelixer\tgene\t1000\t1400\t.\t+\t.\tID=h1\n"
    "c\thelixer\tmRNA\t1000\t1400\t.\t+\t.\tID=h1.t1;Parent=h1\n"
    "c\thelixer\texon\t1000\t1100\t.\t+\t.\tParent=h1.t1\n"
    "c\thelixer\texon\t1200\t1400\t.\t+\t.\tParent=h1.t1\n"
    "c\thelixer\tCDS\t1050\t1100\t.\t+\t0\tParent=h1.t1\n"
    "c\thelixer\tCDS\t1200\t1300\t.\t+\t1\tParent=h1.t1\n"
    # the same as g3 (one exon 2000-2600, no CDS)
    "c\thelixer\tgene\t2000\t2600\t.\t+\t.\tID=h2\n"
    "c\thelixer\tmRNA\t2000\t2600\t.\t+\t.\tID=h2.t1;Parent=h2\n"
    "c\thelixer\texon\t2000\t2600\t.\t+\t.\tParent=h2.t1\n"
    # the other strand at g2: never listed
    "c\thelixer\tgene\t1000\t1400\t.\t-\t.\tID=h3\n"
    "c\thelixer\tmRNA\t1000\t1400\t.\t-\t.\tID=h3.t1;Parent=h3\n"
    "c\thelixer\texon\t1000\t1400\t.\t-\t.\tParent=h3.t1\n"
)


def _setup(qapp, tmp_path):
    from tests import test_team as tt

    p = tt._panel(qapp, tmp_path / "p", tt.GFF)
    tt._wait(qapp, p, 1)
    p.genes.start_editing(0)
    tt._wait(qapp, p, 2)
    (tmp_path / "p" / "helixer.gff3").write_text(OTHER)
    p._load_tracks([tmp_path / "p" / "helixer.gff3"])
    tt._wait(qapp, p, 3)
    # the user picks the tracks to compare (qian 2026-12-05): ticked here
    from genomebrowser.backends import other_models as om

    src = next(x for x in p.canvas.tracks if x.path.name == "helixer.gff3")
    om.set_compared(src, True)
    return p


def _rows(panel):
    f = panel.fixes
    return [f.item(i).text() for i in range(f.count())]


def test_difference_words():
    from genomebrowser.backends import other_models as om

    t = gm.Transcript("t", "+", exons=[(0, 100), (200, 300), (400, 500)],
                      cds=[(50, 100), (200, 300), (400, 450)])
    assert om.difference(t, t.exons, t.cds) == ""
    assert om.difference(t, [(0, 100), (400, 500)], []) == "skips exon 2; no CDS"
    assert om.difference(t, [(10, 100), (200, 300), (400, 500)], t.cds) == \
        "other start or end"
    assert om.difference(t, t.exons, [(60, 100), (200, 300), (400, 450)]) == \
        "other CDS start"
    assert om.difference(t, t.exons, [(50, 100), (200, 300), (400, 480)]) == \
        "other CDS end"


def test_card_lists_other_models_and_copies_them(qapp, tmp_path, monkeypatch):
    from genomebrowser.backends import other_models as om

    p = _setup(qapp, tmp_path)
    # without reads nothing scores better: no rows (qian 2026-12-05: only better ones)
    p.canvas.show_range(0, 3000)
    p.genes._select(p.genes.track(), "t2")
    assert not p.genes.panel._card_others and not _rows(p.genes.panel)
    monkeypatch.setattr(om, "why_better", lambda mine, other: "more evidence")
    ed = p.genes
    t = ed.track()
    src = next(x for x in p.canvas.tracks if x.path.name == "helixer.gff3")
    p.canvas.show_range(0, 3000)
    # g2 (one exon 1000-1400): Helixer has two exons there
    ed._select(t, "t2")
    rows = _rows(ed.panel)
    assert any(r.startswith("Better model in helixer: ") and "intron" in r for r in rows), rows
    assert not any("h3" in r for r in rows)           # the other strand is not listed
    k = next(i for i, x in enumerate(ed.panel._card_others) if x.tid == "h1.t1")
    # hover / click shows it under the gene, in colour with its CDS
    ed.panel._show_other(k)
    prev = t.previews.get("g2")
    assert prev and prev[0].exons == [(999, 1100), (1199, 1400)]
    assert prev[0].title == "helixer h1.t1"
    # double-click: in place of t2 (keeps its ID, says where it came from)
    ed.panel._apply_other(k, "replace_tx")
    g, tr = t.doc.find("t2")
    assert tr.exons == [(999, 1100), (1199, 1400)] and tr.cds == [(1049, 1100), (1199, 1300)]
    assert "helixer.gff3:h1.t1" in gm.unescape(tr.attrs["copied_from"])
    assert not t.previews                                # the preview went
    # now the same as Helixer: nothing listed
    ed._select(t, "t2")
    assert not ed.panel._card_others
    ed.undo()
    assert t.doc.find("t2")[1].exons == [(999, 1400)]
    # Alt+double-click: an isoform of g2
    ed._select(t, "t2")
    k = next(i for i, x in enumerate(ed.panel._card_others) if x.tid == "h1.t1")
    ed.panel._apply_other(k, "isoform")
    assert len(t.doc.genes["g2"].transcripts) == 2
    assert t.doc.genes["g2"].transcripts[1].exons == [(999, 1100), (1199, 1400)]
    ed.undo()
    # the whole gene as a new gene
    ed._select(t, "t2")
    ed.panel._apply_other(0, "new")
    assert "h1" in t.doc.genes and t.doc.genes["h1"].transcripts[0].id == "h1.t1"
    ed.undo()
    # g3: Helixer has the same model: nothing listed
    ed._select(t, "t3")
    assert not ed.panel._card_others and src is not None


def test_right_click_in_track_offers_in_place_of_the_selected(qapp, tmp_path):
    from PySide6.QtWidgets import QMenu

    p = _setup(qapp, tmp_path)
    ed = p.genes
    t = ed.track()
    src = next(x for x in p.canvas.tracks if x.path.name == "helixer.gff3")
    ed._select(t, "t2")
    idx = src._chroms["c"]
    item = next(idx.items[i] for i in idx.query(999, 1400)
                if (idx.items[i].info or {}).get("ID") == "h1.t1")
    menu = QMenu()
    ed.team.fill_copy_entries(menu, src, item)
    sub = next(a.menu() for a in menu.actions() if a.text() == "Copy to edit track")
    texts = [a.text() for a in sub.actions()]
    assert "In place of t2" in texts, texts
    next(a for a in sub.actions() if a.text() == "In place of t2").trigger()
    assert t.doc.find("t2")[1].exons == [(999, 1100), (1199, 1400)]


def test_rank_recommends_the_model_the_reads_support():
    from genomebrowser.backends import other_models as om

    # the transcript has intron 100-200 that no read shows; 85 reads splice 100-300
    t = gm.Transcript("t2", "+", exons=[(0, 100), (200, 400)])
    junctions = {(100, 300): 85}
    good = om.OtherModel("augustus", None, None, "a1", "a", "+", [(0, 100), (300, 400)],
                         diff="other splice site of intron 1")
    weak = om.OtherModel("braker", None, None, "b1", "b", "+", [(0, 50), (150, 400)],
                         diff="other splice site of intron 1")
    same = om.OtherModel("helixer", None, None, "h1", "h", "+", list(t.exons))
    models = [weak, same, good]
    mine = om.rank(models, t, junctions)
    assert mine.contradicted and mine.tier == 6     # two tracks agree, but contradicted
    assert models[0] is good and good.better
    assert "all 1" not in good.better and "its intron in reads" in good.better
    assert "splice elsewhere" in good.better
    assert not weak.better and models[-1] is same
    # no reads loaded: nothing to recommend
    for m in models:
        m.better = ""
    om.rank(models, t, None)
    assert not any(m.better for m in models)


def test_problem_list_flags_a_better_model(qapp, tmp_path, monkeypatch):
    from genomebrowser.widgets import gene_review

    p = _setup(qapp, tmp_path)
    ed = p.genes
    t = ed.track()
    rv = gene_review.GeneReview(ed)
    g = t.doc.genes["g2"]
    tr = g.transcripts[0]
    # reads splice the Helixer intron (1100-1199) with 40 reads
    issue = rv.better_model(g, tr, {(1100, 1199): 40}, None)
    assert issue is not None and issue.text.startswith("Better model in helixer (h1.t1)")
    assert gene_review.issue_kind(issue.text) == "other"
    assert rv.better_model(g, tr, None, None) is None     # no reads: no word


def test_only_tracks_ticked_for_compare_are_used(qapp, tmp_path):
    from PySide6.QtWidgets import QMenu

    from genomebrowser.backends import other_models as om

    p = _setup(qapp, tmp_path)
    src = next(x for x in p.canvas.tracks if x.path.name == "helixer.gff3")
    i = p.canvas.tracks.index(src)
    assert om.model_tracks(p.canvas.tracks) == [src]
    menu = QMenu()
    p._fill_track_menu(menu, i)
    act = next(a for a in menu.actions() if a.text() == "Compare with editing track")
    assert act.isChecked()
    act.setChecked(False)                               # untick: not compared
    assert om.model_tracks(p.canvas.tracks) == []
    assert not om.is_compared(src)
    # the edit track and its own source file are never offered
    edit = p.genes.track()
    assert not om.can_compare(edit)
    act.setChecked(True)
    assert om.model_tracks(p.canvas.tracks) == [src]
