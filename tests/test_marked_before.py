"""A transcript marked a problem by hand in an earlier round (curation_flag=problem in
the GFF3) shows the amber ⚠ when the file is opened again (qian 2026-12-04)."""

from __future__ import annotations


def test_marked_before_shows_the_warning_sign(qapp, tmp_path):
    from genomebrowser.widgets import gene_editor as ge
    from tests import test_team as tt

    gff = tt.GFF.replace("ID=t2;Parent=g2",
                         "ID=t2;Parent=g2;curation_flag=problem;"
                         "curation_reason=Intron 1: no reads")
    panel = tt._panel(qapp, tmp_path / "w", gff)
    tt._wait(qapp, panel, 1)
    panel.genes.start_editing(0)
    tt._wait(qapp, panel, 2)
    g = panel.genes
    t = g.track()
    assert ge.is_weak(t.doc.find("t2")[1])
    g.review.schedule()
    g.review.finish_now()
    lst = g.panel.list
    lst.set_scope("")
    for mode in ("all", "check"):
        lst.set_mode(mode)
        lst.fill()
        rows = {r[5]: r for r in lst.model.rows}
        assert rows["t2"][3] == "mark:marked"
        assert rows.get("t1", (0, 0, 0, ""))[3] != "mark:marked"
    g.go_to_transcript("t2")
    g.refresh()
    assert "⚠" in g.panel.title._parts[1]            # on the card, before the name
