"""Statistics of a region: base composition, annotation cover, methylation."""

import time

import pytest

from genomebrowser.backends import genome_tracks as gt
from genomebrowser.backends import region_stats as rs


def test_composition_counts_and_ratios():
    c = rs.composition("ACGTacgtNNxx")
    assert (c.length, c.a, c.c, c.g, c.t, c.n, c.cpg) == (12, 2, 2, 2, 2, 4, 2)
    assert c.gc_percent == 50.0 and abs(c.n_percent - 100 * 4 / 12) < 1e-9
    assert abs(c.cpg_obs_exp - 2 * 8 / (2 * 2)) < 1e-9
    e = rs.composition("")
    assert e.gc_percent is None and e.n_percent is None and e.cpg_obs_exp is None
    assert rs.composition("NNNN").gc_percent is None
    assert rs.composition("AAUU").t == 2 and rs.composition("AATT").cpg_obs_exp is None


def test_merged_length_counts_overlaps_once():
    assert rs.merged_length([]) == 0
    assert rs.merged_length([(0, 10), (5, 15), (20, 25), (22, 23), (25, 30)]) == 25
    assert rs.merged_length([(5, 5), (9, 3)]) == 0


def test_annotation_cover_by_type_clipped_to_the_region(tmp_path):
    gff = tmp_path / "a.gff3"
    gff.write_text(
        "chr1\t.\tLTR\t101\t300\t.\t+\t.\tID=a\n"        # 100..300
        "chr1\t.\tLTR\t251\t400\t.\t+\t.\tID=b\n"        # 250..400, overlaps a
        "chr1\t.\tsatellite\t901\t1100\t.\t+\t.\tID=c\n"  # 900..1100, half outside
        "chr1\t.\tgene\t5001\t6000\t.\t+\t.\tID=d\n"      # outside
        "chr2\t.\tLTR\t1\t1000\t.\t+\t.\tID=e\n")
    t = gt.open_track(gff)
    cov = rs.annotation_cover(t, "chr1", 0, 1000)
    assert cov.features == 3 and cov.covered == 300 + 100
    assert cov.by_kind == [("LTR", 2, 300), ("satellite", 1, 100)]
    assert rs.annotation_cover(t, "chr1", 2000, 3000).features == 0
    assert rs.annotation_cover(t, "chrX", 0, 1000).features == 0
    one = rs.annotation_cover(t, "chr1", 0, 1000, top=1)
    assert one.by_kind == [("LTR", 2, 300), ("other", 1, 100)]


def test_tsv():
    assert rs.as_tsv([("Region", "chr1:1-10"), ("Bases", ""), ("GC", "50 %")]) == \
        "Region\tchr1:1-10\nBases\t\nGC\t50 %\n"


def test_dialog_rows_for_the_selection_with_methylation(qapp, tmp_path):
    pytest.importorskip("PySide6")
    from PySide6.QtGui import QGuiApplication

    from genomebrowser.widgets import contig_view as cv
    from genomebrowser.widgets import region_stats_view as rv
    from tests.test_methylation import CALLS, SEQ, _cx_report

    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "\n".join(SEQ[i:i + 70] for i in range(0, len(SEQ), 70)) + "\n")
    (tmp_path / "a.gff3").write_text("chr1\t.\tLTR\t1001\t1500\t.\t+\t.\tID=a\n")
    cx = _cx_report(tmp_path / "s.CX_report.txt")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [
        {"path": str(tmp_path / "a.gff3")},
        {"path": str(cx), "settings": {"context": "CG", "mod": "m"}},
        {"path": str(cx), "settings": {"context": "CHH", "mod": "m"}}])
    panel = cv.ContigViewPanel(session)
    panel.show()
    for _ in range(300):
        if len(panel.canvas.tracks) >= 3:
            break
        qapp.processEvents()
        time.sleep(0.01)
    region = ("chr1", 1000, 2000)
    rows = rv.region_rows(panel, region, SEQ[1000:2000])
    d = dict(rows)
    assert d["Region"] == "chr1:1,001-2,000" and d["Length"] == "1,000 bp"
    comp = rs.composition(SEQ[1000:2000])
    assert d["GC"] == f"{comp.gc_percent:.2f} %"
    assert d["features"] == "1" and d["covered"] == "500 bp (50.0 %)"
    # one block for the file although two of its contexts are shown
    assert [a for a, b in rows if "CX_report" in a] == ["s.CX_report.txt (5mC)"]
    for ctx in ("CG", "CHG", "CHH"):
        mine = [(m, t) for p, _s, c, m, t in CALLS if 1000 <= p < 2000 and c == ctx]
        pct = 100 * sum(m for m, _ in mine) / sum(t for _, t in mine)
        assert d[ctx] == f"{pct:.1f} % methylated ({len(mine):,} sites)"
    assert ("not counted", f"the region is longer than {rs.MAX_SEQUENCE:,} bp") in \
        rv.region_rows(panel, region, None)
    dlg = rv.RegionStatsDialog(lambda: rows)
    dlg.update_from_view()
    assert dlg.table.rowCount() == len(rows) and dlg.table.item(0, 1).text() == d["Region"]
    dlg.copy_table()
    assert QGuiApplication.clipboard().text() == rs.as_tsv(rows)
    empty = rv.RegionStatsDialog(lambda: None)
    empty.update_from_view()
    assert empty.table.item(0, 0).text() == "No sequence is open."
    panel.close()


def test_tools_menu_opens_the_statistics_of_the_selection(qapp, tmp_path):
    pytest.importorskip("PySide6")
    from genomebrowser.app import WindowManager
    from genomebrowser.widgets import analysis_tools as at

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 500 + "\n")
    m = WindowManager()
    assert m.open_reference(fa)
    win = m.windows[0]
    qapp.processEvents()
    assert "Statistics of the view…" in [a.text() for a in win.tools_menu.actions()]
    win.panel.canvas.set_region_selection(0, 400)
    at.open_region_stats(win)
    d = dict(win._region_stats.rows)
    assert d["Region"] == "chr1:1-400" and d["GC"] == "50.00 %"
    win.panel.canvas.set_region_selection(0, 800)
    win._region_stats.refresh.click()
    assert dict(win._region_stats.rows)["Length"] == "800 bp"
    win._region_stats.close()
    win.close()
