"""Figures for a list of regions, and sessions that find their files after a move."""

import json
import shutil
import time

import pytest

from genomebrowser.backends import genome_tracks as gt
from genomebrowser.backends import region_list as rl


def test_regions_from_bed_and_locus_lines(tmp_path):
    f = tmp_path / "r.bed"
    f.write_text("# comment\ntrack name=x\nchr1\t100\t200\tgeneA\t0\t+\n"
                 "chr2 5 50\n"
                 "chr1:1,001-2,000 my array\nchr3:10..20\n"
                 "nonsense line\nchr1\t50\t50\n\n")
    regions, problems = rl.read_regions(f)
    assert regions == [("chr1", 100, 200, "geneA"), ("chr2", 5, 50, ""),
                       ("chr1", 1000, 2000, "my array"), ("chr3", 9, 20, "")]
    assert len(problems) == 2 and problems[0].startswith("line 7")
    assert rl.file_stem("chr1", 1000, 2000, "my array/1") == "my_array_1_chr1_1001-2000"
    assert rl.file_stem("scaffold|1", 0, 10) == "scaffold_1_1-10"


def test_session_finds_its_files_after_the_folder_moves(tmp_path):
    old = tmp_path / "project"
    (old / "tracks").mkdir(parents=True)
    fa = old / "g.fa"
    fa.write_text(">chr1\nACGTACGT\n")
    gff = old / "tracks" / "a.gff3"
    gff.write_text("chr1\t.\tgene\t1\t8\t.\t+\t.\tID=g\n")
    elsewhere = tmp_path / "elsewhere.gff3"
    elsewhere.write_text("chr1\t.\tgene\t1\t8\t.\t+\t.\tID=h\n")
    session = old / "g.rvgb"
    gt.write_session(session, fa, [{"path": str(gff)}, {"path": str(elsewhere)}])
    assert json.loads(session.read_text())["written_in"] == str(old.resolve())
    same = gt.read_session(session)
    assert same["reference"] == str(fa) and same["tracks"][0]["path"] == str(gff)
    new = tmp_path / "sent to a colleague"
    shutil.move(str(old), str(new))
    got = gt.read_session(new / "g.rvgb")
    assert got["reference"] == str(new / "g.fa")
    assert got["tracks"][0]["path"] == str(new / "tracks" / "a.gff3")
    assert got["tracks"][1]["path"] == str(elsewhere)          # still where it was
    # a file that is gone everywhere keeps its path (the app says it is missing)
    elsewhere.unlink()
    assert gt.read_session(new / "g.rvgb")["tracks"][1]["path"] == str(elsewhere)
    # an older session without the note: a file beside the session is still found
    data = json.loads((new / "g.rvgb").read_text())
    del data["written_in"]
    (new / "g.rvgb").write_text(json.dumps(data))
    assert gt.read_session(new / "g.rvgb")["reference"] == str(new / "g.fa")


def test_a_figure_per_region_and_the_view_goes_back(qapp, tmp_path):
    pytest.importorskip("PySide6")
    from genomebrowser.app import WindowManager
    from genomebrowser.widgets import analysis_tools as at

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2500 + "\n>chr2\n" + "ACGT" * 1000 + "\n")
    (tmp_path / "a.gff3").write_text("chr1\t.\tgene\t1001\t2000\t.\t+\t.\tID=g;Name=G\n")
    m = WindowManager()
    assert m.open_reference(fa)
    win = m.windows[0]
    win.panel._load_tracks([tmp_path / "a.gff3"])
    for _ in range(300):
        if win.panel.canvas.tracks:
            break
        qapp.processEvents()
        time.sleep(0.01)
    assert "Figures for a list of regions…" in [a.text() for a in win.tools_menu.actions()]
    c = win.panel.canvas
    c.show_range(100, 600)
    qapp.processEvents()
    before = c.visible_span()
    out = tmp_path / "figs"
    out.mkdir()
    regions = [("chr1", 1000, 2000, "G"), ("chr2", 0, 500, ""), ("chr9", 0, 10, ""),
               ("chr1", 1000, 2000, "G")]
    seen = []
    written, skipped = at.batch_export(win.panel, regions, out, ".png", settle=0.05,
                                       margin=0.1, progress=lambda d, t: seen.append((d, t)))
    assert [p.name for p in written] == ["G_chr1_1001-2000.png", "chr2_1-500.png",
                                         "G_chr1_1001-2000_2.png"]
    assert all(p.stat().st_size > 500 for p in written)
    assert skipped == ["chr9:1-10: no such sequence"] and seen[-1] == (4, 4)
    assert c.model.ref_id == "chr1" and c.visible_span() == before
    written, _ = at.batch_export(win.panel, regions[:1], out, ".svg", settle=0.0)
    assert written[0].suffix == ".svg" and b"<svg" in written[0].read_bytes()[:400]
    stopped, _ = at.batch_export(win.panel, regions, out, ".png", settle=0.0,
                                 progress=lambda d, t: False)
    assert stopped == []
    win.close()
