"""Region lists, and sessions that find their files after a move."""

import json
import shutil

from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import region_list as rl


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
    assert gt.load_session_data(session)["written_in"] == str(old.resolve())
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
    data = gt.load_session_data(new / "g.rvgb")
    del data["written_in"]
    (new / "g.rvgb").write_text(json.dumps(data))
    assert gt.read_session(new / "g.rvgb")["reference"] == str(new / "g.fa")

