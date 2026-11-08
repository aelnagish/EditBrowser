"""genome_vcs: commits, branches, feature-level diff, semantic merge, resolve, revert,
and two curators working offline through a shared copy."""

from pathlib import Path

import pytest

from genome_vcs import Repository, VCSError
from genome_vcs import serialization as ser
from genome_vcs.merge import merge_transcripts

GFF = """##gff-version 3
##sequence-region chr1 1 100000
chr1\tsrc\tgene\t1000\t3000\t.\t+\t.\tID=g1;Name=A
chr1\tsrc\tmRNA\t1000\t3000\t.\t+\t.\tID=g1.t1;Parent=g1
chr1\tsrc\texon\t1000\t1500\t.\t+\t.\tParent=g1.t1
chr1\tsrc\texon\t2000\t3000\t.\t+\t.\tParent=g1.t1
chr1\tsrc\tCDS\t1100\t1500\t.\t+\t0\tParent=g1.t1
chr1\tsrc\tCDS\t2000\t2800\t.\t+\t2\tParent=g1.t1
chr1\tsrc\tmRNA\t1000\t3000\t.\t+\t.\tID=g1.t2;Parent=g1
chr1\tsrc\texon\t1000\t3000\t.\t+\t.\tParent=g1.t2
chr1\tsrc\tgene\t5000\t6000\t.\t-\t.\tID=g2
chr1\tsrc\tmRNA\t5000\t6000\t.\t-\t.\tID=g2.t1;Parent=g2
chr1\tsrc\texon\t5000\t6000\t.\t-\t.\tParent=g2.t1
chr2\tsrc\trepeat_region\t10\t500\t.\t+\t.\tID=te1
"""


def edit(path: Path, old: str, new: str) -> None:
    s = path.read_text()
    assert old in s, old
    path.write_text(s.replace(old, new, 1))


@pytest.fixture
def ann(tmp_path):
    p = tmp_path / "a" / "genes.curated.gff3"
    p.parent.mkdir()
    p.write_text(GFF)
    return p


def test_units_round_trip():
    units = ser.split_units(GFF)
    assert set(units) == {"g1", "g2", "te1", ser.HEADER}
    assert units["g1"].count("\n") == 8
    again = ser.split_units(ser.join_units(units))
    assert again == units


def test_commit_diff_history(ann):
    repo = Repository.init(ann, "qian")
    assert repo.commit("nothing") is None
    edit(ann, "exon\t2000\t3000\t.\t+\t.\tParent=g1.t1", "exon\t2100\t3000\t.\t+\t.\tParent=g1.t1")
    edit(ann, "ID=g2\n", "ID=g2;last_curator=qian\n")         # a stamp alone is no change
    [ch] = repo.status()
    assert ch.unit == "g1" and ch.kind == "changed"
    assert "g1.t1: exon 2,000-3,000 -> 2,100-3,000" in ch.details
    c2 = repo.commit("move exon 2")
    edit(ann, "chr2\tsrc\trepeat_region\t10\t500\t.\t+\t.\tID=te1\n", "")
    c3 = repo.commit("drop te1")
    kinds = {c.unit: c.kind for c in repo.diff(repo.log()[-1].id, c3)}
    assert kinds == {"g1": "changed", "te1": "removed"}
    assert [c.id for c, _t in repo.history("g1")] == [c2, repo.log()[-1].id]
    assert [c.message for c in repo.log()] == ["drop te1", "move exon 2", "Start curation"]


def test_branch_switch_and_revert(ann):
    repo = Repository.init(ann, "qian")
    repo.create_branch("curator/qian")
    repo.switch("curator/qian")
    edit(ann, "Name=A", "Name=B")
    c = repo.commit("rename")
    repo.switch("main")
    assert "Name=A" in ann.read_text()
    repo.switch("curator/qian")
    assert "Name=B" in ann.read_text()
    new, skipped = repo.revert(c)
    assert new and not skipped and "Name=A" in ann.read_text()
    repo.restore(c, ["g1"])
    assert "Name=B" in ann.read_text()
    edit(ann, "Name=B", "Name=C")
    with pytest.raises(VCSError):
        repo.switch("main")                       # uncommitted work


def test_transcript_level_merge():
    units = ser.split_units(GFF)
    base = units["g1"]
    ours = base.replace("exon\t1000\t1500\t.\t+\t.\tParent=g1.t1",
                        "exon\t900\t1500\t.\t+\t.\tParent=g1.t1")
    ours = ours.replace("mRNA\t1000\t3000\t.\t+\t.\tID=g1.t1", "mRNA\t900\t3000\t.\t+\t.\tID=g1.t1")
    theirs = base.replace("chr1\tsrc\tmRNA\t1000\t3000\t.\t+\t.\tID=g1.t2;Parent=g1\n"
                          "chr1\tsrc\texon\t1000\t3000\t.\t+\t.\tParent=g1.t2\n", "")
    got = merge_transcripts(base, ours, theirs)
    assert "g1.t2" not in got and "\t900\t" in got
    assert got.splitlines()[0].split("\t")[3] == "900"        # gene span follows
    # the same transcript changed differently: no merge
    other = base.replace("exon\t1000\t1500\t.\t+\t.\tParent=g1.t1",
                         "exon\t950\t1500\t.\t+\t.\tParent=g1.t1")
    assert merge_transcripts(base, ours, other) is None


def test_two_curators_offline(tmp_path, ann):
    """qian sets up, shares to a folder; lee joins from it; both edit; they merge each
    other's work, settle a conflict, and end with the same annotation."""
    qian = Repository.init(ann, "qian")
    shared = qian.make_shared(tmp_path / "shared" / "team.gvcs")
    qian.create_branch("curator/qian")
    qian.switch("curator/qian")

    lee = Repository.clone(shared, tmp_path / "lee", "lee")
    lee_file = lee.working
    assert lee_file.read_text() == ann.read_text()
    lee.create_branch("curator/lee")
    lee.switch("curator/lee")

    # qian: moves an exon of g1.t1 and renames g2; lee: drops g1.t2, renames g2, adds g3
    edit(ann, "exon\t2000\t3000\t.\t+\t.\tParent=g1.t1", "exon\t2050\t3000\t.\t+\t.\tParent=g1.t1")
    edit(ann, "ID=g2\n", "ID=g2;Name=qian_name\n")
    qian.commit("qian's edits")
    qian.push()
    edit(lee_file, "chr1\tsrc\tmRNA\t1000\t3000\t.\t+\t.\tID=g1.t2;Parent=g1\n"
                   "chr1\tsrc\texon\t1000\t3000\t.\t+\t.\tParent=g1.t2\n", "")
    edit(lee_file, "ID=g2\n", "ID=g2;Name=lee_name\n")
    lee_file.write_text(lee_file.read_text() +
                        "chr1\tsrc\tgene\t8000\t9000\t.\t+\t.\tID=g3\n")
    lee.commit("lee's edits")
    lee.push()

    assert "curator/lee" in qian.fetch()
    got = qian.merge("curator/lee")
    assert got.kind == "conflicts" and [c.unit for c in got.conflicts] == ["g2"]
    text = ann.read_text()
    assert "g1.t2" not in text and "2050" in text and "ID=g3" in text   # merged by itself
    assert "qian_name" in text                                       # ours until settled
    with pytest.raises(VCSError):
        qian.finish_merge()
    assert qian.resolve({"g2": "theirs"}) == 0
    qian.finish_merge()
    qian.push()

    lee.fetch()
    done = lee.merge("curator/qian")
    assert done.kind == "fast-forward"
    assert ser.split_units(lee_file.read_text()) == ser.split_units(ann.read_text())
    assert "lee_name" in lee_file.read_text()
    # history knows who did what
    assert {c.author for c in lee.log()} == {"qian", "lee"}


def test_push_refuses_to_overwrite_newer_work(tmp_path, ann):
    qian = Repository.init(ann, "qian")
    shared = qian.make_shared(tmp_path / "team.gvcs")
    lee = Repository.clone(shared, tmp_path / "lee", "lee")
    edit(lee.working, "Name=A", "Name=L")
    lee.commit("lee on main")
    lee.push()
    edit(ann, "Name=A", "Name=Q")
    qian.commit("qian on main")
    with pytest.raises(VCSError):
        qian.push()
    qian.fetch()
    got = qian.merge("shared/main")
    assert got.kind == "conflicts"
    qian.resolve({"g1": "ours"})
    qian.finish_merge()
    qian.push()


def test_overlapping_new_genes_warn(tmp_path, ann):
    qian = Repository.init(ann, "qian")
    shared = qian.make_shared(tmp_path / "team.gvcs")
    lee = Repository.clone(shared, tmp_path / "lee", "lee")
    lee.create_branch("curator/lee")
    lee.switch("curator/lee")
    lee.working.write_text(lee.working.read_text() +
                           "chr1\tsrc\tgene\t8000\t9000\t.\t+\t.\tID=lee1\n")
    lee.commit("new")
    lee.push()
    ann.write_text(ann.read_text() + "chr1\tsrc\tgene\t8500\t9500\t.\t+\t.\tID=qian1\n")
    qian.commit("new")
    qian.fetch()
    got = qian.merge("curator/lee")
    assert got.kind == "merged" and any("overlap" in w for w in got.warnings)
