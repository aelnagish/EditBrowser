"""Methylation calls: modkit bedMethyl and Bismark files, context from the file or
from the reference, read whole or by window."""

import random

import numpy as np
import pytest

from genomebrowser.backends import genome_tracks as gt
from genomebrowser.backends import methylation as me

RNG = random.Random(4)
SEQ = "".join(RNG.choice("ACGT") for _ in range(6000))
SEQ = SEQ[:3000] + "N" * 20 + SEQ[3020:]
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def _context(pos, strand):
    """The definition, base by base: None when the site is not a cytosine."""
    if strand == 1:
        if SEQ[pos] != "C" or pos + 2 >= len(SEQ):
            return None
        a, b = SEQ[pos + 1], SEQ[pos + 2]
    else:
        if SEQ[pos] != "G" or pos - 2 < 0:
            return None
        a, b = COMP[SEQ[pos - 1]], COMP[SEQ[pos - 2]]
    if a == "G":
        return "CG"
    if "N" in (a, b):
        return None
    return "CHG" if b == "G" else "CHH"


def _calls():
    """Every cytosine on both strands: (pos, strand, context, modified, total)."""
    out = []
    rng = random.Random(9)
    for pos in range(2, len(SEQ) - 2):
        for strand in (1, -1):
            ctx = _context(pos, strand)
            if ctx is None:
                continue
            total = rng.randint(1, 30)
            p = {"CG": 0.85, "CHG": 0.4, "CHH": 0.05}[ctx]
            mod = sum(rng.random() < p for _ in range(total))
            out.append((pos, strand, ctx, mod, total))
    return out


CALLS = _calls()


@pytest.fixture
def fasta(tmp_path):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1 test\n" + "\n".join(SEQ[i:i + 70] for i in range(0, len(SEQ), 70))
                  + "\n>chr2\nACGTACGTAC\n")
    return fa


def _bedmethyl(path, motif=False, spaces=False):
    lines = []
    for pos, strand, ctx, mod, total in CALLS:
        s = "+" if strand == 1 else "-"
        code = f"m,{ctx},0" if motif else "m"
        head = f"chr1\t{pos}\t{pos + 1}\t{code}\t{total}\t{s}\t{pos}\t{pos + 1}\t255,0,0"
        tail = [str(total), f"{100 * mod / total:.2f}", str(mod), str(total - mod),
                "0", "0", "0", "0", "0"]
        lines.append(head + "\t" + (" " if spaces else "\t").join(tail))
    path.write_text("\n".join(lines) + "\n")
    return path


def _cx_report(path):
    path.write_text("".join(
        f"chr1\t{pos + 1}\t{'+' if st == 1 else '-'}\t{mod}\t{tot - mod}\t{ctx}\tCNN\n"
        for pos, st, ctx, mod, tot in CALLS))
    return path


def _cov(path):
    path.write_text("".join(
        f"chr1\t{pos + 1}\t{pos + 1}\t{100 * mod / tot:.4f}\t{mod}\t{tot - mod}\n"
        for pos, st, ctx, mod, tot in CALLS))
    return path


def _expected(start, end, n, ctx):
    mod, tot = np.zeros(n), np.zeros(n)
    for pos, _st, c, m, t in CALLS:
        if start <= pos < end and (ctx == "all" or c == ctx):
            col = min(n - 1, (pos - start) * n // (end - start))
            mod[col] += m
            tot[col] += t
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(tot > 0, 100 * mod / tot, np.nan)


def _same(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return a.shape == b.shape and np.array_equal(np.isnan(a), np.isnan(b)) and \
        np.allclose(a[~np.isnan(a)], b[~np.isnan(b)], atol=1e-3)


def test_the_three_layouts_are_told_apart_and_other_files_are_not_taken(tmp_path):
    assert me.sniff(_bedmethyl(tmp_path / "a.bed")) == "bedmethyl"
    assert me.sniff(_bedmethyl(tmp_path / "b.bed", spaces=True)) == "bedmethyl"
    assert me.sniff(_cx_report(tmp_path / "c.CX_report.txt")) == "bismark_cx"
    assert me.sniff(_cov(tmp_path / "d.cov")) == "bismark_cov"
    others = {
        "bed6.bed": "chr1\t10\t20\tgene1\t0\t+\nchr1\t30\t40\tgene2\t0\t-\n",
        "bed6n.bed": "chr1\t10\t20\t55\t7\t+\n",
        "bed12.bed": "chr1\t0\t100\tt1\t0\t+\t0\t100\t0\t2\t10,20,\t0,80,\n",
        "x.bedgraph": "chr1\t0\t100\t3.5\n",
        "x.txt": "some notes\nabout nothing\n",
        "blast.tsv": "q1\tchr1\t99.0\t100\t1\t0\t1\t100\t200\t299\t1e-50\t180\n",
        "empty.txt": "",
    }
    for name, text in others.items():
        (tmp_path / name).write_text(text)
        assert me.sniff(tmp_path / name) is None, name
    assert gt.track_kind_for(tmp_path / "a.bed") == "methylation"
    assert gt.track_kind_for(tmp_path / "bed6.bed") == "annotation"
    assert gt.track_kind_for(tmp_path / "bed12.bed") == "annotation"
    assert gt.track_kind_for(tmp_path / "x.bedgraph") == "bedgraph"


def test_context_from_the_reference_matches_the_definition(fasta):
    fai = gt.fasta_index(fasta)["chr1"]
    mm = np.memmap(fasta, dtype=np.uint8, mode="r")
    # strand given
    s = me.Sites([c[0] for c in CALLS], [c[1] for c in CALLS], [me.UNKNOWN] * len(CALLS),
                 [c[3] for c in CALLS], [c[4] for c in CALLS], [ord("m")] * len(CALLS))
    me.classify(mm, fai, s)
    want = sorted((c[0], c[1], c[2]) for c in CALLS)
    got = sorted((int(p), int(st), me.CONTEXTS[int(x)])
                 for p, st, x in zip(s.pos, s.strand, s.ctx) if x != me.UNKNOWN)
    assert got == want
    # strand not given (a coverage file): taken from the base, C forward, G reverse
    pos = sorted({c[0] for c in CALLS})
    s = me.Sites(pos, [0] * len(pos), [me.UNKNOWN] * len(pos), [1] * len(pos),
                 [2] * len(pos), [ord("m")] * len(pos))
    me.classify(mm, fai, s)
    by_pos = {c[0]: (c[1], c[2]) for c in CALLS}
    for p, st, x in zip(s.pos.tolist(), s.strand.tolist(), s.ctx.tolist()):
        assert (st, me.CONTEXTS[x]) == by_pos[p]
    # not a cytosine, or past the ends: left unknown
    odd = [i for i, b in enumerate(SEQ) if b in "AT"][:50] + [-3, len(SEQ) + 5]
    s = me.Sites(odd, [1] * len(odd), [me.UNKNOWN] * len(odd), [1] * len(odd),
                 [1] * len(odd), [ord("m")] * len(odd))
    me.classify(mm, fai, s)
    assert set(s.ctx.tolist()) == {me.UNKNOWN}


@pytest.mark.parametrize("make,needs_ref", [(_cx_report, False), (_bedmethyl, True),
                                            (_cov, True)])
def test_whole_file_values_per_context(tmp_path, fasta, make, needs_ref):
    f = me.MethylationFile(make(tmp_path / "calls.txt"), fasta)
    assert f.contigs() == ["chr1"] and f.needs_reference() == needs_ref
    assert f.pairs == [("m", "CG"), ("m", "CHG"), ("m", "CHH")]
    for ctx in ("CG", "CHG", "CHH", "all"):
        for start, end, n in ((0, 6000, 60), (1234, 1300, 66), (2990, 3040, 5),
                              (5000, 6000, 1)):
            got = f.signal("chr1", "chr1", start, end, n, context=ctx)
            assert _same(got, _expected(start, end, n, ctx)), (ctx, start, end, n)
    assert np.isnan(f.signal("chrX", "chrX", 0, 100, 10)).all()
    # the level of each context is what was put in
    cg = np.nanmean(f.signal("chr1", "chr1", 0, 6000, 1, context="CG"))
    chh = np.nanmean(f.signal("chr1", "chr1", 0, 6000, 1, context="CHH"))
    assert 80 < cg < 90 and chh < 10


def test_bedmethyl_made_with_motifs_needs_no_reference(tmp_path):
    f = me.MethylationFile(_bedmethyl(tmp_path / "m.bed", motif=True))
    assert not f.needs_reference() and f.pairs == [
        ("m", "CG"), ("m", "CHG"), ("m", "CHH")]
    assert _same(f.signal("chr1", "chr1", 0, 6000, 40, context="CHG"),
                 _expected(0, 6000, 40, "CHG"))


def test_without_a_reference_a_plain_file_is_one_track_of_all_sites(tmp_path):
    f = me.MethylationFile(_cov(tmp_path / "x.cov"))
    assert f.pairs == [("m", "all")] and f.needs_reference() and not f.has_reference()
    assert _same(f.signal("chr1", "chr1", 0, 6000, 30), _expected(0, 6000, 30, "all"))


def test_minimum_coverage_and_other_modifications(tmp_path, fasta):
    p = tmp_path / "two.bed"
    rows = []
    for pos, strand, ctx, mod, total in CALLS[:400]:
        s = "+" if strand == 1 else "-"
        for code, m in (("m", mod), ("h", 0), ("a", 1)):
            rows.append(f"chr1\t{pos}\t{pos + 1}\t{code}\t{total}\t{s}\t{pos}\t{pos + 1}\t"
                        f"255,0,0\t{total}\t0.0\t{m}\t{total - m}\t0\t0\t0\t0\t0\n")
    p.write_text("".join(rows))
    f = me.MethylationFile(p, fasta)
    assert f.pairs == [("m", "CG"), ("m", "CHG"), ("m", "CHH"), ("h", "CG"), ("h", "CHG"),
                       ("h", "CHH"), ("a", "all")]
    end = CALLS[399][0] + 1
    h = f.signal("chr1", "chr1", 0, end, 10, context="CG", code="h")
    assert np.nanmax(h) == 0
    lo = f.signal("chr1", "chr1", 0, end, 1, context="all", code="m", min_cov=1)
    hi = f.signal("chr1", "chr1", 0, end, 1, context="all", code="m", min_cov=20)
    kept = [(m, t) for _p, _s, _c, m, t in CALLS[:400] if t >= 20]
    assert abs(float(hi[0]) - 100 * sum(m for m, _ in kept) / sum(t for _, t in kept)) < 1e-3
    assert lo[0] != hi[0]


def test_indexed_file_by_window_and_sampled_when_wide(tmp_path, fasta, monkeypatch):
    pysam = pytest.importorskip("pysam")
    plain = _cx_report(tmp_path / "big.CX_report.txt")
    gz = pysam.tabix_index(str(plain), seq_col=0, start_col=1, end_col=1,
                           keep_original=True, force=True)
    monkeypatch.setattr(me, "BLOCK", 512)
    monkeypatch.setattr(me, "MAX_BLOCKS", 4)
    monkeypatch.setattr(me, "_BLOCK_CACHE", 3)
    f = me.MethylationFile(gz, fasta)
    assert f._whole is None and f.contigs() == ["chr1"]
    assert f.pairs == [("m", "CG"), ("m", "CHG"), ("m", "CHH")]
    for ctx in ("CG", "CHG", "CHH", "all"):
        for start, end, n in ((1000, 2500, 50), (0, 512, 7), (500, 530, 30), (2000, 2001, 1)):
            assert not f.sampled(start, end)
            got = f.signal("chr1", "chr1", start, end, n, context=ctx)
            assert _same(got, _expected(start, end, n, ctx)), (ctx, start, end, n)
    assert len(f._blocks) <= 3
    totals = f.region_totals("chr1", "chr1", 1000, 2500)
    for ctx in ("CG", "CHG", "CHH"):
        mine = [(m, t) for p, _s, c, m, t in CALLS if 1000 <= p < 2500 and c == ctx]
        assert totals[ctx] == (len(mine), sum(m for m, _ in mine), sum(t for _, t in mine))
    # a wide view is sampled: fewer sites read, the same picture in the large
    assert f.sampled(0, 6000) and f.region_totals("chr1", "chr1", 0, 6000) == {}
    monkeypatch.setattr(me, "SAMPLE_BP", 64)
    wide = f.signal("chr1", "chr1", 0, 6000, 20, context="CG")
    assert np.isfinite(wide).sum() >= 15 and 70 < np.nanmean(wide) < 95
    assert np.nanmean(f.signal("chr1", "chr1", 0, 6000, 20, context="CHH")) < 15
    again = f.signal("chr1", "chr1", 0, 6000, 20, context="CG")
    assert _same(wide, again)


def test_a_file_too_large_to_read_whole_says_how_to_index_it(tmp_path, monkeypatch):
    p = _cx_report(tmp_path / "huge.CX_report.txt")
    monkeypatch.setattr(me, "WHOLE_FILE_LIMIT", 100)
    with pytest.raises(me.MethylationError) as e:
        me.MethylationFile(p)
    assert "tabix -s 1 -b 2 -e 2" in str(e.value) and "bgzip" in str(e.value)
    assert "tabix -p bed" in me.index_help(tmp_path / "a.bed", "bedmethyl")
    assert "-e 3" in me.index_help(tmp_path / "a.cov.gz", "bismark_cov")


def test_tracks_one_per_context_and_back_from_a_session(tmp_path, fasta):
    p = _bedmethyl(tmp_path / "pileup.bed")
    t = gt.open_track(p, reference_fasta=fasta)
    assert isinstance(t, gt.MethylationTrack) and t.kind == gt.KIND_SIGNAL
    assert t.context == "CG" and t.name == "pileup.bed · CG 5mC"
    assert t.settings["range_max"] == 100.0 and t.settings["range_min"] == 0.0
    more = t.more_tracks()
    assert [m.context for m in more] == ["CHG", "CHH"] and more[0]._file is t._file
    assert len({x.settings["color"] for x in [t] + more}) == 3
    assert _same(more[1].signal("chr1", 0, 6000, 25), _expected(0, 6000, 25, "CHH"))
    assert t.signal("nope", 0, 10, 5) is None
    # a session names the context: one track, no others
    saved = more[0].to_json()
    back = gt.open_track(p, reference_fasta=fasta, settings=saved["settings"])
    assert back.context == "CHG" and back.more_tracks() == [] and back.name == more[0].name
    assert _same(back.signal("chr1", 100, 900, 16), _expected(100, 900, 16, "CHG"))
    chg = next(c for c in CALLS if c[2] == "CHG" and CALLS.count(c) == 1)
    assert abs(back.value_at("chr1", chg[0]) - 100 * chg[3] / chg[4]) < 1e-3
    cg = next(c for c in CALLS if c[2] == "CG")
    assert back.value_at("chr1", cg[0]) is None          # not this track's context
    with pytest.raises(gt.TrackError):
        gt.MethylationTrack(tmp_path / "ref.fa")
