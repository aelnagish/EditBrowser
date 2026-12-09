"""MAF genome alignment tracks: reading, the index, species, drawing and hover."""

from __future__ import annotations

import gzip
import random

import numpy as np
import pytest
from PySide6.QtCore import QPointF

from genomebrowser.backends import genome_tracks as gt
from genomebrowser.backends import maf_align as ma
from tests.test_genome_tracks_view import _wait_tracks

# reference scaffold_6 (row 1), spB aligned with a mismatch, a deletion and an
# insertion, spC as an e line (bases that do not align)
REF = "ACGTACGTAC" * 30          # 300 bp


def _maf(prefix=True) -> str:
    r = "ref.scaffold_6" if prefix else "scaffold_6"
    b = "spB.chr1" if prefix else "contig_1"
    ref_t = REF[100:110] + "--" + REF[110:120]
    b_t = REF[100:104] + "T" + REF[105:110] + "GG" + REF[110:115] + "---" + REF[118:120]
    lines = ["##maf version=1", "",
             "a score=500",
             f"s {r} 100 20 + 300 {ref_t}",
             f"s {b} 10 {sum(c != '-' for c in b_t)} + 1000 {b_t}"]
    if prefix:
        lines.append("e spC.chrX 50 30 + 900 I")
    lines += ["", "a score=80",
              f"s {r} 200 10 + 300 {REF[200:210]}",
              # reverse strand row: the text is the reverse complement's letters
              f"s {b} 100 10 - 1000 {REF[200:210]}", ""]
    return "\n".join(lines) + "\n"


def test_maf_files_are_known_and_mutation_maf_is_refused(tmp_path):
    p = tmp_path / "a.maf"
    p.write_text(_maf())
    assert gt.track_kind_for(p) == "maf"
    q = tmp_path / "x.txt"
    q.write_text(_maf())
    assert gt.track_kind_for(q) == "maf"
    m = tmp_path / "tcga.maf"
    m.write_text("Hugo_Symbol\tEntrez_Gene_Id\tCenter\nTP53\t7157\tx\n")
    with pytest.raises(gt.TrackError, match="Mutation Annotation"):
        gt.open_track(m)


def test_species_reference_and_base_states(tmp_path):
    p = tmp_path / "a.maf"
    p.write_text(_maf())
    t = gt.open_track(p, reference_names=["scaffold_6"])
    assert isinstance(t, ma.MafTrack)
    assert t.all_species() == ["ref", "spB", "spC"]
    assert t.ref_species == "ref" and t.shown_species() == ["spB", "spC"]
    assert t.resolve("scaffold_6") == "ref.scaffold_6"
    reg = t.region("scaffold_6", 100, 130)
    b = reg.rows["spB"]
    st = b.state[100 - reg.a:120 - reg.a]
    assert list(st[:15]) == [ma.ALIGNED] * 15
    assert list(st[15:18]) == [ma.GAP] * 3                 # deleted in spB
    assert not b.match[104 - reg.a] and chr(b.base[104 - reg.a]) == "T"
    assert b.match[103 - reg.a]
    assert b.ins == {110: 2}                                 # GG before 111 (1-based)
    c = reg.rows["spC"]
    assert set(c.state[100 - reg.a:120 - reg.a].tolist()) == {ma.DOUBLE}
    # hover text: the species' own place
    d = dict(t.describe("scaffold_6", "spB", 104))
    assert d["Sequence"] == "chr1:15" and d["Base"] == "T (reference A)"
    d = dict(t.describe("scaffold_6", "spB", 205))
    assert d["Strand"] == "opposite to the reference"
    # 1000 - 100 - 10 = 890 is the block's forward start; base 6 of 10 read backwards
    assert d["Sequence"] == "chr1:895"
    # the index is kept beside the file and used again
    assert (tmp_path / ("a.maf" + ma.INDEX_SUFFIX)).is_file()


def test_reference_found_from_the_genome_names(tmp_path):
    p = tmp_path / "a.maf"
    p.write_text(_maf())
    t = ma.MafTrack(p, reference_names=["chr1"])
    assert t.ref_species == "spB" and t.shown_species() == ["ref", "spC"]
    t.settings["ref_species"] = "ref"
    assert t.ref_species == "ref"


def test_names_without_species_use_rows(tmp_path):
    p = tmp_path / "last.maf"
    p.write_text(_maf(prefix=False))
    t = ma.MafTrack(p, reference_names=["scaffold_6"])
    assert t.ref_species == "#1" and t.shown_species() == ["#2"]
    assert t.species_label("#2") == "Aligned"
    reg = t.region("scaffold_6", 100, 130)
    assert reg.rows["#2"].ins == {110: 2}


def test_gzip_and_bgzip(tmp_path):
    raw = _maf().encode()
    plain = tmp_path / "p.maf.gz"
    plain.write_bytes(gzip.compress(raw))
    t = ma.MafTrack(plain, reference_names=["scaffold_6"])
    assert ma.is_bgzf(t.data_path) and t.data_path.name == "p.maf.bgz"
    assert t.region("scaffold_6", 100, 130).rows["spB"].ins == {110: 2}
    bg = tmp_path / "b.maf.gz"
    ma.write_bgzf([raw], bg)
    t = ma.MafTrack(bg, reference_names=["scaffold_6"])
    assert t.data_path == bg
    assert t.region("scaffold_6", 100, 130).rows["spB"].ins == {110: 2}


def test_index_matches_a_full_read_on_many_blocks(tmp_path):
    rnd = random.Random(3)
    L = 50_000
    ref = "".join(rnd.choice("ACGT") for _ in range(L))
    lines = ["##maf version=1", ""]
    pos, q = 0, 0
    blocks = []
    while pos < L - 600:
        n = rnd.randint(100, 500)
        o = "".join(c if rnd.random() > 0.1 else rnd.choice("ACGT") for c in ref[pos:pos + n])
        lines += ["a score=1", f"s g.c1 {pos} {n} + {L} {ref[pos:pos + n]}",
                  f"s h.c2 {q} {n} + 99999 {o}", ""]
        blocks.append((pos, pos + n))
        pos += n + rnd.randint(0, 100)
        q += n
    p = tmp_path / "big.maf"
    p.write_text("\n".join(lines))
    t = ma.MafTrack(p, reference_names=["c1"])
    # a gzip of the same, bgzipped in small blocks so lines cross block edges
    bg = tmp_path / "big.maf.bgz"
    data = p.read_bytes()
    ma.write_bgzf([data[i:i + 997] for i in range(0, len(data), 997)], bg)
    t2 = ma.MafTrack(bg, reference_names=["c1"])
    for a in (0, 12_345, 33_000):
        r1 = t.region("c1", a, a + 5000).rows["h"]
        r2 = t2.region("c1", a, a + 5000).rows["h"]
        assert np.array_equal(r1.state, r2.state) and np.array_equal(r1.base, r2.base)
    want = np.zeros(L, dtype=bool)
    for s, e in blocks:
        want[s:e] = True
    reg = t.region("c1", 0, L)
    assert np.array_equal(reg.rows["h"].state[:L - reg.a] == ma.ALIGNED, want[reg.a:])
    over = t.overview("c1", 0, L)
    assert len(over["h"][0]) == len(blocks)


@pytest.fixture
def maf_genome(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">scaffold_6\n" + "\n".join(REF[i:i + 60] for i in range(0, 300, 60)) + "\n")
    (tmp_path / "a.maf").write_text(_maf())
    return fa


def test_maf_track_in_the_browser(qapp, maf_genome):
    from genomebrowser.widgets import contig_view as cv
    from genomebrowser.widgets import maf_view

    session = gt.session_path_for(maf_genome)
    gt.write_session(session, maf_genome, [{"path": str(maf_genome.parent / "a.maf")}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    t = c.tracks[0]
    assert isinstance(t, ma.MafTrack) and not t.warnings
    c.show_range(95, 125)
    qapp.processEvents()
    img = c.viewport().grab().toImage()
    top, h = c._extra_spans[0]
    v = c.verticalScrollBar().value()
    y = int(top + maf_view.TOP_PAD + maf_view.ROW_H // 2 - v)
    # the mismatch (T at 105, 1-based) is tinted with T's colour; the bar before 100 is empty
    assert img.pixelColor(int(c.x_of(104.5)), y + 3).red() > \
        img.pixelColor(int(c.x_of(104.5)), y + 3).green()
    blank = img.pixelColor(int(c.x_of(97.5)), y)
    assert blank == img.pixelColor(int(c.x_of(97.5)), y + 40)
    tip = c.track_tooltip(QPointF(c.x_of(104.5), top + maf_view.TOP_PAD + 4 - v))
    assert tip and "spB" in tip and "chr1:15" in tip
    # the e line: a double line in spC's row
    lab = c._label_note(t)
    assert "2 aligned species" in lab
    from PySide6.QtWidgets import QMenu

    menu = QMenu()
    panel._fill_track_menu(menu, 0)
    labels = [a.text() for a in menu.actions()]
    assert "Reference species" in labels and "Show species" in labels
    assert "Arrange reads" not in labels
    maf_view._toggle_species(panel, 0, "spC", False)
    assert t.shown_species() == ["spB"]
    # a wide view is drawn from the index without error
    c.show_range(0, 300)
    qapp.processEvents()
