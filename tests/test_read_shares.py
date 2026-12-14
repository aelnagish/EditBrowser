"""Mismatch and methylated C shares of a BAM's reads, on its coverage track."""

import array
import time

import numpy as np
import pytest

pysam = pytest.importorskip("pysam")

from editbrowser.backends import genome_tracks as gt  # noqa: E402
from editbrowser.backends import read_shares as rsh  # noqa: E402

REF_LEN = 3000


def _comp(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _make_bam(tmp_path, *, mods: bool = True):
    rng = np.random.default_rng(3)
    ref = "".join(rng.choice(list("ACGT"), REF_LEN))
    ref = ref[:500] + "A" + ref[501:]                      # a known base at 500
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + ref + "\n")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": REF_LEN}]}
    unsorted = tmp_path / "u.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for k in range(50):                                 # 50 reads over 500
            s = 470 + (k % 10)
            seq = list(ref[s:s + 60])
            if k < 20:                                      # 40 % show G at 500
                seq[500 - s] = "G"
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"r{k}"
            a.reference_id = 0
            a.reference_start = s
            a.cigarstring = "60M"
            a.query_sequence = "".join(seq)
            a.query_qualities = pysam.qualitystring_to_array("I" * 60)
            a.flag = 16 if k % 2 else 0
            a.mapping_quality = 60
            out.write(a)
        if mods:
            # forward read at 1000: calls on its 1st and 3rd C (implicit "."):
            # 1st methylated, 2nd not looked at -> unmodified, 3rd unmodified
            s = 1000
            seq = ref[s:s + 80]
            cs = [i for i, b in enumerate(seq) if b == "C"]
            a = pysam.AlignedSegment(out.header)
            a.query_name = "m1"
            a.reference_id = 0
            a.reference_start = s
            a.cigarstring = "80M"
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * 80)
            a.flag = 0
            a.mapping_quality = 60
            a.set_tag("MM", "C+m.,0,1;")
            a.set_tag("ML", array.array("B", [230, 20]))
            out.write(a)
            # reverse read at 2000: as sequenced it reads the complement, so its C
            # bases sit on the reference's G; first C methylated ("?": only listed)
            s = 2000
            seq = ref[s:s + 80]                             # stored as the reference
            sequenced = _comp(seq)
            first_c = sequenced.index("C")
            g_at = s + (len(seq) - 1 - first_c)             # the reference G
            a = pysam.AlignedSegment(out.header)
            a.query_name = "m2"
            a.reference_id = 0
            a.reference_start = s
            a.cigarstring = "80M"
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * 80)
            a.flag = 16
            a.mapping_quality = 60
            a.set_tag("MM", "C+m?,0;")
            a.set_tag("ML", array.array("B", [240]))
            out.write(a)
    bam = tmp_path / "s.bam"
    pysam.sort("-o", str(bam), str(unsorted))
    pysam.index(str(bam))
    meta = {"ref": ref, "cs": [1000 + i for i in cs] if mods else [],
            "g_at": g_at if mods else None}
    return fa, bam, meta


def test_shares_count_mismatches_and_5mc_calls(tmp_path):
    pytest.importorskip("editbrowser_rs")
    fa, bam, meta = _make_bam(tmp_path)
    sh = rsh.build(bam, "chr1", meta["ref"], workers=2)
    j = int(np.searchsorted(sh.mm_pos, 500))
    assert sh.mm_pos[j] == 500 and sh.mm_depth[j] == 50
    assert abs(sh.mm_share[j] - 0.4) < 1e-6 and abs(sh.mm_alt[j][2] - 0.4) < 1e-6  # G
    assert len(sh.mm_pos) == 1                       # nothing else differs
    cs = meta["cs"]
    got = dict(zip(sh.me_pos.tolist(), zip(sh.me_calls.tolist(), sh.me_meth.tolist())))
    assert got[cs[0]] == (1, 1) and got[cs[1]] == (1, 0) and got[cs[2]] == (1, 0)
    assert all(got[c] == (1, 0) for c in cs[3:])     # implicit: the rest unmodified
    assert got[meta["g_at"]] == (1, 1) and sh.mod_reads == 2
    # kept beside the BAM, read back without counting
    assert rsh.file_for(bam, "chr1").is_file()
    again = rsh._load(bam, "chr1")
    assert again is not None and again.mm_pos.tolist() == sh.mm_pos.tolist()
    # columns: one column over the whole sequence holds the 40 % base
    share, parts = sh.mismatch_columns(0, REF_LEN, 10)
    assert abs(share[1] - 0.4) < 1e-6 and share[0] == 0
    ms, calls = sh.methyl_columns(1000, 1080, 1)
    assert calls[0] == len(cs) and abs(ms[0] - 1 / len(cs)) < 1e-6
    assert sh.at(rsh.METHYL, 1000, 1080)["methylated"] == 1


def test_coverage_track_offers_and_draws_the_shares(qapp, tmp_path):
    pytest.importorskip("editbrowser_rs")
    from PySide6.QtCore import QPointF
    from PySide6.QtWidgets import QMenu

    from editbrowser.widgets import contig_view as cv

    fa, bam, meta = _make_bam(tmp_path)
    gt.build_bam_coverage(bam, workers=1)
    bw = gt.bam_bigwig_path(bam)
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [{"path": str(bw)}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 400)
    panel.show()
    t0 = time.time()
    while (not panel.canvas.tracks or panel.canvas.model is None) and time.time() - t0 < 10:
        qapp.processEvents()
    c = panel.canvas
    t = c.tracks[0]
    assert gt.is_bam_coverage_bigwig(t)
    menu = QMenu()
    panel._fill_track_menu(menu, 0)
    sub = [a for a in menu.actions() if a.text() == "Colour the coverage by"]
    assert sub and sub[0].menu() is not None
    kinds = [a.text() for a in sub[0].menu().actions()]
    assert kinds == ["Depth only", "Mismatches", "Methylated C (5mC)"]
    panel._set_track_setting(0, "shares", rsh.MISMATCH)
    c.show_range(450, 550)
    t0 = time.time()
    while rsh.status(bam, "chr1")[0] != "ready" and time.time() - t0 < 20:
        c.viewport().grab()
        qapp.processEvents()
    assert rsh.status(bam, "chr1")[0] == "ready"
    img = c.viewport().grab().toImage()
    top, h = c._extra_spans[0]
    x = int(c.x_of(500.5))
    v = c.verticalScrollBar().value()
    g = __import__("editbrowser.ui.palette", fromlist=["x"]).get("bases")["G"]
    from PySide6.QtGui import QColor

    want = QColor(g)
    col = [img.pixelColor(x, y) for y in range(int(top - v), int(top - v + h))]
    assert any(abs(q.red() - want.red()) < 8 and abs(q.green() - want.green()) < 8
               and abs(q.blue() - want.blue()) < 8 for q in col)
    tip = c.track_tooltip(QPointF(x, top + h - 6 - v))
    assert "Mismatches: 40%" in "\n".join(tip if isinstance(tip, list) else [str(tip)])
    # a plain bigWig: the item is there but grey
    note = c._label_note(t)
    assert note.startswith("coverage; autoscale, ") and note.endswith(", mismatches")


def test_many_bases_zoomed_out_read_from_bins_with_the_same_result():
    rng = np.random.default_rng(2)
    n_sites = 60_000
    pos = np.sort(rng.choice(5_000_000, n_sites, replace=False))
    depth = rng.integers(20, 200, n_sites)
    counts = np.zeros((n_sites, 5), dtype=np.int64)
    alt = rng.integers(1, 20, n_sites)
    counts[:, 1] = alt                                  # C shown, the genome has A
    counts[:, 0] = depth - alt
    mm = np.column_stack([pos, depth, counts]).astype(np.int64)
    sh = rsh.Shares(mm, np.zeros(n_sites, dtype=np.int64), np.zeros((0, 3)), 0)
    n = 1000
    fast, fparts = sh.mismatch_columns(0, 5_000_000, n)
    old = rsh.PYRAMID_FROM
    rsh.PYRAMID_FROM = 10 ** 9
    try:
        slow, sparts = sh.mismatch_columns(0, 5_000_000, n)
    finally:
        rsh.PYRAMID_FROM = old
    # a bin sits in one column (its middle): the highest per column agrees
    assert np.mean(np.isclose(fast, slow)) > 0.97
    t = time.perf_counter()
    for _ in range(20):
        sh.mismatch_columns(0, 5_000_000, n)
    assert (time.perf_counter() - t) / 20 < 0.02


def test_a_long_note_wraps_when_the_track_is_tall_enough():
    from editbrowser.widgets.genome_tracks_view import _wrap_note

    class FM:                                   # 1 px a letter
        @staticmethod
        def horizontalAdvance(text):
            return len(text)

    note = "coverage; autoscale, linear, mismatches"
    assert _wrap_note(note, lambda j: 100, FM, 3) == [note]
    assert _wrap_note(note, lambda j: 22, FM, 3) == [
        "coverage; autoscale,", "linear, mismatches"]
    assert _wrap_note(note, lambda j: 12, FM, 4) == [
        "coverage;", "autoscale,", "linear,", "mismatches"]
    # one line only: everything on it (shortened with … when drawn)
    assert _wrap_note(note, lambda j: 12, FM, 1) == [note]
