"""The compiled helpers (``rust/``, module ``genomebrowser_rs``), which GenomeBrowser needs,
against pysam and plain reference code: every result must be the same."""

from __future__ import annotations

import array
import heapq
import random

import numpy as np
import pytest

from genomebrowser.backends import alignment_style as style
from genomebrowser.backends import genome_tracks as gt

pysam = pytest.importorskip("pysam")
import genomebrowser_rs as rs  # GenomeBrowser does not run without it

L = 60_000
RL = 100


def _reference() -> str:
    rng = random.Random(3)
    return "".join(rng.choice("ACGT") for _ in range(L))


def _write_bam(path, ref: str, n: int = 6000, seed: int = 5, deep_at: int | None = None):
    """Reads with every kind of CIGAR and tag the browser looks at."""
    rng = random.Random(seed)
    pos = sorted(rng.randrange(0, L - 600) for _ in range(n))
    if deep_at is not None:
        pos = sorted(pos + [rng.randrange(deep_at, deep_at + 3000) for _ in range(60_000)])
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"},
           "SQ": [{"SN": "chrA", "LN": L}, {"SN": "chrB", "LN": 5000}],
           "RG": [{"ID": "g1", "SM": "s1"}]}
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as bam:
        for i, p in enumerate(pos):
            a = pysam.AlignedSegment(bam.header)
            a.query_name = f"read{i}"
            k = rng.random()
            rev = bool(i & 1)
            flag = 1 | 2 | (16 if rev else 32) | (128 if rev else 64)
            if k < 0.04:
                flag |= 0x400
            elif k < 0.06:
                flag |= 0x200
            elif k < 0.08:
                flag |= 0x100
            elif k < 0.10:
                flag |= 0x800
            a.flag = flag
            a.reference_id = 0
            a.reference_start = p
            a.mapping_quality = rng.choice((0, 3, 20, 60))
            if k > 0.9:
                seq = ref[p:p + 40] + ref[p + 340:p + 400]
                cig = [(0, 40), (3, 300), (0, 60)]
            elif k > 0.8:
                seq = "N" * 8 + ref[p:p + RL - 8]
                cig = [(4, 8), (0, RL - 8)]
            elif k > 0.7:
                seq = ref[p:p + 50] + ref[p + 55:p + 105]
                cig = [(0, 50), (2, 5), (0, 50)]
            elif k > 0.6:
                seq = ref[p:p + 30] + "ACGTA" + ref[p + 30:p + 95]
                cig = [(0, 30), (1, 5), (0, 65)]
            elif k > 0.55:
                seq = ref[p:p + RL - 5] + "GGGGG"
                cig = [(7, 60), (8, 1), (7, RL - 66), (4, 5)]
            elif k > 0.5:
                seq = ref[p:p + RL]
                cig = [(5, 12), (0, RL), (5, 3)]
            else:
                seq = ref[p:p + RL]
                cig = [(0, RL)]
            seq = list(seq)
            for _ in range(rng.randrange(0, 4)):
                q = rng.randrange(len(seq))
                seq[q] = rng.choice("ACGTN")
            a.query_sequence = "".join(seq)
            a.cigartuples = cig
            if i % 11:
                a.query_qualities = array.array("B", [rng.randrange(2, 41)
                                                      for _ in range(len(seq))])
            a.next_reference_id = 0 if i % 7 else 1
            a.next_reference_start = max(0, p + (-180 if rev else 180))
            a.template_length = -280 if rev else 280
            tags = [("NM", rng.randrange(0, 5)), ("AS", -rng.randrange(0, 300)),
                    ("RG", "g1"), ("XA", "x" * rng.randrange(0, 5))]
            if k > 0.9:
                tags.append(("XS", rng.choice("+-")) if i % 3 else ("TS", rng.choice("+-")))
            if i % 13 == 0:
                tags += [("ZF", 1.5), ("ZB", array.array("i", [1, -2, 300000])),
                         ("ZC", array.array("B", [1, 2, 255])),
                         ("ZH", array.array("f", [0.5, 2.0])), ("ZI", 3_000_000_000),
                         ("Zs", -30000), ("ZS", 60000)]
            a.set_tags(tags)
            bam.write(a)
        # a read on the second sequence, and an unmapped one placed with its mate
        for name, tid, p, flag in (("other", 1, 100, 0), ("lost", 1, 100, 4)):
            a = pysam.AlignedSegment(bam.header)
            a.query_name, a.flag, a.reference_id, a.reference_start = name, flag, tid, p
            a.query_sequence = "ACGT" * 5
            if not flag & 4:
                a.cigartuples = [(0, 20)]
            bam.write(a)
    pysam.index(str(path))
    return path


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("rs")
    ref = _reference()
    bam = _write_bam(d / "a.bam", ref)
    return d, ref, bam


def _python_track(path):
    t = gt.IndexedBamTrack(path)
    t._rs_ok = False
    return t


def _fields(it):
    return (it.start, it.end, it.strand, it.mapq, it.secondary, it.name, it.length,
            it.ref_blocks, it.blocks, it.ins, it.seq, it.score, it.info, style.flag(it),
            style.mate(it), style.clips(it), style.insertions(it),
            None if style.qualities(it) is None else list(style.qualities(it)),
            # ZI is over 2^31: pysam's get_tags() wraps it to a negative number, the
            # helpers give the value in the file (checked on its own below)
            [(k, v.tolist() if hasattr(v, "tolist") else v) for k, v in style.all_tags(it)
             if k != "ZI"],
            style.tag(it, "NM"), style.tag(it, "QQ"), gt.item_junctions(it),
            gt._pair_span(it, "chrA"),
            [row for row in style.details(it, chrom="chrA") if row[0] != "ZI"])


def _tile_order(items):
    """The order a tile keeps its reads in (``ChromIndex``: by start, then longer
    first); the compiled reader hands them over in it already."""
    return sorted(items, key=lambda it: (it.start, -it.end))


def test_records_read_like_pysam(data):
    _d, _ref, bam = data
    t_rs, t_py = gt.IndexedBamTrack(bam), _python_track(bam)
    assert t_rs._rs_bam() is not None
    big = []
    for key in ("chrA", "chrB"):
        for tile in range(3 if key == "chrA" else 1):
            a, cut_a = t_rs._decode_tile(t_rs._bam, key, tile)
            b, cut_b = t_py._decode_tile(t_py._bam, key, tile)
            b = _tile_order(b)
            assert type(a[0].seg) is rs.Record and type(b[0].seg) is not rs.Record
            assert cut_a == cut_b and len(a) == len(b)
            assert t_rs._density == t_py._density
            assert [_fields(x) for x in a] == [_fields(y) for y in b]
            big += [style.tag(x, "ZI") for x in a if x.seg.has_tag("ZI")]
    assert big and set(big) == {3_000_000_000}


def test_a_csi_index_reads_the_same(data, tmp_path):
    d, _ref, bam = data
    import shutil

    other = tmp_path / "c.bam"
    shutil.copy(bam, other)
    pysam.index("-c", str(other))
    assert other.with_name("c.bam.csi").is_file()
    t_rs, t_py = gt.IndexedBamTrack(other), _python_track(bam)
    a, _ = t_rs._decode_tile(t_rs._bam, "chrA", 1)
    b, _ = t_py._decode_tile(t_py._bam, "chrA", 1)
    b = _tile_order(b)
    assert t_rs._rs_ok and type(a[0].seg) is rs.Record
    assert [(x.start, x.end, x.name) for x in a] == [(y.start, y.end, y.name) for y in b]


def test_deep_tiles_are_sampled_the_same(tmp_path, monkeypatch):
    ref = _reference()
    bam = _write_bam(tmp_path / "deep.bam", ref, n=2000, seed=9, deep_at=26_000)
    monkeypatch.setattr(gt, "BAM_FETCH_LIMIT", 5000)
    t_rs, t_py = gt.IndexedBamTrack(bam), _python_track(bam)
    a, cut_a = t_rs._decode_tile(t_rs._bam, "chrA", 1)
    b, cut_b = t_py._decode_tile(t_py._bam, "chrA", 1)
    b = _tile_order(b)
    assert cut_a and cut_b and len(a) == len(b) < 60_000
    assert t_rs._density == t_py._density
    assert [(x.start, x.end, x.name) for x in a] == [(y.start, y.end, y.name) for y in b]


def test_filter_sort_blocks_and_depth_are_the_same(data):
    _d, _ref, bam = data
    t_rs, t_py = gt.IndexedBamTrack(bam), _python_track(bam)
    T = t_rs.TILE
    for settings in ({}, {"min_mapq": 10, "hide_secondary": True},
                     {"hide_duplicates": False, "hide_qcfail": False}):
        _key, keep = style.read_filter(settings)
        out = []
        for t in (t_rs, t_py):
            items, _cut = t._decode_tile(t._bam, "chrA", 1)
            pre = gt._prepare_tile(items, T, T, keep)
            shown = pre.kept if keep is not None else pre
            ix = gt.ChromIndex(shown)
            (bs, be), (s0, depth) = shown.prepared
            assert [it.start for it in ix.items] == ix.starts.tolist()
            assert [it.end for it in ix.items] == ix.ends.tolist()
            out.append(([(it.start, it.end, it.name) for it in shown], bs.tolist(),
                        be.tolist(), s0, depth.tolist(), ix.starts.tolist(),
                        ix.ends.tolist()))
        assert out[0] == out[1]


def _python(monkeypatch, fn, *args):
    with monkeypatch.context() as m:
        m.setattr(gt, "_RS", None)
        return fn(*args)


# IGV AlignmentPacker reference: buckets by start, longest first, rows L→R

def _ref_pack_rows(starts, ends, gap=2):
    last_end, first_start = [], []
    rows = _ref_pack_right(starts, ends, last_end, first_start, gap)
    return rows, len(last_end)


def _ref_pack_right(starts, ends, last_end, first_start, gap=2):
    import collections

    s_list, e_list = starts.tolist(), ends.tolist()
    rows = [0] * len(s_list)
    buckets = collections.defaultdict(list)
    for i, (s_, e_) in enumerate(zip(s_list, e_list)):
        buckets[s_].append((-(e_ - s_), i))
    for s_ in list(buckets):
        buckets[s_].sort()

    def pop_next(next_start):
        keys = sorted(k for k in buckets if k >= next_start and buckets[k])
        if not keys:
            return None
        k = keys[0]
        _neg_len, idx = buckets[k].pop(0)
        if not buckets[k]:
            del buckets[k]
        return idx

    left = len(s_list)
    for r in range(len(last_end)):
        if left == 0:
            break
        next_start = last_end[r] + gap
        while True:
            i = pop_next(next_start)
            if i is None:
                break
            rows[i] = r
            left -= 1
            last_end[r] = max(last_end[r], e_list[i])
            first_start[r] = min(first_start[r], s_list[i])
            next_start = e_list[i] + gap

    while left > 0 and buckets:
        r = len(last_end)
        next_start = min(buckets)
        placed = False
        row_end = row_start = None
        while True:
            i = pop_next(next_start)
            if i is None:
                break
            rows[i] = r
            left -= 1
            placed = True
            row_end = e_list[i] if row_end is None else max(row_end, e_list[i])
            row_start = s_list[i] if row_start is None else min(row_start, s_list[i])
            next_start = e_list[i] + gap
        if not placed:
            break
        last_end.append(row_end)
        first_start.append(row_start)
    return rows


def _ref_pack_left(starts, ends, last_end, first_start, gap=2):
    import collections

    s_list, e_list = starts.tolist(), ends.tolist()
    rows = [0] * len(s_list)
    buckets = collections.defaultdict(list)
    for i, (s_, e_) in enumerate(zip(s_list, e_list)):
        buckets[e_].append((-(e_ - s_), i))
    for e_ in list(buckets):
        buckets[e_].sort()

    def pop_prev(next_end):
        keys = sorted((k for k in buckets if k <= next_end and buckets[k]),
                      reverse=True)
        if not keys:
            return None
        k = keys[0]
        _neg_len, idx = buckets[k].pop(0)
        if not buckets[k]:
            del buckets[k]
        return idx

    left = len(s_list)
    for r in range(len(first_start)):
        if left == 0:
            break
        next_end = first_start[r] - gap
        while True:
            i = pop_prev(next_end)
            if i is None:
                break
            rows[i] = r
            left -= 1
            first_start[r] = min(first_start[r], s_list[i])
            last_end[r] = max(last_end[r], e_list[i])
            next_end = s_list[i] - gap

    while left > 0 and buckets:
        r = len(first_start)
        next_end = max(buckets)
        placed = False
        row_end = row_start = None
        while True:
            i = pop_prev(next_end)
            if i is None:
                break
            rows[i] = r
            left -= 1
            placed = True
            row_end = e_list[i] if row_end is None else max(row_end, e_list[i])
            row_start = s_list[i] if row_start is None else min(row_start, s_list[i])
            next_end = s_list[i] - gap
        if not placed:
            break
        last_end.append(row_end)
        first_start.append(row_start)
    return rows


def test_rows_are_packed_the_same():
    rng = np.random.default_rng(2)
    for n in (0, 1, 5, 64, 500, 20_000):
        starts = np.sort(rng.integers(0, max(1, n * 3), n))
        ends = starts + rng.integers(1, 400, n)
        assert gt.pack_rows(starts, ends) == _ref_pack_rows(starts, ends)
        state = {}
        for name in ("rs", "py"):
            le, fs = [], []
            got = []
            for lo in (2, 3, 1, 0, 4):        # grow right, then left, then right again
                sel = (starts >= lo * n * 3 // 5) & (starts < (lo + 1) * n * 3 // 5)
                s_, e_ = starts[sel], ends[sel]
                if name == "rs":
                    pack = gt._pack_left if lo < 2 else gt._pack_right
                else:
                    pack = _ref_pack_left if lo < 2 else _ref_pack_right
                got.append((pack(s_, e_, le, fs), list(le), list(fs)))
            state[name] = got
        assert state["rs"] == state["py"]
        assert all(type(r) is int for r in state["rs"][0][0][:5])


def test_mismatches_are_the_same(data, monkeypatch):
    _d, ref, bam = data
    ref = ref[:30_000] + "n" * 50 + ref[30_050:]          # lower case and N in the reference
    t_rs, t_py = gt.IndexedBamTrack(bam), _python_track(bam)
    a, _ = t_rs._decode_tile(t_rs._bam, "chrA", 1)
    b, _ = t_py._decode_tile(t_py._bam, "chrA", 1)
    b = _tile_order(b)
    gt.prime_mismatches(a, ref)
    _python(monkeypatch, gt.prime_mismatches, b, ref)
    assert all(x._mm is not None for x in a)
    assert [x._mm[1:] for x in a] == [y._mm[1:] for y in b]
    assert any(x._mm[1] for x in a)
    one = [gt._scan_mismatches(x, ref) for x in a[:300]]   # the per-read Python scan
    assert one == [x._mm[1] for x in a[:300]]
    cut = [gt.mismatches_against(x, ref, 26_000, 31_000, offsets=True) for x in a]
    assert cut == [gt.mismatches_against(y, ref, 26_000, 31_000, offsets=True) for y in b]


def test_the_coverage_scan_is_the_same_as_pysam(data):
    _d, _ref, bam = data
    shards = gt._rvc_plan_shards([("chrA", L), ("chrB", 5000)], 17_000)
    fast = gt._rvc_scan_batch(str(bam), "rb", {}, 100, shards)
    with pysam.AlignmentFile(str(bam), "rb") as f:
        ref = [gt._rvc_scan_on_bam(f, *sh, 100) for sh in shards]
    assert len(fast) == len(ref)
    for (n1, s1, b1, w1), (n2, s2, b2, w2) in zip(fast, ref):
        assert (n1, w1) == (n2, w2)
        assert np.asarray(s1).tolist() == np.asarray(s2).tolist()
        assert {k: list(v) for k, v in b1.items()} == {k: list(v) for k, v in b2.items()}
    assert any(b for _n, _s, b, _w in fast)


def test_the_coverage_files_are_written(data, tmp_path):
    import shutil

    _d, _ref, bam = data
    p = tmp_path / "r.bam"
    shutil.copy(bam, p)
    shutil.copy(str(bam) + ".bai", str(p) + ".bai")
    gt.build_bam_coverage(p, bin_size=100, workers=1, shard_bp=17_000)
    assert gt.bam_bigwig_path(p).is_file()
    cov = gt.load_coverage_cache(p)
    assert any(np.asarray(cov["chrA"]))
    assert len(gt.bam_junctions_path(p).read_text().splitlines()) > 1


def test_region_fetch_and_density_probe_are_the_same(data, tmp_path):
    import shutil

    _d, _ref, bam = data
    p = tmp_path / "probe.bam"
    shutil.copy(bam, p)
    shutil.copy(str(bam) + ".bai", str(p) + ".bai")
    gt.build_bam_coverage(p, bin_size=100, workers=1)
    out = []
    for t in (gt.IndexedBamTrack(p), _python_track(p)):
        rows = t.fetch("chrA", 24_000, 31_000)
        t._probe_job("chrA", 1)
        cov = t.coverage("chrA", 20_000, 40_000, 500)
        assert cov is not None
        out.append((sorted((it.start, it.end, it.name, r) for it, r in rows),
                    t._probes[("chrA", 1)], cov.tolist()))
    assert out[0] == out[1] and len(out[0][0]) > 100


def test_a_bam_is_never_read_with_pysam(data):
    """No silent slow path: a read error from the compiled reader is an error."""
    _d, _ref, bam = data
    t = gt.IndexedBamTrack(bam)

    class Broken:
        def decode_tile(self, *a):
            raise OSError("no")

    t._local.rs = Broken()
    with pytest.raises(OSError):
        t._decode_tile(t._bam, "chrA", 0)
    assert t._rs_ok


def test_without_the_helpers_bams_cannot_open(data, monkeypatch, capsys):
    from genomebrowser import cli

    _d, _ref, bam = data
    monkeypatch.setattr(gt, "_RS", None)
    assert not gt.rust_active()
    with pytest.raises(gt.TrackError, match="Rust"):
        gt.IndexedBamTrack(bam)
    with pytest.raises(gt.TrackError, match="rust/build.sh"):
        gt.pack_rows(np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64))
    assert cli.main([]) == 1
    assert "genomebrowser_rs" in capsys.readouterr().err


@pytest.mark.parametrize("dpr", [1.0, 2.0])
def test_compiled_bar_filling_gives_the_same_pixels_as_qt(qapp, dpr):
    """Read bars, mismatches and insertion ticks are filled by genomebrowser_rs: pixel
    for pixel what QPainter.drawRects gives (rounding at half pixels, see-through
    colours, edges past the image), so pictures look exactly as before."""
    import random

    import numpy as np
    from PySide6.QtCore import QRectF, Qt
    from PySide6.QtGui import QColor, QImage, QPainter

    from genomebrowser.widgets.genome_tracks_view import _fill_rects_fast

    rnd = random.Random(7)
    np.random.seed(7)
    pal = [QColor(200, 30, 30), QColor(30, 30, 200, 90), QColor(10, 200, 10, 200)]
    for trial in range(60):
        n = 300
        x = np.random.uniform(-40, 140, n)
        if trial % 2:
            x = np.round(x * 4) / 4              # edges exactly on half pixels
        y = np.round(np.random.uniform(-20, 80, n) * 2) / 2
        w = np.where(np.random.rand(n) < .5, np.random.uniform(0, 3, n),
                     np.random.uniform(0, 40, n))
        h = np.random.uniform(0.3, 9, n)
        ci = np.sort(np.random.randint(0, 3, n))
        tx = rnd.choice([rnd.uniform(-30, 30), 34.0, 3.25])
        out = []
        for compiled in (False, True):
            img = QImage(int(100 * dpr), int(60 * dpr), QImage.Format.Format_ARGB32_Premultiplied)
            img.setDevicePixelRatio(dpr)
            img.fill(0)
            p = QPainter(img)
            p.translate(tx, 0)
            p.setPen(Qt.PenStyle.NoPen)
            if compiled:
                colors = np.asarray([pal[k].rgba() for k in ci], dtype=np.uint32)
                assert _fill_rects_fast(p, x, y, w, h, colors)
            else:
                for k in range(3):
                    sel = ci == k
                    p.setBrush(pal[k])
                    p.drawRects([QRectF(*r) for r in zip(x[sel], y[sel], w[sel], h[sel])])
            p.end()
            a = np.frombuffer(img.constBits(), np.uint32)
            out.append(a.copy())
        assert (out[0] == out[1]).all(), trial


def test_insertion_marks_merge_the_same_compiled_or_not(monkeypatch):
    import numpy as np

    from genomebrowser.widgets import genome_tracks_view as v

    rng = np.random.default_rng(3)
    n = 400
    ip = rng.integers(0, 5000, n)
    il = rng.integers(1, 4000, n)
    iy = rng.integers(0, 6, n).astype(np.float64) * 10
    ix = ip * 0.3
    widths = v._ins_tick_widths(il)
    assert list(widths) == [v._ins_tick_width(float(k)) for k in il]
    fast = v._collapse_overlapping_ins(ip, il, iy, ix, widths)
    monkeypatch.setattr(gt, "_RS", type("NoRust", (), {})())
    slow = v._collapse_overlapping_ins(ip, il, iy, ix, widths)
    for a, b in zip(fast, slow):
        assert list(a) == list(b)


def test_read_marks_match_the_python_ones_read_by_read(tmp_path):
    """One compiled call works out every read's bars, gaps, mismatches, insertions
    and clips for a tile; they must be exactly what the per-read Python gives (the
    picture is drawn from them)."""
    import random

    import numpy as np

    pysam = pytest.importorskip("pysam")
    from genomebrowser.backends import alignment_style as style
    from genomebrowser.backends import genome_tracks as gt
    from genomebrowser.widgets import genome_tracks_view as gv

    rnd = random.Random(7)
    L = 20_000
    ref = "".join(rnd.choice("ACGTN" if rnd.random() < 0.01 else "ACGT") for _ in range(L))
    lines = [f"@SQ\tSN:c1\tLN:{L}"]
    for n in range(300):
        ops, q_len = [], 0
        if rnd.random() < 0.3:
            k = rnd.randrange(1, 40)
            ops.append(f"{k}S")
            q_len += k
        for _ in range(rnd.randrange(1, 12)):
            k = rnd.randrange(1, 300)
            ops.append(f"{k}M")
            q_len += k
            r = rnd.random()
            if r < 0.2:
                ops.append(f"{rnd.randrange(1, 60)}D")
            elif r < 0.35:
                ops.append(f"{rnd.choice([30, 400, 3000])}N")
            elif r < 0.5:
                k = rnd.randrange(1, 30)
                ops.append(f"{k}I")
                q_len += k
            elif r < 0.55:
                ops.append(f"{rnd.randrange(1, 9)}M")     # M right after M
                q_len += int(ops[-1][:-1])
        if rnd.random() < 0.3:
            k = rnd.randrange(1, 40)
            ops.append(f"{k}S")
            q_len += k
        if not ops[-1].endswith(("M", "S")):
            ops.append("5M")
            q_len += 5
        seq = "".join(rnd.choice("ACGTN" if rnd.random() < 0.02 else "ACGT")
                      for _ in range(q_len))
        qual = "".join(chr(33 + rnd.randrange(0, 41)) for _ in range(q_len)) \
            if n % 5 else "*"
        flag = 16 if n % 2 else 0
        lines.append(f"r{n}\t{flag}\tc1\t{rnd.randrange(1, 9000)}\t60\t{''.join(ops)}\t*\t0\t0"
                     f"\t{seq}\t{qual}")
    (tmp_path / "m.sam").write_text("\n".join(lines) + "\n")
    bam = tmp_path / "m.bam"
    pysam.sort("-o", str(bam), str(tmp_path / "m.sam"))
    pysam.index(str(bam))
    t = gt.IndexedBamTrack(bam)
    items = [it for it, _r in t.fetch("c1", 0, L)]
    assert len(items) == 300

    def fresh():
        return [gt._rs_item(it.seg, it.start, it.end, it.seg.flag, it.mapq) for it in items]

    seen = {"m": 0, "g": 0, "c": 0}
    for gap_over in (None, 0, 10, 100):
        for by_quality in (True, False):
            py, rs = fresh(), fresh()
            gv._prime_marks(rs, ref, gap_over, by_quality)
            for a, b in zip(py, rs):
                (bs0, be0), g0 = gv._bar_arrays(a, gap_over)
                (bs1, be1), g1 = gv._bar_arrays(b, gap_over)
                assert np.array_equal(bs0, bs1) and np.array_equal(be0, be1)
                assert (g0 is None) == (g1 is None)
                if g0 is not None:
                    assert all(np.array_equal(x, y) and x.dtype == y.dtype
                               for x, y in zip(g0, g1))
                m0 = gv._mismatch_arrays(a, ref, by_quality)
                m1 = gv._mismatch_arrays(b, ref, by_quality)
                assert (m0 is None) == (m1 is None), a.name
                if m0 is not None:
                    assert all(np.array_equal(x, y) and x.dtype == y.dtype
                               for x, y in zip(m0, m1)), a.name
                i0, i1 = gv._insertion_arrays(a), gv._insertion_arrays(b)
                assert (i0 is None) == (i1 is None)
                if i0 is not None:
                    assert all(np.array_equal(x, y) for x, y in zip(i0, i1))
                assert style.clips(a) == style.clips(b)
                seen["m"] += m0 is not None
                seen["g"] += g0 is not None and bool((g0[2] == 1).any() or (g0[2] == 3).any())
                seen["c"] += style.clips(a) != (0, 0)
    assert seen["m"] and seen["g"] and seen["c"]


def test_tile_reads_become_objects_only_when_asked_and_give_junctions(tmp_path):
    """A deep tile's reads stay in the compiled reader: only the reads asked for
    become Python objects (each once), and RNA junctions come straight from the
    records (the same as ``item_junctions`` read by read)."""
    import numpy as np

    from genomebrowser.backends import genome_tracks as gt

    lines = ["@SQ\tSN:c1\tLN:60000"]
    for n in range(400):
        p = 100 + n * 50
        tag = ["\tXS:A:+", "\tXS:A:-", "\tTS:A:+", "\tTS:A:-", ""][n % 5]
        flag = 16 if n % 3 == 0 else 0
        cig = "30M500N40M" if n % 2 else "20M5D30M"
        lines.append(f"r{n}\t{flag}\tc1\t{p}\t60\t{cig}\t*\t0\t0\t*\t*{tag}")
    (tmp_path / "j.sam").write_text("\n".join(lines) + "\n")
    bam = tmp_path / "j.bam"
    pysam.sort("-o", str(bam), str(tmp_path / "j.sam"))
    pysam.index(str(bam))
    t = gt.IndexedBamTrack(bam)
    items, _cut = t._decode_tile(None, "c1", 0)
    assert isinstance(items, gt._LazyReads) and len(items) == 400
    assert not items._memo                          # none made yet
    one = items[7]
    assert items[7] is one and len(items._memo) == 1
    ix = gt.ChromIndex(items)
    fast = gt._chunk_junctions(ix)
    slow = np.array([j for it in list(items) for j in gt.item_junctions(it)],
                    dtype=np.int64).reshape(-1, 3)
    assert fast.tolist() == slow.tolist() and len(fast) == 200
    assert set(fast[:, 2].tolist()) == {0, 1, 2}
    kept = items.subset(np.arange(400) % 2 == 0)
    assert kept[0] is items[0] and len(kept) == 200
    bs, be = kept.block_arrays()
    assert len(bs) == 400                           # two blocks per read (a deletion)
