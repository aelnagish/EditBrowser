"""Opening an online session: the window thread never reads a big online feature
track itself (it froze for 10 to 15 s with a RepeatMasker track; even its progress
window could not draw), the progress window stays up with a moving bar while the
features of the sequence in view are read, and plain bigBed rows are read the fast
way with the same result (qian 2026-12-15)."""

from __future__ import annotations

import time

import numpy as np
import pytest

from editbrowser.backends import bigbed as bb
from editbrowser.backends import genome_tracks as gt
from editbrowser.backends.genome_tracks import _annotation_items_for_display, fold_gene_models
from tests.test_web_files import server  # noqa: F401 - the test web server

RMSK_AS = """table bigRmskBed
"RepeatMasker .out record"
   (
   string chrom;       "Reference sequence chromosome or scaffold"
   uint   chromStart;  "Start position of visualization on chromosome"
   uint   chromEnd;    "End position of visualation on chromosome"
   string name;        "Name of repeat"
   uint   score;       "always 0 place holder"
   char[1] strand;     "+ or - for strand"
   uint thickStart;    "Start of aligned region on chromosome"
   uint thickEnd;      "End of aligned region on chromosome"
   uint reserved;       "Used as itemRgb"
   int blockCount;     "Number of blocks"
   int[blockCount] blockSizes; "Comma separated list of block sizes"
   int[blockCount] chromStarts; "Start positions relative to chromStart"
   string id;          "ID to bed used in URL to link back"
   lstring description; "Long description of item for the details page"
   )
"""

BED6_AS = """table bed6
"plain intervals"
   (
   string chrom;       "Reference sequence chromosome or scaffold"
   uint   chromStart;  "Start position in chromosome"
   uint   chromEnd;    "End position in chromosome"
   string name;        "Name of item"
   uint score;         "Score (0-1000)"
   char[1] strand;     "+ or - for strand"
   )
"""


def _rmsk_rows(chrom: str, n: int, seed: int = 1) -> list:
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        a = 1000 + i * 300
        k = int(rng.integers(1, 4))
        sizes = [int(x) for x in rng.integers(20, 60, k)]
        starts, at = [], 0
        for s in sizes:
            starts.append(at)
            at += s + int(rng.integers(0, 30))
        end = a + starts[-1] + sizes[-1]
        name = ["L1MA9", "AluY", "MER5A", "(CA)n"][i % 4]   # repeated names
        if i % 7 == 0:
            ts, te = a + 5, end - 5        # an aligned part inside
        else:
            ts, te = a, end
        out.append([chrom, str(a), str(end), name, "0", "+-"[i % 2], str(ts), str(te),
                    "0", str(k), ",".join(map(str, sizes)) + ",",
                    ",".join(map(str, starts)) + ",", str(i), f"{name} LINE/L1 x{i}"])
    return out


def _general(reader, chrom: str, seen: dict) -> list:
    items = [it for _c, it in fold_gene_models(bb.bigbed_features(reader, chrom, seen))]
    return _annotation_items_for_display(items)


def test_plain_bigbed_rows_read_the_fast_way_give_the_same_items(tmp_path):
    from tests.test_file_formats import write_bigbed

    chroms = [("chr1", 2_000_000), ("chr2", 2_000_000)]
    rows = _rmsk_rows("chr1", 3000) + _rmsk_rows("chr2", 2000, seed=2)
    rows.append(["chr1", "500", "400", "bad", "0", "+", "500", "400", "0", "1",
                 "10,", "0,", "x", "end before start"])
    p = write_bigbed(tmp_path / "rm.bb", chroms, rows, RMSK_AS, 14)
    bed6 = [["chr1", str(100 + 50 * i), str(130 + 50 * i), "." if i % 3 else f"p{i % 5}",
             "0", "+-."[i % 3]] for i in range(4000)]
    p6 = write_bigbed(tmp_path / "b6.bb", chroms, bed6, BED6_AS, 6)
    for path in (p, p6):
        reader = bb.BigBedReader(path)
        seen_fast, seen_slow = {}, {}
        for chrom in ("chr1", "chr2", "chr1"):
            fast = bb.bed_rows_items(reader.records(chrom), reader.field_names, seen_fast)
            assert fast is not None
            assert _annotation_items_for_display(fast) == _general(reader, chrom, seen_slow)
            assert seen_fast == seen_slow       # the same _2, _3 … names next time
    t = bb.BigBedTrack(p)
    assert len(t.index("chr1").items) == 3000
    assert any(it.blocks and len(it.blocks) > 1 for it in t.index("chr1").items)


def test_rows_tied_by_their_columns_take_the_general_way(tmp_path):
    seen = {"AluY": 1}
    rows = [["chr1", "10", "90", "a,b", "0", "+", "10", "90", "0", "2", "10,10,",
             "0,70,"]]
    assert bb.bed_rows_items(rows, list(bb._BED_FIELDS[:12]), seen) is None
    assert seen == {"AluY": 1}             # left as it was
    names = list(bb._BED_FIELDS[:12]) + ["ID"]
    rows = [["chr1", "10", "90", "x", "0", "+", "10", "90", "0", "1", "80,", "0,", "g1"]]
    assert bb.bed_rows_items(rows, names, {}) is None


def test_window_thread_never_reads_a_big_online_track_itself(server, qapp):  # noqa: F811
    from tests.test_file_formats import write_bigbed

    root, base = server
    chroms = [("chr1", 30_000_000), ("chr2", 30_000_000)]
    rows = _rmsk_rows("chr1", 60000) + _rmsk_rows("chr2", 2000, seed=3)
    write_bigbed(root / "rm.bb", chroms, rows, RMSK_AS, 14)
    assert (root / "rm.bb").stat().st_size > (1 << 20)
    t = gt.open_track(f"{base}/rm.bb")
    assert type(t).__name__ == "WebBigBedTrack"
    t.web.ensure_all()                       # every piece here: it used to be read now
    t0 = time.perf_counter()
    assert t.fetch("chr1", 0, 30_000_000) == []
    assert time.perf_counter() - t0 < 0.3
    assert t.reading("chr1") and not t.tile_complete("chr1", 0, 10)
    for _ in range(500):
        if not t.reading("chr1"):
            break
        time.sleep(0.02)
    assert not t.reading("chr1") and t.tile_complete("chr1", 0, 10)
    assert t.layout_version("chr1", 0, 10) > 0
    assert len(t.index("chr1").items) == 60000
    # going through every sequence on the window thread sees the ones read so far
    assert set(dict(t._chroms.items())) == {"chr1"}
    assert not t.reading("chrUn")            # a name the file does not have


def test_a_small_online_track_already_here_is_read_at_once(server, qapp):  # noqa: F811
    from tests.test_file_formats import write_bigbed

    root, base = server
    rows = [["chr1", str(100 + 50 * i), str(130 + 50 * i), f"p{i}", "0", "+"]
            for i in range(300)]
    write_bigbed(root / "small.bb", [("chr1", 100_000)], rows, BED6_AS, 6)
    t = gt.open_track(f"{base}/small.bb")
    t.web.ensure_all()
    assert len(t.fetch("chr1", 0, 100_000)) == 300
    assert not t.reading("chr1")


class _Slow:
    """A track that says it is still reading, until told otherwise."""

    def __init__(self, name: str) -> None:
        self.name = name
        self.busy = True

    def reading(self, ref_id: str) -> bool:
        return self.busy


def test_progress_window_stays_up_while_features_are_read(qapp, tmp_path):
    from editbrowser.widgets import contig_view as cv
    from editbrowser.widgets.dialogs import ProgressDialog

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 500 + "\n")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [], "chr1:1-1000")
    panel = cv.ContigViewPanel(session)       # not shown: stand-in tracks are not drawn
    a, b = _Slow("rmsk.bb"), _Slow("windowMasker.bb")
    panel.canvas.tracks.extend([a, b])
    dlg = panel._track_load_progress_dialog()
    dlg.show()
    panel._show_feature_reading(dlg)
    qapp.processEvents()
    assert dlg.isVisible()
    assert dlg._bar.maximum() == 0                   # moving, not stuck at 100%
    assert "Reading features on chr1" in dlg._chrom_lbl.text()
    assert dlg._file_lbl.text() == "rmsk.bb and 1 more"
    assert dlg._pct_lbl.text() == "0 of 2 tracks"
    a.busy = False
    end = time.time() + 2
    while time.time() < end and dlg._pct_lbl.text() != "1 of 2 tracks":
        qapp.processEvents()
        time.sleep(0.01)
    assert dlg._pct_lbl.text() == "1 of 2 tracks"
    assert dlg._file_lbl.text() == "windowMasker.bb"
    b.busy = False
    end = time.time() + 2
    while time.time() < end and dlg.isVisible():
        qapp.processEvents()
        time.sleep(0.01)
    assert not dlg.isVisible()
    del panel.canvas.tracks[-2:]
    panel.close()


def test_progress_window_closes_at_once_with_nothing_to_read(qapp, tmp_path):
    from editbrowser.widgets import contig_view as cv

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 500 + "\n")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [], "chr1:1-1000")
    panel = cv.ContigViewPanel(session)
    panel.show()
    qapp.processEvents()
    dlg = panel._track_load_progress_dialog()
    dlg.show()
    panel._show_feature_reading(dlg)
    qapp.processEvents()
    assert not dlg.isVisible()
    panel.close()


@pytest.mark.parametrize("hidden", [False, True])
def test_close_hides_the_reading_window(qapp, tmp_path, hidden):
    from editbrowser.widgets import contig_view as cv

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 500 + "\n")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [], "chr1:1-1000")
    panel = cv.ContigViewPanel(session)
    slow = _Slow("rmsk.bb")
    panel.canvas.tracks.append(slow)
    dlg = panel._track_load_progress_dialog()
    dlg.show()
    panel._show_feature_reading(dlg)
    assert dlg._cancel_btn.text() == "Close"
    if hidden:
        dlg._cancel_btn.click()
    else:
        slow.busy = False
    end = time.time() + 2
    while time.time() < end and dlg.isVisible():
        qapp.processEvents()
        time.sleep(0.01)
    assert not dlg.isVisible()
    panel.canvas.tracks.remove(slow)
    panel.close()
