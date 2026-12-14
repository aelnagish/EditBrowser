"""File › Batch snapshots…: a picture of each region of a list (qian 2026-12-14)."""

from __future__ import annotations

import pytest

from editbrowser.backends import genome_tracks as gt
from editbrowser.widgets import batch_snapshots as bs


def _wait(qapp, cond, ms: int = 8000) -> bool:
    from PySide6.QtCore import QElapsedTimer

    t = QElapsedTimer()
    t.start()
    while not cond() and t.elapsed() < ms:
        qapp.processEvents()
    return cond()


# ------------------------------------------------------------------ the list


def test_lines_are_positions_bed_lines_or_names():
    chroms = {"chr1": 10_000, "chr2": 5_000}

    def find(text):
        return ("chr2", 99, 900, "GeneA") if text.lower() == "genea" else None

    text = ("# a comment\n"
            "chr1:1,001-2,000\n"
            "chr1:3001-4000  my variant\n"
            "chr2\t100\t200\tpeak1\t0\t+\n"
            "chr1 500 600\n"
            "GeneA\n"
            "1000-1100\n"
            "chr1:9,500-20,000\n"
            "chrX:1-100\n"
            "nothing here\n")
    regions, skipped = bs.parse_regions(text, chroms, find, default_chrom="chr2")
    got = [(r.name, r.chrom, r.start, r.end) for r in regions]
    assert got == [("", "chr1", 1000, 2000), ("my variant", "chr1", 3000, 4000),
                   ("peak1", "chr2", 100, 200), ("", "chr1", 500, 600),
                   ("GeneA", "chr2", 99, 900), ("", "chr2", 999, 1100),
                   ("", "chr1", 9499, 10_000)]
    assert len(skipped) == 2 and "chrX" in skipped[0] and "nothing here" in skipped[1]


def test_sequence_names_match_as_in_the_browser():
    regions, skipped = bs.parse_regions("1:100-200\n", {"chr1": 1000})
    assert not skipped and regions[0].chrom == "chr1"


def test_room_around_and_file_names():
    r = bs.Region("GeneA", "chr1", 1000, 2000)
    assert bs.padded(r, ("pct", 10)) == (900, 2100)
    assert bs.padded(r, ("bp", 5000), length=4000) == (0, 4000)
    assert bs.padded(bs.Region("", "chr1", 10, 11), ("pct", 10)) == (0, 31)
    assert bs.padded(r, ("bp", 0)) == (1000, 2000)
    stems = bs.file_stems([r, bs.Region("", "chr1", 0, 50), bs.Region("a/b c", "x", 0, 1)])
    assert stems == ["001_GeneA", "002_chr1_1-50", "003_a_b_c"]


def test_the_page_lists_every_picture(tmp_path):
    shots = [("001_GeneA.png", bs.Region("GeneA", "chr1", 0, 100), ""),
             ("002_x.pdf", bs.Region("", "chr2", 5, 10), "saved before all reads were in")]
    page = bs.write_index(tmp_path, shots, "Snapshots of g.fa").read_text()
    assert '<img src="001_GeneA.png"' in page and 'href="002_x.pdf"' in page
    assert "chr2:6-10" in page and "before all reads" in page and "(2 regions)" in page


# ------------------------------------------------------------------ the window


def _bam(tmp_path):
    pysam = pytest.importorskip("pysam")
    seq = "ACGT" * 3000
    lines = ["@SQ\tSN:chr1\tLN:12000"]
    for i in range(60):
        p = 100 + i * 150
        lines.append(f"r{i}\t0\tchr1\t{p + 1}\t60\t80M\t*\t0\t0\t{seq[p:p + 80]}\t*")
    sam = tmp_path / "s.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "s.bam"
    pysam.sort("-o", str(bam), str(sam))
    pysam.index(str(bam))
    return bam


@pytest.fixture
def win(qapp, tmp_path):
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 3000 + "\n")
    ann = tmp_path / "ann.gff3"
    ann.write_text("chr1\t.\tgene\t1001\t1600\t.\t+\t.\tID=g1;Name=GeneA\n"
                   "chr1\t.\tmRNA\t1001\t1600\t.\t+\t.\tID=t1;Parent=g1\n"
                   "chr1\t.\texon\t1001\t1200\t.\t+\t.\tParent=t1\n"
                   "chr1\t.\texon\t1401\t1600\t.\t+\t.\tParent=t1\n")
    bam = _bam(tmp_path)
    session = tmp_path / "g.fa_browser.rvgb"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}},
                                   {"path": str(bam), "name": "s.bam", "settings": {}}])
    w = GenomeBrowserWindow(session, fa)
    w.resize(1200, 800)
    w.open_session()
    assert _wait(qapp, lambda: w.panel.canvas.model is not None
                 and len(w.panel.canvas.tracks) >= 2)
    yield w
    snap = getattr(w, "_batch_snapshots", None)
    if snap is not None:
        snap.close()
    w.close()


def test_file_and_bookmarks_menus_open_the_window(qapp, win):
    from editbrowser.widgets.genome_navigator import Bookmark

    win.file_menu.aboutToShow.emit()
    texts = [a.text() for a in win.file_menu.actions()]
    assert texts.index("Batch snapshots…") == texts.index("Export image…") + 1
    win.panel._bookmarks.append(Bookmark("BM1", "chr1", 2000, 2500))
    win.bookmarks_menu.aboutToShow.emit()
    act = next(a for a in win.bookmarks_menu.actions()
               if a.text() == "Pictures of all bookmarks…")
    assert act.isEnabled()
    act.trigger()
    w = win._batch_snapshots
    assert w.isVisible() and w.box.toPlainText() == "chr1:2001-2500  BM1"
    act.trigger()                       # not listed twice
    assert w.box.toPlainText() == "chr1:2001-2500  BM1"
    assert "1 region" in w.count.text()


def test_start_saves_a_picture_of_each_region(qapp, win, tmp_path, monkeypatch):
    out = tmp_path / "shots"
    w = bs.open_batch_snapshots(win)
    w.folder = out
    w.box.setPlainText("chr1:1001-1600  first\nGeneA\nchr1:5,000-5,400\nchrZ:1-10\n")
    w.update_count()
    assert "3 regions" in w.count.text() and "1 line not understood" in w.count.text()
    c = win.panel.canvas
    c.show_range(8000, 9000)
    before = c.visible_span()
    seen = []
    real = bs.view_ready

    def ready(canvas):
        ok = real(canvas)
        seen.append(ok)
        return ok

    monkeypatch.setattr(bs, "view_ready", ready)
    w.start()                           # the question about the bad line: Yes (conftest)
    assert w.run is not None and w.close_btn.text() == "Stop"
    assert _wait(qapp, lambda: w.run is None, 30000)
    names = sorted(p.name for p in out.iterdir())
    assert names == ["001_first.png", "002_GeneA.png", "003_chr1_5000-5400.png",
                     "index.html"]
    assert all((out / n).stat().st_size > 1000 for n in names if n.endswith(".png"))
    assert "Saved 3 pictures" in w.status.text() and w.show_btn.isVisible()
    assert seen and seen[-1] is True
    assert c.visible_span() == pytest.approx(before, abs=2)     # back where it was
    from PySide6.QtGui import QImage

    img = QImage(str(out / "001_first.png"))
    assert img.width() == 2 * c.viewport().width()


def test_stop_keeps_what_was_saved(qapp, win, tmp_path):
    out = tmp_path / "shots"
    w = bs.open_batch_snapshots(win)
    w.folder = out
    w.index_box.setChecked(False)
    w.box.setPlainText("\n".join(f"chr1:{1 + i * 500}-{400 + i * 500}" for i in range(10)))
    w.start()
    assert _wait(qapp, lambda: out.exists() and any(out.iterdir()), 15000)
    w.close_or_stop()
    assert w.run is None and "Stopped." in w.status.text()
    n = len(list(out.iterdir()))
    assert 1 <= n < 10 and not (out / "index.html").exists()


def test_reads_are_in_before_the_picture(qapp, win, tmp_path):
    """The picture waits for the reads of the place (a deep BAM takes a while)."""
    c = win.panel.canvas
    bam = next(t for t in c.tracks if t.kind == gt.KIND_ALIGNMENT)
    c.show_range(3000, 3500)
    assert _wait(qapp, lambda: bs.view_ready(c), 10000)
    assert bam.loaded_near(c.model.ref_id, 3000, 3500)


def test_jumps_are_not_stops_for_back(qapp, win, tmp_path):
    c = win.panel.canvas
    c.show_range(8000, 9000)
    qapp.processEvents()
    hist = list(c.__dict__.get("_view_history", []))
    nav = win.panel._nav_history
    stops = (nav.can_back(), nav.can_forward(), len(win.panel._recent))
    w = bs.open_batch_snapshots(win)
    w.folder = tmp_path / "shots"
    w.box.setPlainText("chr1:1001-1600\nchr1:3001-3600\n")
    w.start()
    assert _wait(qapp, lambda: w.run is None, 20000)
    assert list(c.__dict__.get("_view_history", [])) == hist
    assert (nav.can_back(), nav.can_forward(), len(win.panel._recent)) == stops
    assert not c._restoring_view and not win.panel._nav_applying


def test_a_closed_tab_ends_the_run(qapp, win, tmp_path):
    w = bs.open_batch_snapshots(win)
    w.folder = tmp_path / "shots"
    w.box.setPlainText("\n".join(f"chr1:{1 + i * 500}-{400 + i * 500}" for i in range(10)))
    w.start()
    run = w.run
    run._step = lambda: (_ for _ in ()).throw(RuntimeError("deleted"))
    assert _wait(qapp, lambda: w.run is None, 5000)
    assert "Stopped." in w.status.text()
