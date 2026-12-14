"""Chromosome bands (ideogram) on the genome browser's overview bar."""

import gzip
import time
from pathlib import Path

import pytest

from editbrowser.backends import cytobands

BANDS = (
    "chr20\t0\t5100\tp13\tgneg\n"
    "chr20\t5100\t9200\tp12.3\tgpos75\n"
    "chr20\t9200\t25000\tp11.1\tacen\n"
    "chr20\t25000\t30000\tq11.1\tacen\n"
    "chr20\t30000\t40000\tq13.33\tgpos100\n"
    "chrUn_x\t0\t500\t\tgneg\n"          # no real bands: left out
)


def test_bands_are_read_and_sequences_without_bands_left_out(tmp_path):
    got = cytobands.parse(BANDS)
    assert set(got) == {"chr20"}
    assert got["chr20"][0] == (0, 5100, "p13", "gneg")
    assert cytobands.band_at(got["chr20"], 26000) == "q11.1"
    assert cytobands.band_at(got["chr20"], 10**9) == ""
    # a gz file beside the genome is found, by the genome's own name
    fa = tmp_path / "g.fa"
    fa.write_text(">chr20\nACGT\n")
    with gzip.open(tmp_path / "g.cytoBand.txt.gz", "wt") as fh:
        fh.write(BANDS)
    bands, aliases = cytobands.for_reference(str(fa), fetch=False)
    assert cytobands.bands_of(bands, aliases, "chr20")[-1][2] == "q13.33"
    assert cytobands.bands_of(bands, aliases, "scaf2") is None


def test_overview_draws_bands_only_where_there_are_some(qapp, tmp_path):
    pytest.importorskip("PySide6")
    from PySide6.QtCore import QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    from editbrowser.backends import genome_tracks as gt
    from editbrowser.widgets import contig_view as cv

    fa = tmp_path / "g.fa"
    fa.write_text(">chr20\n" + "ACGT" * 10000 + "\n>scaf2\n" + "ACGT" * 5000 + "\n")
    (tmp_path / "g.cytoBand.txt").write_text(BANDS)
    sess = gt.session_path_for(fa)
    gt.write_session(sess, fa, [])
    p = cv.ContigViewPanel(sess)
    p.resize(1200, 300)
    p.show()
    t0 = time.time()
    while p.canvas.model is None and time.time() - t0 < 10:
        qapp.processEvents()
    ov = p.overview
    m = p.canvas.model
    assert m.ref_id == "chr20" and ov._bands(m)
    ov.grab()                               # paints the banded bar without raising
    # a click on the bar still moves the view there
    p.canvas.show_range(0, 2000)
    qapp.processEvents()
    x = ov._x0() + ov._scale() * 30000
    ev = QMouseEvent(QMouseEvent.Type.MouseButtonPress, QPointF(x, 10), QPointF(x, 10),
                     Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
                     Qt.KeyboardModifier.NoModifier)
    ov.mousePressEvent(ev)
    qapp.processEvents()
    c = p.canvas
    mid = (c.horizontalScrollBar().value() + c._data_w() / 2) / c.ppb
    assert abs(mid - 30000) < 500
    p._goto.setText("scaf2:1-2000")
    p._go_to()
    for _ in range(30):
        qapp.processEvents()
    assert p.canvas.model.ref_id == "scaf2" and ov._bands(p.canvas.model) is None
    ov.grab()                               # plain rounded bar
    p.close()


def test_a_downloaded_genome_gets_its_bands_beside_it(tmp_path, monkeypatch):
    from editbrowser.backends import web_files as wf

    monkeypatch.setenv("EDITBROWSER_WEB_CACHE", str(tmp_path / "cache"))
    asked = []

    def fake_download(url, dest, **_kw):
        asked.append(url)
        if "/hg38/" not in url:
            raise wf.WebError("HTTP 404")
        Path(dest).parent.mkdir(parents=True, exist_ok=True)
        Path(dest).write_bytes(gzip.compress(BANDS.encode()))

    monkeypatch.setattr(wf, "download", fake_download)
    genome = tmp_path / "dl" / "hg38.2bit"
    genome.parent.mkdir()
    genome.write_bytes(b"x")
    out = cytobands.save_beside(
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit", genome)
    assert out == genome.with_name("hg38.2bit.cytoBand.txt") and out.read_text() == BANDS
    assert asked[0].endswith("/goldenPath/hg38/database/cytoBandIdeo.txt.gz")
    bands, _aliases = cytobands.for_reference(str(genome), fetch=False)   # offline
    assert cytobands.bands_of(bands, None, "chr20")[0][2] == "p13"
    # a genome without bands: nothing written, no error
    other = tmp_path / "dl" / "sacCer3.2bit"
    other.write_bytes(b"x")
    assert cytobands.save_beside(
        "https://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/bigZips/sacCer3.2bit",
        other) is None
    assert not other.with_name("sacCer3.2bit.cytoBand.txt").exists()
    assert cytobands.save_beside("https://example.org/x.fa", other) is None
