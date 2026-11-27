"""Find page: searching the bases of the sequence in view."""

import time

import pytest

pytest.importorskip("PySide6")

from genomebrowser.backends import genome_tracks as gt  # noqa: E402
from genomebrowser.widgets import contig_view as cv  # noqa: E402
from genomebrowser.widgets import genome_navigator as gn  # noqa: E402

SEQ = ("ACGT" * 300 + "GGATCCTTAGCAGCATTA" + "TTGACA" * 200
       + "TAATGCTGCTAAGGATCC" + "ACGT" * 300)          # the motif, then its reverse complement


@pytest.fixture
def panel(qapp, tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(SEQ[i:i + 60] for i in range(0, len(SEQ), 60))
                  + "\n>chr2\n" + "ACGT" * 50 + "\n")
    (tmp_path / "a.gff3").write_text("chr1\t.\tgene\t101\t900\t.\t+\t.\tID=g1;Name=GeneA\n")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [{"path": str(tmp_path / "a.gff3")}])
    p = cv.ContigViewPanel(session)
    p.resize(1300, 600)
    p.show()
    qapp.processEvents()
    for _ in range(200):
        if p.canvas.tracks:
            break
        qapp.processEvents()
        time.sleep(0.01)
    yield p
    p.close()


def _search(qapp, panel, text, mismatches=0, both=True):
    r = panel._rail
    r.find_track.setCurrentIndex(r.find_track.findData(gn.FIND_SEQUENCE))
    r.find_mismatches.setValue(mismatches)
    r.find_both.setChecked(both)
    r.find_box.setText(text)
    r._find_now(force=True)
    for _ in range(500):
        if getattr(panel, "_seq_find_job", None) is None:
            break
        qapp.processEvents()
        time.sleep(0.01)
    qapp.processEvents()
    return r


def test_bases_are_offered_last_and_change_the_box(qapp, panel):
    r = panel._rail
    assert r.find_track.itemData(r.find_track.count() - 1) == gn.FIND_SEQUENCE
    assert not r.find_sequence_mode() and r.find_opts.isHidden()
    r.find_track.setCurrentIndex(r.find_track.count() - 1)
    assert r.find_sequence_mode() and not r.find_opts.isHidden()
    assert "Bases" in r.find_box.placeholderText()
    assert r.find_note.text() == gn.FIND_SEQUENCE_HINT
    r.find_track.setCurrentIndex(0)
    assert r.find_opts.isHidden() and "Gene name" in r.find_box.placeholderText()


def test_finds_a_motif_on_both_strands_and_goes_there(qapp, panel):
    r = _search(qapp, panel, "ggatcc ttagcagcatta")
    a = SEQ.index("GGATCCTTAGCAGCATTA")
    b = SEQ.index("TAATGCTGCTAAGGATCC")
    assert [(h[2], h[3]) for h in r.find_hits] == [(a, a + 18), (b, b + 18)]
    assert [h[4] for h in r.find_hits] == ["forward", "reverse"]
    assert r.find_count.text() == "2 found" and r.find_save.isEnabled()
    went = []
    r.goRequested.connect(lambda *x: went.append(x))
    r.find_results.itemAt(1).widget().clicked.emit()
    assert went[0][:3] == ("chr1", b, b + 18)
    s, e = panel.canvas.visible_span()
    assert s <= b and e >= b + 18
    r = _search(qapp, panel, "GGATCCTTAGCAGCATTA", both=False)
    assert [h[2] for h in r.find_hits] == [a]


def test_mismatches_and_iupac(qapp, panel):
    r = _search(qapp, panel, "GGATCCTTAGCAGCATTT")           # last base differs
    assert r.find_hits == [] and "Not found" in r.find_note.text()
    r = _search(qapp, panel, "GGATCCTTAGCAGCATTT", mismatches=1)
    assert len(r.find_hits) == 2 and "1 mismatch" in r.find_hits[0][4]
    r = _search(qapp, panel, "GGATCCTTAGCAGCATTN")
    assert len(r.find_hits) == 2 and "mismatch" not in r.find_hits[0][4]


def test_a_bad_query_says_why_and_many_hits_say_there_are_more(qapp, panel):
    r = _search(qapp, panel, "GGAJCC")
    assert r.find_hits == [] and "Not a DNA base" in r.find_note.text()
    r = _search(qapp, panel, "AC")
    assert "at least" in r.find_note.text()
    r = _search(qapp, panel, "TTGACA" * 2)
    assert 0 < len(r.find_hits) <= gn.FIND_LIMIT
    r = _search(qapp, panel, "ACGTACGT")              # hundreds of places
    assert len(r.find_hits) == gn.FIND_LIMIT
    assert r.find_count.text() == f"first {gn.FIND_LIMIT} found, there are more"


def test_typing_waits_for_a_query_worth_a_pass(qapp, panel):
    r = panel._rail
    r.find_track.setCurrentIndex(r.find_track.findData(gn.FIND_SEQUENCE))
    seen = []
    r.findRequested.connect(lambda p_, t: seen.append(t))
    r.find_box.setText("GGATC")
    r._find_now()                                   # typed, not entered: too short
    assert seen == []
    r.find_box.setText("GGATCCTT")
    r._find_now()
    assert seen == ["GGATCCTT"]


def test_save_as_bed(qapp, panel, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QFileDialog

    _search(qapp, panel, "GGATCCTTAGCAGCATTA")
    out = tmp_path / "hits.bed"
    monkeypatch.setattr(QFileDialog, "getSaveFileName",
                        staticmethod(lambda *a, **k: (str(out), "")))
    panel._rail.find_save.click()
    rows = [ln.split("\t") for ln in out.read_text().splitlines()]
    a = SEQ.index("GGATCCTTAGCAGCATTA")
    assert rows[0][:3] == ["chr1", str(a), str(a + 18)] and rows[0][5] == "+"
    assert rows[1][5] == "-" and len(rows) == 2
