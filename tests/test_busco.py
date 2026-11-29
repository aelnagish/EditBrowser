"""BUSCO genes on the gene models: a lineage's HMMs searched against the edit track's
proteins (pyhmmer), the calls (complete, duplicated, fragmented, missing), the track,
and the check that follows edits."""
from __future__ import annotations

import random

import pytest

from genomebrowser.backends import gene_models as gm
from genomebrowser.backends import genome_tracks as gt
from genomebrowser.backends import protein_domains as pd

pyhmmer = pytest.importorskip("pyhmmer")
from genomebrowser.backends import busco  # noqa: E402

_AA = "ACDEFGHIKLMNPQRSTVWY"
_CODON = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT",
          "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTT", "M": "ATG", "N": "AAT",
          "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT", "T": "ACT", "V": "GTT",
          "W": "TGG", "Y": "TAT"}


def _proteins(n=4, length=300, seed=7):
    rnd = random.Random(seed)
    return {f"{k + 1}at1": "M" + "".join(rnd.choice(_AA) for _ in range(length - 1))
            for k in range(n)}


def _lineage(tmp_path, prots):
    """A small lineage: one HMM built from each protein, cutoff a quarter of its own score."""
    from pyhmmer.easel import Alphabet, TextSequence
    from pyhmmer.plan7 import Background, Builder

    ab = Alphabet.amino()
    root = tmp_path / "test_odb10"
    (root / "hmms").mkdir(parents=True)
    builder, bg = Builder(ab), Background(ab)
    cut, lens, links, anc = [], [], [], []
    for bid, p in prots.items():
        seq = TextSequence(name=bid.encode(), sequence=p).digitize(ab)
        hmm, _prof, _opt = builder.build(seq, bg)
        hmm.name = bid.encode() if isinstance(hmm.name, bytes) else bid
        with open(root / "hmms" / f"{bid}.hmm", "wb") as fh:
            hmm.write(fh)
        cut.append(f"{bid}\t1.0")
        lens.append(f"{bid}\t0\t20\t{len(p)}")
        links.append(f"{bid}\tProtein {bid}\thttps://example.org/{bid}")
        anc.append(f">{bid}\n{p}")
    (root / "lengths_cutoff").write_text("\n".join(lens) + "\n")
    (root / "links_to_ODB10.txt").write_text("\n".join(links) + "\n")
    (root / "ancestral").write_text("\n".join(anc) + "\n")
    (root / "scores_cutoff").write_text("".join(f"{bid}\t0\n" for bid in prots))
    lin = busco.read_lineage(root)
    own = busco.search(lin, prots)
    (root / "scores_cutoff").write_text("".join(
        f"{bid}\t{own[bid].score * 0.25:.2f}\n" for bid in prots))
    busco._LINEAGES.clear()
    busco._RESCORED.clear()
    return busco.read_lineage(root)


def _genome(tmp_path, genes):
    """genes: (gene ID, protein): one exon each, 200 bp apart, on chr1 +."""
    seq, gff, at = "C" * 100, ["##gff-version 3"], 100
    for gid, p in genes:
        cds = "".join(_CODON[a] for a in p) + "TAA"
        s, e = at, at + len(cds)
        seq += cds + "C" * 200
        gff += [f"chr1\t.\tgene\t{s + 1}\t{e}\t.\t+\t.\tID={gid};Name={gid}",
                f"chr1\t.\tmRNA\t{s + 1}\t{e}\t.\t+\t.\tID={gid}.t1;Parent={gid}",
                f"chr1\t.\texon\t{s + 1}\t{e}\t.\t+\t.\tParent={gid}.t1",
                f"chr1\t.\tCDS\t{s + 1}\t{e}\t.\t+\t0\tParent={gid}.t1"]
        at = e + 200
    ann = tmp_path / "ann.gff3"
    ann.write_text("\n".join(gff) + "\n")
    return gm.GeneDocument(ann, journal=False), (lambda s, e: seq[s:e])


def test_read_lineage_and_find_it_in_a_busco_downloads_folder(tmp_path):
    lin = _lineage(tmp_path, _proteins(2))
    assert lin.ids() == ["1at1", "2at1"]
    assert lin.length["1at1"] == (300.0, 20.0)
    assert lin.describe("2at1") == "Protein 2at1"
    dl = tmp_path / "busco_downloads" / "lineages"
    dl.mkdir(parents=True)
    (tmp_path / "test_odb10").rename(dl / "test_odb10")
    assert busco.find_lineages(tmp_path) == [dl / "test_odb10"]
    assert busco.find_lineages(dl / "test_odb10") == [dl / "test_odb10"]
    with pytest.raises(ValueError):
        busco.read_lineage(tmp_path)


def test_calls_complete_duplicated_fragmented_and_missing(tmp_path):
    prots = _proteins(4)
    lin = _lineage(tmp_path, prots)
    p1, p2, p3 = prots["1at1"], prots["2at1"], prots["3at1"]
    doc, fetch = _genome(tmp_path, [("gA", p1), ("gB", p2), ("gC", p2),
                                    ("gD", p3[:120])])
    done = busco.run(doc, fetch, lin.path)
    res = done.result
    assert res.status == {"1at1": "S", "2at1": "D", "3at1": "F", "4at1": "M"}
    assert res.summary() == "C:50.0%[S:25.0%,D:25.0%],F:25.0%,M:25.0%,n:4"
    assert res.missing() == ["4at1"]
    assert busco.missing_fasta(lin, ["4at1"]).startswith(">4at1 Protein 4at1\nM")
    # the card's warnings
    tx = {t.id: t for g in doc.genes.values() for t in g.transcripts}
    table = done.notes
    assert busco.check(tx["gA.t1"], fetch, table) == []
    assert [i.text for i in busco.check(tx["gB.t1"], fetch, table)] == [
        "BUSCO Protein 2at1 (2at1): the same protein is also in gC"]
    got = [i.text for i in busco.check(tx["gD.t1"], fetch, table)]
    assert len(got) == 1 and got[0].startswith(
        "BUSCO Protein 3at1 (3at1) fragmented: the protein matches ")
    assert got[0].endswith(" of about 300 aa")
    from genomebrowser.widgets.gene_review import issue_kind
    assert all(issue_kind(i) == "protein" for i in got)


def test_the_check_follows_edits(tmp_path):
    prots = _proteins(2)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"])])
    done = busco.run(doc, fetch, lin.path)
    t = doc.genes["gA"].transcripts[0]
    table = done.notes
    assert busco.check(t, fetch, table) == []
    # the CDS starts 600 bp later: only a part of the protein is left
    s, e = t.cds[0][0], t.cds[-1][1]
    cut = gm.Transcript(t.id, "+", exons=list(t.exons), cds=[(s + 600, e)])
    got = [i.text for i in busco.check(cut, fetch, table)]
    assert len(got) == 1 and "fragmented" in got[0]
    # a frame shift: the protein no longer matches at all
    shift = gm.Transcript(t.id, "+", exons=list(t.exons), cds=[(s + 1, e - 2)])
    assert [i.text for i in busco.check(shift, fetch, table)] == [
        "BUSCO Protein 1at1 (1at1) lost: the protein no longer matches it"]
    # through check_transcript, with the domain notes table
    assert any(i.text.endswith("no longer matches it")
               for i in gm.check_transcript(shift, fetch, None, domains=table))


def test_two_genes_joined_are_much_too_long(tmp_path):
    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"] + prots["2at1"][1:]
                                     + prots["3at1"][1:])])
    done = busco.run(doc, fetch, lin.path)
    t = doc.genes["gA"].transcripts[0]
    got = [i.text for i in busco.check(t, fetch, done.notes)]
    assert len(got) == 1 and got[0].endswith(
        ": protein 898 aa, about 300 expected (two genes joined?)")
    assert busco._is_accession("A7E4A8_SCLS1") and not busco._is_accession("Kinase")


def test_the_busco_track_carries_the_notes_beside_domains(tmp_path):
    prots = _proteins(2)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"][:100])])
    done = busco.run(doc, fetch, lin.path)
    out = tmp_path / ("ann" + busco.BUSCO_SUFFIX)
    out.write_text("\n".join(done.lines) + "\n")
    busco.current_lineage = None
    notes = pd.read_notes(out)
    assert notes[busco.LINEAGE_KEY] == str(lin.path)
    assert busco.current_lineage == str(lin.path)
    assert set(notes) == {busco.LINEAGE_KEY, "gA.t1", "gB.t1"}
    track = gt.open_track(out)
    assert pd.is_domain_track(track)
    items = [it for ix in track._chroms.values() for it in ix.items]
    assert sorted(it.name for it in items) == ["Protein 1at1", "Protein 2at1"]
    # with an InterProScan track open too, a transcript keeps both notes
    t = doc.genes["gA"].transcripts[0]
    dom = tmp_path / ("ips" + pd.DOMAINS_SUFFIX)
    dom.write_text("##gff-version 3\n##domains\tgA.t1\t"
                   + pd.encode([pd.Domain("PF1", "Kinase", 4, 10)], t.protein(fetch))
                   + "\nchr1\tPfam\tprotein_domain\t110\t130\t.\t+\t.\tID=d1;Name=Kinase\n")
    both = pd.notes([track, gt.open_track(dom)])
    assert busco.has_busco(both["gA.t1"]) and "PF1" in both["gA.t1"]
    assert pd.check(t, fetch, both) == []
    cut = gm.Transcript(t.id, "+", exons=list(t.exons), cds=[(t.cds[0][0] + 60,
                                                             t.cds[-1][1])])
    texts = [i.text for i in pd.check(cut, fetch, both)]
    assert "Protein domain Kinase (PF1) lost or changed" in texts
    assert len(texts) == 1          # 20 aa shorter is still a complete BUSCO


def _wait_tracks(qapp, panel, n, timeout=10.0):
    import time

    t0 = time.time()
    while (len(panel.canvas.tracks) < n or not panel._tracks_btn.isEnabled()) \
            and time.time() - t0 < timeout:
        qapp.processEvents()
    qapp.processEvents()


def test_busco_window_and_curate_line_follow_the_models(qapp, tmp_path):
    from genomebrowser.widgets import busco_run
    from genomebrowser.widgets import contig_view as cv

    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    # gA complete, gB a fragment, 3at1 coded in the genome under gC with a wrong frame
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"][:110]),
                                    ("gC", prots["3at1"])])
    ann = tmp_path / "ann.gff3"
    text = ann.read_text().split("\n")
    for i, ln in enumerate(text):           # gC's CDS one base on: the frame is off
        if ln.startswith("chr1\t.\tCDS") and "Parent=gC.t1" in ln:
            f = ln.split("\t")
            f[3], f[4] = str(int(f[3]) + 1), str(int(f[4]) - 2)
            text[i] = "\t".join(f)
    ann.write_text("\n".join(text))
    seq = fetch(0, 10 ** 6)
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60))
                  + "\n")
    session = tmp_path / "g.fa_browser.rvgb"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    try:
        _wait_tracks(qapp, panel, 1)
        panel.genes.start_editing(0)
        _wait_tracks(qapp, panel, 2)
        e = panel.genes
        e._quiet = True
        w = e.open_busco()
        assert w.live is None and not w.start.isHidden() and w.table.isHidden()
        assert w.start_text.text() == "No BUSCO run yet for this gene track"
        assert w.start_btn.text() == "Run BUSCO…" and w.start_btn.isEnabled()
        # with the progress window, as in the app (closing it at the end once
        # counted as Stop, and the finished run was thrown away)
        out = e.check_busco(lin.path, wait=False)
        assert out == busco_run.out_path(e.track().path, "test_odb10")
        _wait_tracks(qapp, panel, 3)
        assert busco_run.busco_track(e) is not None
        line = e.panel.list.busco
        line.update_now()
        assert line.text() == "BUSCO 33.3%, 1 fragmented, 1 missing ›"
        # results found beside the annotation even when no BUSCO track is open (the
        # track loads later, or the app was restarted): never the start page again
        real = busco_run.busco_track
        busco_run.busco_track = lambda _e: None
        try:
            e.__dict__.pop("_busco_live", None)
            e.__dict__.pop("_busco_opening", None)
            assert busco_run.results_file(e) == out
            w.update_now(False)
            assert w.live is not None and w.start.isHidden()
        finally:
            busco_run.busco_track = real
        w.update_now(True)
        assert w.run_btn.text() == "Run again…" and w.find_btn.isEnabled()
        assert w.start.isHidden() and not w.table.isHidden()
        shown = {r.busco: r.status for r in w._shown}
        assert shown == {"2at1": "F", "3at1": "M"}          # To look at
        # find the missing one: inside gC, whose frame is off
        cands = busco_run.find_missing(e, w.live.saved, wait=True)
        assert cands is not None and cands.exists()
        w.update_now(True)
        row = next(i for i, r in enumerate(w._shown) if r.busco == "3at1")
        assert w.table.item(row, 2).text() == "gC"
        assert w.table.item(row, 4).text().startswith("Inside this gene")
        w.go(row)
        t = e.track()
        assert t.primary()[0].id == "gC"
        e.refresh()
        p = e.panel
        rows = [p.issues.item(i).text() for i in range(p.issues.count())]
        assert any("matches the genome here" in r for r in rows), rows
        # fix the frame: 3at1 complete at once, in the window and the line
        g = t.doc.genes["gC"]
        tr = g.transcripts[0]
        a, b = tr.cds[0][0] - 1, tr.cds[-1][1] + 2
        e.run(lambda: t.doc.set_cds(tr.id, a, b), t)
        line.update_now()
        assert line.text() == "BUSCO 66.7%, 1 fragmented ›"
        w.update_now(False)
        w.show_box.setCurrentIndex([k for _t, k in busco_run.SHOW].index("changed"))
        assert [(r.busco, r.status) for r in w._shown] == [("3at1", "S")]
        assert w.table.item(0, 4).text() == "Was missing"
        w.close()
    finally:
        panel.close()


def _write(tmp_path, done):
    out = tmp_path / ("ann" + busco.BUSCO_SUFFIX)
    out.write_text("\n".join(done.lines) + "\n")
    return out


def test_saved_results_come_back_and_follow_edits_live(tmp_path):
    prots = _proteins(4)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"]),
                                    ("gC", prots["2at1"]), ("gD", prots["3at1"][:120]),
                                    ("gE", "M" + "AKLV" * 50)])
    done = busco.run(doc, fetch, lin.path)
    saved = busco.read_saved(_write(tmp_path, done))
    assert saved.status == {"1at1": "S", "2at1": "D", "3at1": "F", "4at1": "M"}
    assert saved.genes["2at1"] == sorted(saved.genes["2at1"]) or set(
        saved.genes["2at1"]) == {"gB", "gC"}
    assert saved.summary.startswith("BUSCO test_odb10: C:50.0%")
    live = busco.Live(saved)
    fo = lambda t, g: fetch                                         # noqa: E731
    rows = {r.busco: r for r in live.refresh(doc, fo)}
    assert {b: r.status for b, r in rows.items()} == saved.status
    assert live.summary() == "C:50.0%[S:25.0%,D:25.0%],F:25.0%,M:25.0%,n:4"
    assert busco.ROW_NAMES[rows["3at1"].status] == "Fragmented"
    assert rows["3at1"].expected == 300 and rows["3at1"].genes == ["gD"]
    # delete gC: 2at1 is single now
    doc.delete_gene("gC")
    # gE now codes for 4at1 (a gene added since BUSCO ran): no longer missing
    gE = doc.genes["gE"].transcripts[0]
    seq = fetch(0, 10 ** 6)
    s0 = gE.cds[0][0]
    cds4 = "".join(_CODON[a] for a in prots["4at1"]) + "TAA"
    seq2 = seq[:s0] + cds4 + seq[s0 + len(cds4):]
    fetch2 = lambda s, e: seq2[s:e]                                 # noqa: E731
    gE.cds = [(s0, s0 + len(cds4))]
    gE.exons = [(s0, s0 + len(cds4))]
    rows = {r.busco: r for r in live.refresh(doc, lambda t, g: fetch2)}
    assert rows["2at1"].status == "S" and rows["2at1"].genes == ["gB"]
    assert rows["4at1"].status == "S" and rows["4at1"].genes == ["gE"]
    assert live.counts()["M"] == 0


def test_find_where_a_missing_busco_gene_is(tmp_path):
    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    # 3at1 is in the genome (two exons, an intron of 90 bp) but has no gene
    cds = "".join(_CODON[a] for a in prots["3at1"]) + "TAA"
    rnd = random.Random(3)
    filler = "".join(rnd.choice("ACGT") for _ in range(3000)).replace("ATG", "ACG")
    intron = "GTAAGT" + "TTAATTAATTAA" * 7 + "TTTTAG"
    genome = filler + cds[:450] + intron + cds[450:] + filler
    got = busco.scan_genome(lin, ["3at1", "2at1"], [("chr1", genome)], cpus=1)
    assert [c.busco for c in got] == ["3at1"]
    c = got[0]
    assert c.seqid == "chr1" and c.strand == "+"
    assert abs(c.start - 3000) < 30 and abs(c.end - (3000 + len(cds) + len(intron) - 3)) < 30
    assert len(c.parts) == 2
    # on the minus strand too
    from genomebrowser.backends.gene_models import reverse_complement
    got = busco.scan_genome(lin, ["3at1"], [("chr1", reverse_complement(genome))], cpus=1)
    assert got and got[0].strand == "-"
    lines = busco.candidate_lines(lin, got)
    path = tmp_path / ("ann.test_odb10" + busco.MISSING_SUFFIX)
    path.write_text("\n".join(lines) + "\n")
    assert busco.read_candidates(path)["3at1"][0] == "chr1"
    track = gt.open_track(path)
    assert not pd.is_domain_track(track)


def test_a_gene_whose_model_misses_the_busco_in_its_genome_gets_a_cross(tmp_path):
    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    # gA holds 1at1; gB lies where 3at1 is coded, but its CDS is one base off (frame)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["3at1"])])
    tB = doc.genes["gB"].transcripts[0]
    good = list(tB.cds)
    tB.cds = [(good[0][0] + 1, good[-1][1] - 2)]
    done = busco.run(doc, fetch, lin.path)
    assert done.result.status["3at1"] == "M"
    out = _write(tmp_path, done)
    seq = fetch(0, 10 ** 6)
    cands = busco.scan_genome(lin, done.result.missing(), [("chr1", seq)], cpus=1)
    assert [c.busco for c in cands] == ["3at1"]
    assert busco.overlapping_gene(doc, cands[0]) == "gB"
    assert busco.note_candidates(out, doc, lin, cands) == 1
    assert busco.note_candidates(out, doc, lin, cands) == 1          # replaced, not added
    notes = pd.read_notes(out)
    assert notes["gB.t1"].count("BUSCO:3at1 G") == 1
    assert [i.text for i in busco.check(tB, fetch, notes)] == [
        "BUSCO Protein 3at1 (3at1) matches the genome here, but not this protein "
        "(wrong exons or frame?)"]
    live = busco.Live(busco.read_saved(out))
    rows = {r.busco: r for r in live.refresh(doc, lambda t, g: fetch)}
    assert rows["3at1"].status == "M" and live.hints == {"3at1": "gB"}
    # the curator fixes the frame: no ✕, and the BUSCO is complete
    tB.cds = good
    assert busco.check(tB, fetch, notes) == []
    rows = {r.busco: r for r in live.refresh(doc, lambda t, g: fetch)}
    assert rows["3at1"].status == "S" and rows["3at1"].genes == ["gB"]


def test_a_right_model_just_under_the_cutoff_is_noted_not_crossed(tmp_path):
    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["3at1"])])
    tB = doc.genes["gB"].transcripts[0]
    full = busco.raw_score(lin, "3at1", tB.protein(fetch).rstrip("*"))
    assert full > 0
    lin.cutoff["3at1"] = full + 3                   # BUSCO's cutoff: 3 bits too strict
    assert busco.score_one(lin, "3at1", tB.protein(fetch)) is None     # "missing"
    cands = busco.scan_genome(lin, ["3at1"], [("chr1", fetch(0, 10 ** 6))], cpus=1)
    assert [c.busco for c in cands] == ["3at1"]
    out = tmp_path / ("ann.test_odb10" + busco.BUSCO_SUFFIX)
    out.write_text(f"##gff-version 3\n{busco.LINEAGE_KEY}\t{lin.path}\n"
                   "chr1\tBUSCO\tregion\t1\t2\t.\t+\t.\tID=x\n")
    assert busco.note_candidates(out, doc, lin, cands,
                                 protein_of=lambda t, g: t.protein(fetch)) == 1
    notes = pd.read_notes(out)
    assert "BUSCO:3at1 W" in notes["gB.t1"]
    assert busco.check(tB, fetch, notes) == []      # no ✕: the model is right
