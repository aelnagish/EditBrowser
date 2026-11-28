"""InterProScan domains on the gene models: reading the TSV, the domain track, and the
check that flags an edit losing a domain."""
from __future__ import annotations

import time

from genomebrowser.backends import gene_models as gm
from genomebrowser.backends import genome_tracks as gt
from genomebrowser.backends import protein_domains as pd

# a protein "MKT…": ATG AAA ACG then GGC repeats, a stop; CDS 101-160 on +
_CODONS = "ATG" + "AAA" + "ACG" + "TGG" * 3 + "GAA" * 4 + "CAT" * 6 + "GGC" * 4 + "TAA"


def _genome():
    seq = "C" * 100 + _CODONS + "C" * (1000 - 100 - len(_CODONS))
    return seq, (lambda s, e: seq[s:e])


def _tx(seq_len=len(_CODONS)):
    return gm.Transcript("t1", "+", exons=[(50, 300)], cds=[(100, 100 + seq_len)])


def _tsv(path, rows):
    """rows: (protein id, md5, length, analysis, acc, desc, start, end)."""
    path.write_text("".join(
        "\t".join([pid, md5, str(n), ana, acc, desc, str(s), str(e), "1e-20", "T",
                   "28-11-2026", "IPR000719", "Protein kinase domain"]) + "\n"
        for pid, md5, n, ana, acc, desc, s, e in rows))
    return path


def test_read_interproscan_keeps_pfam_when_there_is_pfam(tmp_path):
    p = _tsv(tmp_path / "ips.tsv", [
        ("t1", "ABC", 30, "Pfam", "PF00069", "Protein kinase domain", 4, 12),
        ("t1", "abc", 30, "MobiDBLite", "mobidb-lite", "consensus disorder", 1, 30),
        ("t1", "abc", 30, "Gene3D", "G3DSA:1", "-", 2, 20),
        ("t2", "def", 40, "Gene3D", "G3DSA:2", "-", 2, 20)])
    got = pd.read_interproscan(p)
    assert list(got) == ["t1"]
    d = got["t1"][0]
    assert (d.acc, d.name, d.start, d.end, d.md5, d.length) == \
        ("PF00069", "Protein kinase domain", 4, 12, "abc", 30)
    # no Pfam in the file: the other domain databases
    p2 = _tsv(tmp_path / "ips2.tsv", [("t2", "def", 40, "Gene3D", "G3DSA:2", "-", 2, 20)])
    assert [d.acc for d in pd.read_interproscan(p2)["t2"]] == ["G3DSA:2"]


def test_a_domain_is_found_again_wherever_it_moved():
    _seq, fetch = _genome()
    t = _tx()
    prot = t.protein(fetch)
    assert prot.startswith("MKTWWWEEEE")
    note = pd.encode([pd.Domain("PF1", "Kinase", 4, 10)], prot)
    k = pd.decode(note)[0]
    assert (k.acc, k.name, k.start, k.end, k.anchor) == ("PF1", "Kinase", 4, 10, "WWWEEE")
    assert pd.find(prot, k) == 4
    assert pd.find("MA" + prot, k) == 6                  # moved two places on
    assert pd.find(prot.replace("EEEE", "EEQE"), k) is None
    table = {"t1": note}
    assert pd.check(t, fetch, table) == []
    # the CDS now starts after the domain: lost
    cut = gm.Transcript("t1", "+", exons=[(50, 300)], cds=[(100 + 30, 100 + len(_CODONS))])
    got = [i.text for i in pd.check(cut, fetch, table)]
    assert got == ["Protein domain Kinase (PF1) lost or changed"]
    assert [i.text for i in gm.check_transcript(cut, fetch, None, domains=table)
            if i.text.startswith("Protein domain")] == got
    from genomebrowser.widgets.gene_review import issue_kind
    assert issue_kind(got[0]) == "protein"


def test_load_matches_by_id_and_protein_and_writes_the_track(tmp_path):
    seq, fetch = _genome()
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + seq + "\n")
    ann = tmp_path / "a.gff3"
    ann.write_text("chr1\t.\tgene\t51\t300\t.\t+\t.\tID=g1\n"
                   "chr1\t.\tmRNA\t51\t300\t.\t+\t.\tID=t1;Parent=g1\n"
                   "chr1\t.\texon\t51\t300\t.\t+\t.\tParent=t1\n"
                   f"chr1\t.\tCDS\t101\t{100 + len(_CODONS)}\t.\t+\t0\tParent=t1\n")
    doc = gm.GeneDocument(ann, journal=False)
    text, n = pd.proteins_fasta(doc, fetch)
    assert n == 1 and text.startswith(">t1\nMKTWWW") and "*" not in text
    prot = doc.genes["g1"].transcripts[0].protein(fetch)
    md5 = pd.protein_md5(prot)
    table = pd.read_interproscan(_tsv(tmp_path / "ips.tsv", [
        ("t1", md5, 24, "Pfam", "PF1", "Kinase", 4, 10),
        ("t9", md5, 24, "Pfam", "PF1", "Kinase", 4, 10),           # no such transcript
    ]))
    got = pd.load(doc, table, fetch)
    assert (got.matched, got.changed, got.missing) == (1, 0, 1)
    out = tmp_path / ("ips" + pd.DOMAINS_SUFFIX)
    out.write_text("\n".join(got.lines) + "\n")
    assert pd.read_notes(out) == {"t1": got.notes["t1"]}
    track = gt.open_track(out)
    items = [it for ix in track._chroms.values() for it in ix.items]
    # amino acids 4-10 = bases 110-130 (0-based) on the genome
    assert [(it.start, it.end, it.name) for it in items] == [(109, 130, "Kinase")]
    assert pd.is_domain_track(track)
    assert pd.notes([track]) == {"t1": got.notes["t1"]}
    assert pd.notes([]) is None
    # another protein now (md5 differs): skipped
    table["t1"][0].md5 = "0" * 32
    got = pd.load(doc, table, fetch)
    assert (got.matched, got.changed) == (0, 1)


def test_domain_parts_follow_the_cds_across_an_intron_and_on_minus():
    t = gm.Transcript("t", "+", exons=[(0, 100), (200, 300)], cds=[(90, 100), (200, 260)])
    # aa 3-5 = CDS bases 6-15: 96-100 then 200-205
    assert pd.domain_parts(t, 3, 5) == [(96, 100), (200, 205)]
    m = gm.Transcript("t", "-", exons=[(0, 100), (200, 300)], cds=[(90, 100), (200, 260)])
    # on minus the CDS starts at 260: aa 1-2 = 254-260
    assert pd.domain_parts(m, 1, 2) == [(254, 260)]


def _wait_tracks(qapp, panel, n, timeout=10.0):
    t0 = time.time()
    while (len(panel.canvas.tracks) < n or not panel._tracks_btn.isEnabled()) \
            and time.time() - t0 < timeout:
        qapp.processEvents()
    qapp.processEvents()


def test_genes_menu_shows_domains_and_flags_an_edit_that_loses_one(qapp, tmp_path):
    from genomebrowser.widgets import contig_view as cv

    seq, fetch = _genome()
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    ann = tmp_path / "ann.gff3"
    ann.write_text("chr1\t.\tgene\t51\t300\t.\t+\t.\tID=g1;Name=GeneA\n"
                   "chr1\t.\tmRNA\t51\t300\t.\t+\t.\tID=t1;Parent=g1\n"
                   "chr1\t.\texon\t51\t300\t.\t+\t.\tParent=t1\n"
                   f"chr1\t.\tCDS\t101\t{100 + len(_CODONS)}\t.\t+\t0\tParent=t1\n")
    session = tmp_path / "g.fa_browser.rvgb"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    try:
        _wait_tracks(qapp, panel, 1)
        panel.genes.start_editing(0)
        _wait_tracks(qapp, panel, 2)
        panel.canvas.show_range(0, 400)
        qapp.processEvents()
        e = panel.genes
        e._quiet = True
        faa = e.export_proteins(tmp_path / "p.fa")
        assert faa.read_text().startswith(">t1\nMKTWWW")
        prot = faa.read_text().split("\n", 1)[1].replace("\n", "")
        tsv = _tsv(tmp_path / "ips.tsv", [("t1", pd.protein_md5(prot), len(prot), "Pfam",
                                           "PF1", "Kinase", 4, 10)])
        out = e.load_domains(tsv)
        assert out == tmp_path / ("ips" + pd.DOMAINS_SUFFIX)
        _wait_tracks(qapp, panel, 3)
        assert any(pd.is_domain_track(x) for x in panel.canvas.tracks)
        t = e.track()
        t.select("t1")
        e.refresh()
        p = e.panel
        rows = [p.issues.item(i).text() for i in range(p.issues.count())]
        assert not any(r.startswith("Protein domain") for r in rows)
        # move the CDS start past the domain: the card says it is lost
        e.run(lambda: t.doc.set_cds("t1", 130, 100 + len(_CODONS)), t)
        t.select("t1")
        e.refresh()
        rows = [p.issues.item(i).text() for i in range(p.issues.count())]
        assert "Protein domain Kinase (PF1) lost or changed" in rows
        e.review.schedule()
        e.review.finish_now()
        kinds = {k for fs in e.review.flags.values() for f in fs if f.tid == "t1"
                 for k in f.kinds}
        assert "protein" in kinds
    finally:
        panel.close()


def test_a_signal_peptide_must_stay_at_the_start(tmp_path):
    p = _tsv(tmp_path / "ips.tsv", [
        ("t1", "abc", 24, "SignalP_EUK", "SignalP-noTM", "-", 1, 6),
        ("t1", "abc", 24, "Phobius", "SIGNAL_PEPTIDE", "Signal peptide region", 1, 7),
        ("t1", "abc", 24, "Pfam", "PF1", "Kinase", 10, 20)])
    got = pd.read_interproscan(p)["t1"]
    assert [(d.acc, d.name, d.start, d.end) for d in got] == [
        ("SignalPeptide", "Signal peptide", 1, 6), ("PF1", "Kinase", 10, 20)]
    _seq, fetch = _genome()
    t = _tx()
    prot = t.protein(fetch)
    table = {"t1": pd.encode(got[:1], prot)}
    assert pd.check(t, fetch, table) == []
    # a start codon 9 bp earlier (3 new amino acids in front): still fine
    t3 = gm.Transcript("t1", "+", exons=[(50, 300)], cds=[(91, 100 + len(_CODONS))])
    assert pd.check(t3, fetch, table) == []
    # 18 bp earlier (6 new amino acids): the signal peptide no longer starts it
    t4 = gm.Transcript("t1", "+", exons=[(50, 300)], cds=[(82, 100 + len(_CODONS))])
    assert [i.text for i in pd.check(t4, fetch, table)] == [
        "Signal peptide lost: no longer at the start of the protein"]


def test_isoform_candidates_are_judged_by_the_domains_of_their_transcript():
    from types import SimpleNamespace

    from genomebrowser.widgets.gene_editor import candidate_checks

    _seq, fetch = _genome()
    t = _tx()
    note = pd.encode([pd.Domain("PF1", "Kinase", 4, 10)], t.protein(fetch))
    keeps = SimpleNamespace(strand="+", exons=[(50, 300)], cds=list(t.cds), based_on="t1")
    candidate_checks(keeps, fetch, None, domains={"t1": note})
    assert not any(i.text.startswith("Protein domain") for i in keeps.issues)
    loses = SimpleNamespace(strand="+", exons=[(50, 300)],
                            cds=[(130, 100 + len(_CODONS))], based_on="")
    candidate_checks(loses, fetch, None, domains={"t1": note}, base_ids=["t1"])
    assert "Protein domain Kinase (PF1) lost or changed" in [i.text for i in loses.issues]
