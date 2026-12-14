"""Local sessions are saved in IGV's session format (IGV opens them, EditBrowser keeps
everything of its own inside an element IGV skips), and sessions IGV saved open in
EditBrowser."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import igv_session as igv


def _files(tmp: Path) -> dict:
    (tmp / "g.fa").write_text(">chr1\nACGTACGTAC\n")
    names = {"gff": "genes.gb_curated.gff3", "bw": "cov.bw", "bam": "reads.bam",
             "rm": "repeats.out", "maf": "aln.maf", "noidx": "plain.bam"}
    for k, n in names.items():
        (tmp / n).write_text("x\n" if k != "rm" else
                             "   SW  perc perc perc  query\n score  div. del. ins.  sequence\n")
    (tmp / "reads.bam.bai").write_text("i")
    (tmp / "aln.maf").write_text("##maf version=1\na score=1\ns chr1 0 2 + 10 AC\n")
    return {k: tmp / n for k, n in names.items()}


def _tracks(f: dict) -> list[dict]:
    return [
        {"path": str(f["gff"]), "name": "Curated genes",
         "settings": {"editable": True, "mode": "squished"}},
        {"path": str(f["bw"]), "name": "Coverage",
         "settings": {"color": "#3a6ea5", "height": 60, "range_min": 0.0, "range_max": 25.0}},
        {"path": str(f["bam"]), "name": "Reads", "settings": {"hidden": True,
                                                              "color_by": "strand"}},
        {"path": str(f["rm"]), "name": "RepeatMasker", "settings": {}},
        {"path": str(f["maf"]), "name": "Alignment", "settings": {}},
        {"path": str(f["noidx"]), "name": "No index", "settings": {}},
        {"path": "/nowhere/web/tracks/abc/x.bw", "name": "Web signal",
         "url": "https://example.org/x.bw", "settings": {}},
        {"path": str(f["gff"].with_name("gone.gff3")), "name": "Missing", "settings": {}},
    ]


def _resources(root: ET.Element) -> list[str]:
    return [r.get("path") for r in root.iter("Resource")]


def test_local_session_is_an_igv_session_with_only_files_igv_loads(tmp_path):
    f = _files(tmp_path)
    s = tmp_path / "work.rvgb"
    bms = [{"name": "Gene A", "chrom": "chr1", "start": 2, "end": 8, "note": "check",
            "color": "#e74c3c"}]
    gt.write_session(s, tmp_path / "g.fa", _tracks(f), "chr1:1-10",
                     {"bookmarks": bms, "recent": [{"locus": "chr1:3-4"}]})
    text = s.read_text()
    assert text.startswith("<?xml")
    root = ET.fromstring(text)
    assert root.tag == "Session"
    assert root.get("genome") == "g.fa"         # files in its folder: relative, like IGV
    assert root.get("locus") == "chr1:1-10"
    # IGV gets the GFF, the bigWig and the indexed BAM; never the web track, the
    # missing file, RepeatMasker .out, MAF or a BAM without index
    assert _resources(root) == ["genes.gb_curated.gff3", "cov.bw", "reads.bam"]
    bam = [r for r in root.iter("Resource") if r.get("path") == "reads.bam"][0]
    assert bam.get("index") == "reads.bam.bai"
    tracks = {t.get("id"): t for t in root.iter("Track")}
    assert tracks["genes.gb_curated.gff3"].get("displayMode") == "SQUISHED"
    cov = tracks["cov.bw"]
    assert cov.get("color") == "58,110,165" and cov.get("height") == "60"
    assert cov.get("autoScale") == "false"
    assert cov.find("DataRange").get("maximum") == "25"
    assert tracks["reads.bam"].get("visible") == "false"
    reg = root.find("Regions/Region")
    assert (reg.get("chromosome"), reg.get("start"), reg.get("end")) == ("chr1", "2", "8")
    # IGV's reader only acts on names it knows: our part is one element, no "Track"
    # or "Session" elements inside it (IGV looks those up anywhere in the file)
    own = root.find("EditBrowser")
    assert own is not None and len(list(own)) == 0

    back = gt.read_session(s)
    assert [t["name"] for t in back["tracks"]] == [t["name"] for t in _tracks(f)]
    assert back["tracks"][0]["settings"]["editable"] is True
    assert back["tracks"][2]["settings"]["color_by"] == "strand"
    assert back["tracks"][6]["path"] == "https://example.org/x.bw"   # not cached here
    assert back["bookmarks"] == bms
    assert back["recent"] == [{"locus": "chr1:3-4"}]


def test_names_with_cdata_end_and_quotes_survive(tmp_path):
    f = _files(tmp_path)
    s = tmp_path / "odd.rvgb"
    tracks = [{"path": str(f["gff"]), "name": 'a "b" <c> ]]> & d', "settings": {}}]
    gt.write_session(s, tmp_path / "g.fa", tracks, "")
    ET.fromstring(s.read_text())
    assert gt.read_session(s)["tracks"][0]["name"] == 'a "b" <c> ]]> & d'


def test_online_session_stays_json(tmp_path):
    s = tmp_path / "web.rvgb"
    data = {"format": gt.SESSION_FORMAT, "version": 1, "reference": "/cache/hg38.2bit",
            "reference_url": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit",
            "tracks": [], "locus": ""}
    gt.save_session_data(s, data)
    assert json.loads(s.read_text())["reference_url"].endswith("hg38.2bit")


def test_old_json_session_opens_and_becomes_igv_on_save(tmp_path):
    f = _files(tmp_path)
    s = tmp_path / "old.rvgb"
    s.write_text(json.dumps({"format": gt.SESSION_FORMAT, "version": 1,
                             "reference": str(tmp_path / "g.fa"),
                             "tracks": [{"path": str(f["bw"]), "name": "bw", "settings": {}}],
                             "locus": "chr1:1-5", "bookmarks": [
                                 {"name": "x", "chrom": "chr1", "start": 0, "end": 1}]}))
    assert gt.is_session_path(s)
    assert gt.read_session(s)["tracks"][0]["name"] == "bw"
    gt.write_session(s, tmp_path / "g.fa", gt.read_session(s)["tracks"], "chr1:1-5")
    assert s.read_text().startswith("<?xml")
    assert gt.read_session(s)["bookmarks"][0]["name"] == "x"     # kept from the file


IGV_SAVED = """<?xml version="1.0" encoding="UTF-8" standalone="no"?>
<Session genome="g.fa" hasGeneTrack="false" locus="chr1:2-9" nextAutoscaleGroup="2" version="8">
    <Resources>
        <Resource name="Cov" path="cov.bw" type="bigwig"/>
        <Resource path="sub/genes.gff3"/>
        <Resource path="tumor.seg"/>
        <Resource path="https://example.org/remote.bam" index="https://example.org/remote.bam.bai"/>
    </Resources>
    <Panel height="400" name="DataPanel" width="1200">
        <Track attributeKey="Cov" autoScale="false" clazz="org.broad.igv.track.DataSourceTrack" color="200,0,0" fontSize="10" height="80" id="cov.bw" name="My coverage" renderer="BAR_CHART" visible="true" windowFunction="mean">
            <DataRange baseline="0.0" drawBaseline="true" flipAxis="false" maximum="40.0" minimum="0.0" type="LINEAR"/>
        </Track>
        <Track attributeKey="tumor" clazz="org.broad.igv.track.DataSourceTrack" id="tumor.seg_S1" name="S1" visible="true"/>
    </Panel>
    <Panel name="FeaturePanel">
        <Track attributeKey="Reference sequence" clazz="org.broad.igv.track.SequenceTrack" id="Reference sequence" name="Reference sequence" visible="true"/>
        <Track attributeKey="genes" clazz="org.broad.igv.track.FeatureTrack" displayMode="EXPANDED" id="sub/genes.gff3" name="Genes" visible="false"/>
    </Panel>
    <Regions>
        <Region chromosome="chr1" description="peak" end="7" start="3"/>
    </Regions>
    <GeneList name="mine">A B</GeneList>
</Session>
"""


def _igv_saved(tmp: Path) -> Path:
    (tmp / "g.fa").write_text(">chr1\nACGTACGTAC\n")
    (tmp / "cov.bw").write_text("x")
    (tmp / "sub").mkdir()
    (tmp / "sub" / "genes.gff3").write_text("##gff-version 3\n")
    (tmp / "tumor.seg").write_text("x")
    s = tmp / "from_igv.xml"
    s.write_text(IGV_SAVED)
    return s


def test_opens_a_session_igv_saved(tmp_path):
    s = _igv_saved(tmp_path)
    assert gt.is_session_path(s)
    other = tmp_path / "plain.xml"
    other.write_text("<?xml version='1.0'?><project/>")
    assert not gt.is_session_path(other)
    data = gt.read_session(s)
    assert data["reference"] == str(tmp_path / "g.fa")
    assert data["locus"] == "chr1:2-9"
    names = [t["name"] for t in data["tracks"]]
    # in IGV's order (panels top to bottom), the .seg (EditBrowser can't show) left out
    assert names == ["My coverage", "Genes", "remote.bam"]
    cov, genes, web = data["tracks"]
    assert cov["settings"]["color"] == "#c80000"
    assert cov["settings"]["height"] == 80
    assert (cov["settings"]["range_min"], cov["settings"]["range_max"]) == (0.0, 40.0)
    assert genes["path"] == str(tmp_path / "sub" / "genes.gff3")
    assert genes["settings"]["hidden"] is True and genes["settings"]["mode"] == "expanded"
    assert web["path"] == "https://example.org/remote.bam"
    assert data["bookmarks"][0] == {"name": "peak", "chrom": "chr1", "start": 3, "end": 7,
                                    "note": ""}


def test_saving_an_igv_session_keeps_what_editbrowser_does_not_show(tmp_path):
    s = _igv_saved(tmp_path)
    data = gt.read_session(s)
    gt.write_session(s, Path(data["reference"]), data["tracks"], data["locus"],
                     {"bookmarks": data["bookmarks"]})
    root = ET.fromstring(s.read_text())
    assert root.get("nextAutoscaleGroup") == "2"
    res = _resources(root)
    assert str(tmp_path / "tumor.seg") in res               # kept for IGV
    assert "https://example.org/remote.bam" not in res      # local genome: web left out
    ids = [t.get("id") for t in root.iter("Track")]
    assert "Reference sequence" in ids and str(tmp_path / "tumor.seg") + "_S1" not in ids
    cov = [t for t in root.iter("Track") if t.get("id") == "cov.bw"][0]
    assert cov.get("renderer") == "BAR_CHART" and cov.get("name") == "My coverage"
    panels = [p.get("name") for p in root.iter("Panel")]
    assert panels == ["DataPanel", "FeaturePanel"]
    genes = [t for t in root.iter("Track") if t.get("id") == "sub/genes.gff3"]
    assert genes and genes[0].get("visible") == "false"
    assert root.find("GeneList").text == "A B"
    assert len(root.findall("Regions/Region")) == 1
    # and EditBrowser reads its own copy back
    again = gt.read_session(s)
    assert [t["name"] for t in again["tracks"]] == ["My coverage", "Genes", "remote.bam"]


def test_igv_genome_names_open_from_ucsc(tmp_path):
    assert igv.genome_from_igv("hg38", tmp_path) == (
        "", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit")
    assert igv.genome_from_igv("GCF_000001405.40", tmp_path)[1].endswith(
        "/hubs/GCF/000/001/405/GCF_000001405.40/GCF_000001405.40.2bit")
    assert igv.genome_from_igv("ref/g.fa", tmp_path) == (str(tmp_path / "ref" / "g.fa"), "")
    j = tmp_path / "my.json"
    j.write_text(json.dumps({"id": "x", "fastaURL": "seq/x.fa"}))
    assert igv.genome_from_igv("my.json", tmp_path) == (str(tmp_path / "seq" / "x.fa"), "")


def test_igv_genome_name_session_keeps_the_name_for_igv(tmp_path):
    s = tmp_path / "h.xml"
    s.write_text('<Session genome="hg38" locus="chr1:1-100" version="8"></Session>')
    data = gt.load_session_data(s)
    assert data["reference_url"].endswith("hg38.2bit")
    data["reference"] = "/cache/hg38.2bit"
    gt.save_session_data(s, data)
    assert ET.fromstring(s.read_text()).get("genome") == "hg38"


def test_a_file_outside_the_session_folder_stays_absolute(tmp_path):
    f = _files(tmp_path)
    sub = tmp_path / "sessions"
    sub.mkdir()
    s = sub / "s.xml"
    gt.write_session(s, tmp_path / "g.fa", [{"path": str(f["bw"]), "name": "bw"}], "")
    root = ET.fromstring(s.read_text())
    assert root.get("genome") == str(tmp_path / "g.fa")
    assert _resources(root) == [str(f["bw"])]


def test_window_opens_an_igv_session_and_saves_one(qapp, tmp_path):
    """A session IGV saved opens in a browser tab with its track, bookmark and place;
    Save Session writes IGV's format (.xml when asked)."""
    from PySide6.QtCore import QElapsedTimer, QSettings

    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope,
                      str(tmp_path / "settings"))
    QSettings().clear()
    from editbrowser.app import WindowManager

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2000 + "\n")
    (tmp_path / "genes.bed").write_text("chr1\t10\t90\tgeneA\n")
    s = tmp_path / "igv.xml"
    s.write_text('<?xml version="1.0"?>\n<Session genome="g.fa" locus="chr1:21-300" '
                 'version="8"><Resources><Resource path="genes.bed"/></Resources>'
                 '<Panel name="FeaturePanel"><Track id="genes.bed" name="My genes" '
                 'displayMode="SQUISHED"/></Panel><Regions><Region chromosome="chr1" '
                 'start="40" end="60" description="look"/></Regions></Session>\n')
    m = WindowManager()
    try:
        assert m.open_path(s)
        win = m.windows[0]
        t = QElapsedTimer()
        t.start()
        while not (win._tab() and win._tab().loaded and win.panel.canvas.tracks) \
                and t.elapsed() < 5000:
            qapp.processEvents()
        panel = win.panel
        assert win.reference == fa
        assert [x.name for x in panel.canvas.tracks] == ["My genes"]
        assert panel.canvas.tracks[0].settings.get("mode") == "squished"
        assert [b.name for b in panel._bookmarks] == ["look"]
        out = win.save_session_as(str(tmp_path / "saved.xml"))
        assert out == tmp_path / "saved.xml"
        root = ET.fromstring(out.read_text())
        assert root.get("genome") == "g.fa"
        assert _resources(root) == ["genes.bed"]
        assert root.find("Regions/Region").get("description") == "look"
    finally:
        for w in list(m.windows):
            w.close()
        qapp.processEvents()
        QSettings().clear()


def test_open_session_hands_a_ucsc_session_file_to_the_ucsc_reader(qapp, tmp_path,
                                                                    monkeypatch):
    """qian 2026-12-13: Open Session also opens a UCSC session saved to a file."""
    from editbrowser.widgets import genome_browser_window as gbw
    from editbrowser.widgets import web_open as wo

    u = tmp_path / "my_ucsc_session.txt"
    u.write_text("db hg38\nposition chr17:7661779-7687538\nknownGene full\n")
    assert wo.is_ucsc_session_file(u) and not gt.is_session_path(u)
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\nACGT\n")
    assert not wo.is_ucsc_session_file(fa)
    got = []
    monkeypatch.setattr(wo, "open_ucsc_session_file", lambda parent, p: got.append(p))
    win = gbw.GenomeBrowserWindow.__new__(gbw.GenomeBrowserWindow)
    gbw.GenomeBrowserWindow.open_session_file(win, str(u))
    assert got == [u]
    got.clear()
    assert gbw.GenomeBrowserWindow.open_genome_in(win, u) is None     # dropped
    assert got == [u]
