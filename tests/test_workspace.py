"""Several genomes in one window (tabs), the Genomes / Files sidebar."""

from __future__ import annotations

from pathlib import Path

import pytest
from PySide6.QtCore import QMimeData, QPointF, Qt, QUrl
from PySide6.QtGui import QDropEvent

from genomeflow.backends import genome_tracks as gt


def _fasta(folder: Path, name: str, seq: str = "ACGT" * 200) -> Path:
    path = folder / name
    path.write_text(">chr1\n" + seq + "\n>chr2\n" + seq[:400] + "\n")
    return path


def _wait(qapp, cond, ms: int = 4000) -> bool:
    from PySide6.QtCore import QElapsedTimer

    t = QElapsedTimer()
    t.start()
    while not cond() and t.elapsed() < ms:
        qapp.processEvents()
    return cond()


@pytest.fixture
def isolated_settings(tmp_path, monkeypatch):
    """Keep recent genomes / open tabs / sidebar folder out of the real settings."""
    from PySide6.QtCore import QSettings

    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope,
                      str(tmp_path / "settings"))
    QSettings().clear()
    yield
    QSettings().clear()


@pytest.fixture
def two_genomes(tmp_path):
    a = _fasta(tmp_path, "Csat_v2.fa")
    b = _fasta(tmp_path, "Ccart_v1.fa")
    (tmp_path / "genes.gff3").write_text(
        "chr1\t.\tgene\t11\t200\t.\t+\t.\tID=g1\n")
    (tmp_path / "CroSat.bed").write_text("chr1\t10\t90\tCroSat1\n")
    return a, b


def test_a_second_genome_opens_as_a_tab_of_the_same_window(
        qapp, tmp_path, two_genomes, isolated_settings):
    from genomeflow.app import WindowManager

    a, b = two_genomes
    manager = WindowManager()
    assert manager.open_path(a)
    win = manager.windows[0]
    # the genome drop-down / sidebar asks for b: a new tab, not a new window
    win.genomeRequested.emit(b)
    assert len(manager._visible()) == 1
    assert win.tab_widget.count() == 2
    assert [t.reference.name for t in win.genome_tabs()] == ["Csat_v2.fa", "Ccart_v1.fa"]
    assert win.windowTitle() == "GenomeFlow — Ccart_v1.fa"
    assert win.reference == b and win.session == b.with_name(b.name + "_browser.rvgb")
    assert _wait(qapp, lambda: win._tab().loaded and win.panel.canvas.model is not None)
    # asking for a genome that is open brings its tab forward
    manager.open_path(a)
    assert win.tab_widget.count() == 2 and win.reference == a
    # each tab keeps its own view
    assert win.genome_tabs()[0].panel is not win.genome_tabs()[1].panel
    win.close()


def test_closing_a_tab_keeps_the_window_and_the_last_tab_closes_it(
        qapp, tmp_path, two_genomes, isolated_settings):
    from genomeflow.app import WindowManager

    a, b = two_genomes
    manager = WindowManager()
    manager.open_path(a)
    win = manager.windows[0]
    win.genomeRequested.emit(b)
    win.close_tab(1)
    assert win.isVisible() and win.tab_widget.count() == 1 and win.reference == a
    win.close_tab(0)
    assert not win.isVisible()


def test_open_tabs_come_back_next_time(qapp, tmp_path, two_genomes, isolated_settings):
    from genomeflow.app import WindowManager

    a, b = two_genomes
    manager = WindowManager()
    manager.open_path(a)
    win = manager.windows[0]
    win.genomeRequested.emit(b)
    win.close()
    qapp.processEvents()
    again = WindowManager()
    assert again.open_last()
    win2 = again.windows[0]
    names = [t.reference.name for t in win2.genome_tabs()]
    assert names[0] == "Ccart_v1.fa" and set(names) == {"Csat_v2.fa", "Ccart_v1.fa"}
    assert win2.genome_tabs()[1].loaded is False      # loads when first shown
    win2.close()


def test_sidebar_lists_genomes_with_their_tracks(
        qapp, tmp_path, two_genomes, isolated_settings):
    from genomeflow.app import WindowManager

    a, b = two_genomes
    manager = WindowManager()
    manager.open_path(a)
    win = manager.windows[0]
    win.panel.genes.add_files([tmp_path / "genes.gff3"])
    assert _wait(qapp, lambda: len(win.panel.canvas.tracks) == 1)
    win.genomeRequested.emit(b)
    win._sync_sidebar()
    tree = win.sidebar.genomes
    tops = [tree.topLevelItem(i) for i in range(tree.topLevelItemCount())]
    genomes = [t for t in tops if t.data(0, Qt.ItemDataRole.UserRole) == "genome"]
    assert [g.text(0) for g in genomes] == ["Csat_v2.fa", "Ccart_v1.fa"]
    assert [genomes[0].child(i).text(0) for i in range(genomes[0].childCount())] == [
        "genes.gff3"]
    assert genomes[1].font(0).bold() and not genomes[0].font(0).bold()   # in front
    # clicking a genome brings its tab forward
    win.sidebar._on_genome_item(genomes[0])
    assert win.reference == a
    # clicking a track of the other genome switches to it and selects the track
    win.tab_widget.setCurrentIndex(1)
    win.sidebar._on_genome_item(genomes[0].child(0))
    assert win.reference == a and 0 in win.panel.canvas.selected_tracks
    win.close()


def test_files_double_click_opens_fasta_as_genome_and_adds_tracks(
        qapp, tmp_path, two_genomes, isolated_settings):
    from genomeflow.app import WindowManager

    a, b = two_genomes
    manager = WindowManager()
    manager.open_path(a)
    win = manager.windows[0]
    side = win.sidebar
    assert side.root() == tmp_path                       # the genome's folder
    _wait(qapp, lambda: win.panel.canvas.model is not None)
    side.open_file(tmp_path / "CroSat.bed")              # a track: joins the genome in view
    assert _wait(qapp, lambda: [t.name for t in win.panel.canvas.tracks] == ["CroSat.bed"])
    side.open_file(b)                                    # a FASTA: a genome, new tab
    assert win.tab_widget.count() == 2 and win.reference == b
    # the file list hides what GenomeFlow cannot open
    (tmp_path / "notes.docx").write_text("x")
    assert "*.docx" not in side.fs_model.nameFilters()
    assert "*.bam" in side.fs_model.nameFilters() and "*.fa" in side.fs_model.nameFilters()
    win.close()


def test_track_dropped_on_a_genome_row_goes_to_that_genome(
        qapp, tmp_path, two_genomes, isolated_settings):
    from genomeflow.app import WindowManager

    a, b = two_genomes
    manager = WindowManager()
    manager.open_path(a)
    win = manager.windows[0]
    win.genomeRequested.emit(b)                          # b in front
    first_key = id(win.genome_tabs()[0].panel)
    win.sidebar.addTracksRequested.emit(first_key, [tmp_path / "CroSat.bed"])
    assert win.reference == a
    assert _wait(qapp, lambda: [t.name for t in win.panel.canvas.tracks] == ["CroSat.bed"])
    assert win.genome_tabs()[1].panel.canvas.tracks == []
    win.close()


def test_fasta_dropped_on_the_genomes_list_opens_it(qapp, tmp_path, two_genomes,
                                                    isolated_settings):
    from genomeflow.app import WindowManager

    a, b = two_genomes
    manager = WindowManager()
    manager.open_path(a)
    win = manager.windows[0]
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(b))])
    tree = win.sidebar.genomes
    ev = QDropEvent(QPointF(5, 5), Qt.DropAction.CopyAction, mime,
                    Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier)
    tree.dropEvent(ev)
    assert win.tab_widget.count() == 2 and win.reference == b
    win.close()


def test_sidebar_can_be_hidden(qapp, tmp_path, two_genomes, isolated_settings):
    from genomeflow.widgets.genome_browser_window import GenomeBrowserWindow

    a, _b = two_genomes
    session = gt.session_path_for(a)
    gt.write_session(session, a, [])
    win = GenomeBrowserWindow(session, a)
    win.open_session()
    assert win.sidebar.isVisible()
    win.sidebar_action.trigger()
    assert not win.sidebar.isVisible()
    win.close()
