"""Genome files that need a step before they open (called from ``session_for``):

- a FASTA compressed with plain gzip cannot be read by position: ask once whether
  to make a bgzip copy (smaller, recommended) or an uncompressed copy beside it, and
  open that copy. A copy made before (and still newer than the file) is used
  without asking.
- a GenBank file: its sequences are written once to ``<file>.fa`` beside it and
  opened as the genome, with the GenBank file itself as an annotation track.
.2bit and bgzipped FASTA need nothing here (read by position as they are).
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QEventLoop, QThread, Signal
from PySide6.QtWidgets import QApplication, QMessageBox, QWidget


def prepare_genome(path: Path, parent: QWidget | None = None) -> tuple[Path, list[dict]]:
    """(the file to open as the genome, tracks to start its session with). Raises
    ``IndexCancelled`` when the user cancels, TrackError / OSError on failure."""
    from genomebrowser.backends import genbank
    from genomebrowser.backends import seq_files as sf

    path = Path(path)
    if genbank.is_genbank(path) or (not path.name.lower().endswith(
            sf.FASTA_SUFFIXES + sf.FASTA_GZ_SUFFIXES + sf.TWOBIT_SUFFIXES)
            and genbank.looks_like_genbank(path)):
        fasta = genbank.fasta_copy_path(path)
        if not _current(path, fasta):
            fasta = run_with_progress(
                parent, "Open GenBank file", "Reading the GenBank file", path.name,
                "Writing its sequences to a FASTA…",
                lambda progress, cancel: genbank.genome_fasta(
                    path, progress=progress, cancel=cancel))
        else:
            fasta = genbank.genome_fasta(path)
        return fasta, [{"path": str(path), "name": path.name, "settings": {}}]
    if path.name.lower().endswith((".gz", ".bgz")) and sf.is_plain_gzip(path):
        return _from_gzip(path, parent), []
    return path, []


def _current(src: Path, dst: Path) -> bool:
    from genomebrowser.backends import seq_files as sf

    return sf.copy_is_current(src, dst) and dst.stat().st_size > 0


def _from_gzip(path: Path, parent: QWidget | None) -> Path:
    from genomebrowser.backends import genome_tracks as gt
    from genomebrowser.backends import seq_files as sf

    bgz, plain = sf.bgzip_copy_path(path), sf.plain_copy_path(path)
    for ready in (bgz, plain):
        if _current(path, ready):
            return ready
    if QApplication.instance() is None:
        return sf.make_bgzip_copy(path)
    box = QMessageBox(parent)
    box.setWindowTitle("Open genome")
    box.setText(f"{path.name} is compressed with gzip")
    box.setInformativeText(
        "A gzip file cannot be read by position, so GenomeBrowser needs a copy it can "
        f"read quickly.\n\nA bgzip copy ({bgz.name}) is about as small as the file "
        f"and is read by samtools and other genome browsers too. An uncompressed copy "
        f"({plain.name}) is larger but reads fastest. The original file is not changed.")
    make_bgz = box.addButton("Make a bgzip copy", QMessageBox.ButtonRole.AcceptRole)
    make_plain = box.addButton("Make an uncompressed copy", QMessageBox.ButtonRole.ActionRole)
    box.addButton(QMessageBox.StandardButton.Cancel)
    box.setDefaultButton(make_bgz)
    box.exec()
    got = box.clickedButton()
    if got is make_bgz:
        return run_with_progress(parent, "Open genome", "Making a bgzip copy", bgz.name,
                                 "Compressing…",
                                 lambda progress, cancel: sf.make_bgzip_copy(
                                     path, bgz, progress=progress, cancel=cancel))
    if got is make_plain:
        return run_with_progress(parent, "Open genome", "Making an uncompressed copy",
                                 plain.name, "Decompressing…",
                                 lambda progress, cancel: sf.make_plain_copy(
                                     path, plain, progress=progress, cancel=cancel))
    raise gt.IndexCancelled("Cancelled.")


def run_with_progress(parent: QWidget | None, title: str, heading: str, file_name: str,
                      status: str, work):
    """``work(progress(done, total), cancel())`` on a thread behind a progress window;
    its result, or its error raised again here. Cancel raises IndexCancelled."""
    from genomebrowser.backends import genome_tracks as gt

    if QApplication.instance() is None:
        return work(None, None)
    from genomebrowser.widgets.dialogs import ProgressDialog

    dlg = ProgressDialog(parent, title, heading)
    dlg.set_file(file_name)
    dlg.set_status(status)

    class _Job(QThread):
        tick = Signal(int)

        def __init__(self) -> None:
            super().__init__()
            self.result = None
            self.error: BaseException | None = None

        def run(self) -> None:
            def progress(done, total) -> None:
                if total:
                    self.tick.emit(int(done * 1000 / max(1, total)))

            try:
                self.result = work(progress, lambda: dlg._canceled)
            except BaseException as exc:   # noqa: BLE001 - handed back to the caller
                self.error = exc

    job = _Job()
    loop = QEventLoop()

    def on_tick(value: int) -> None:
        try:
            dlg.set_fraction(value / 1000)
        except RuntimeError:
            pass

    job.tick.connect(on_tick)
    job.finished.connect(loop.quit)
    dlg.show()
    QApplication.processEvents()
    job.start()
    loop.exec()
    job.wait()
    dlg.close()
    if dlg._canceled:
        raise gt.IndexCancelled("Cancelled.")
    err = job.error
    if err is not None:
        if isinstance(err, RuntimeError) and str(err) == "Cancelled.":
            raise gt.IndexCancelled("Cancelled.")
        if isinstance(err, (gt.TrackError, OSError)):
            raise err
        raise gt.TrackError(str(err)) from err
    return job.result
