"""Tools that look at a region of the genome: the dot plot and its relatives.

One place knows how to ask the genome view "which region, and what are its bases?"
(``view_region``, ``region_sequence``) and puts the commands in the Tools menu
(``add_tool_actions``). Each tool's window is in a module of its own.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

from genomebrowser.backends import genome_tracks as gt


def view_region(panel) -> tuple[str, int, int] | None:
    """(sequence name, start, end) of the selected region, or of what the genome
    view shows when nothing is selected. None with no sequence open."""
    canvas = getattr(panel, "canvas", None)
    m = getattr(canvas, "model", None)
    if m is None:
        return None
    sel = getattr(canvas, "region_sel", None)
    if sel:
        a, b = int(sel[0]), int(sel[1])
    else:
        span = canvas.visible_span()
        if span is None:
            return None
        a, b = int(span[0]), int(span[1])
    a, b = max(0, a), min(int(m.length), b)
    return (str(m.ref_id), a, b) if b > a else None


def region_sequence(panel, start: int, end: int) -> str:
    """The bases [start, end) of the sequence in view, upper case: from memory when
    the sequence is loaded, else read from the FASTA by its index. "" if neither."""
    canvas = getattr(panel, "canvas", None)
    m = getattr(canvas, "model", None)
    if m is None or end <= start:
        return ""
    ref = getattr(m, "reference", "") or ""
    if ref:
        return ref[start:end].upper()
    fai = getattr(panel, "_fai", None) or {}
    entry = fai.get(m.ref_id)
    fasta = panel._reference_fasta() if hasattr(panel, "_reference_fasta") else None
    if entry is None or fasta is None:
        return ""
    try:
        return gt.fetch_sequence(fasta, entry, start, end)
    except OSError:
        return ""


def _go_to_base(panel, bp: int) -> None:
    canvas = panel.canvas
    canvas.show_base(int(bp), mark=True)
    canvas.viewport().update()


def open_dot_plot(window) -> None:
    """Tools > Dot plot of the view…: one window per genome window, reused."""
    from genomebrowser.widgets.dotplot_view import MAX_REGION, DotPlotDialog

    panel = window.panel
    if panel is None:
        return

    def source():
        region = view_region(window.panel)
        if region is None:
            return None
        name, a, b = region
        seq = region_sequence(window.panel, a, b) if b - a <= MAX_REGION else ""
        return name, a, b, seq

    def zoom(a: int, b: int) -> None:
        canvas = window.panel.canvas
        canvas.show_range(a, b)
        canvas.viewport().update()

    dlg = getattr(window, "_dot_plot", None)
    if dlg is None:
        dlg = window._dot_plot = DotPlotDialog(
            source, lambda bp: _go_to_base(window.panel, bp), window, zoom=zoom)
    canvas = panel.canvas
    if getattr(dlg, "_followed", None) is not canvas:   # the plot follows this view
        canvas.viewChanged.connect(dlg.view_moved)
        canvas.regionSelectionChanged.connect(dlg.view_moved)
        dlg._followed = canvas
    dlg.show()
    dlg.raise_()
    dlg.plot_view()


def open_tandem(window) -> None:
    """Tools > Tandem repeat in the view…: monomers, identity, higher-order units."""
    from genomebrowser.backends.tandem import MAX_REGION
    from genomebrowser.widgets.tandem_view import TandemDialog

    if window.panel is None:
        return

    def source():
        region = view_region(window.panel)
        if region is None:
            return None
        name, a, b = region
        seq = region_sequence(window.panel, a, b) if b - a <= MAX_REGION else ""
        return name, a, b, seq

    def go(a: int, b: int) -> None:
        canvas = window.panel.canvas
        canvas.set_region_selection(a, b)
        canvas.show_base((a + b) // 2)
        canvas.viewport().update()

    dlg = getattr(window, "_tandem", None)
    if dlg is None:
        dlg = window._tandem = TandemDialog(source, go, window)
    dlg.show()
    dlg.raise_()
    dlg.analyse_view()


def open_overview(window) -> None:
    """Tools > Genome overview…: the main sequences to scale, shaded by tracks."""
    from genomebrowser.widgets.overview_view import OverviewDialog

    if window.panel is None:
        return

    def tracks():
        out = []
        for t in window.panel._density_tracks():
            color = t.settings.get("color") if t.kind == gt.KIND_SIGNAL else None
            out.append((id(t), t.name, color))
        return out

    def density(key, name: str, length: int, bins: int):
        panel = window.panel
        t = next((x for x in panel._density_tracks() if id(x) == key), None)
        if t is None:
            return None
        try:
            return panel._density_row(t, name, length, bins)
        except (OSError, ValueError):
            return None

    def go(name: str, bp: int) -> None:
        panel = window.panel
        if panel._nav_select_chrom(name):
            panel._show_view()
            _go_to_base(panel, bp)
            dlg.canvas.view = view_region(panel)
            dlg.canvas.update()

    dlg = getattr(window, "_overview", None)
    if dlg is None:
        dlg = window._overview = OverviewDialog(
            lambda: window.panel._nav_chroms(), tracks, density,
            lambda: _visible(window.panel), go, window)
    dlg.show()
    dlg.raise_()
    dlg.reload()


def _visible(panel) -> tuple[str, int, int] | None:
    """What the genome view shows (the selection is not asked for here)."""
    canvas = getattr(panel, "canvas", None)
    m = getattr(canvas, "model", None)
    span = canvas.visible_span() if m is not None else None
    if m is None or span is None:
        return None
    return str(m.ref_id), int(span[0]), int(min(span[1], m.length))


def open_region_stats(window) -> None:
    """Tools > Statistics of the view…: bases, annotation cover, methylation."""
    from genomebrowser.backends.region_stats import MAX_SEQUENCE
    from genomebrowser.widgets.region_stats_view import RegionStatsDialog, region_rows

    if window.panel is None:
        return

    def source():
        panel = window.panel
        region = view_region(panel)
        if region is None:
            return None
        _name, a, b = region
        seq = region_sequence(panel, a, b) if b - a <= MAX_SEQUENCE else None
        return region_rows(panel, region, seq)

    dlg = getattr(window, "_region_stats", None)
    if dlg is None:
        dlg = window._region_stats = RegionStatsDialog(source, window)
    dlg.show()
    dlg.raise_()
    dlg.update_from_view()


def export_plain_features(window) -> None:
    """Tools > Export curated features…: the edited repeat / satellite / TE track as
    a file of plain features again (one line each), as it is on disk now."""
    from pathlib import Path

    from PySide6.QtWidgets import QFileDialog, QMessageBox

    from genomebrowser.backends import feature_curation as fc

    panel = window.panel
    tracks = [t for t in getattr(panel.canvas, "tracks", [])
              if getattr(t, "editable", False) and fc.is_wrapped(t.path)] if panel else []
    if not tracks:
        QMessageBox.information(
            window, "Export curated features",
            "No repeat or feature annotation is open for editing.\n\nOpen one with "
            "Curate > Edit, then export it from here. Gene models are saved as they "
            "are and need no export.")
        return
    t = tracks[0]
    doc = getattr(t, "doc", None)
    if doc is not None and getattr(doc, "unsaved", 0):
        doc.save()                                  # what is exported is what is shown
    start = str(Path(t.path).with_name(
        Path(t.path).name.replace(".curated.gff3", ".curated.plain.gff3")))
    path, _ = QFileDialog.getSaveFileName(window, "Export curated features", start,
                                          "GFF3 (*.gff3 *.gff);;All files (*)")
    if not path:
        return
    try:
        n = fc.unwrap_features(t.path, Path(path))
    except OSError as exc:
        QMessageBox.warning(window, "Export curated features",
                            f"Could not write {path}:\n{exc}")
        return
    QMessageBox.information(window, "Export curated features",
                            f"{n:,} features written to {Path(path).name}.")


def batch_export(panel, regions, folder, suffix: str = ".png", *, settle: float = 0.6,
                 margin: float = 0.0, progress=None) -> tuple[list, list[str]]:
    """A figure of the genome view for each region: (files written, regions left
    out and why). ``margin``: this share of the region's length is shown on each
    side. ``settle``: seconds given to the tracks to load after each move (reads
    load in the background). ``progress(done, total)`` returns False to stop. The
    view is put back where it was."""
    import time
    from pathlib import Path

    from PySide6.QtWidgets import QApplication

    from genomebrowser.backends.region_list import file_stem

    canvas = panel.canvas
    m = canvas.model
    # the view as it is: sequence, zoom and scroll position, to put it back exactly
    home = (str(m.ref_id), float(canvas.ppb), canvas._hpx()) if m is not None else None
    names = {n: length for n, length in panel._nav_chroms()}
    written, skipped = [], []
    used: set[str] = set()
    for k, (chrom, a, b, name) in enumerate(regions):
        if progress is not None and progress(k, len(regions)) is False:
            break
        if chrom not in names:
            skipped.append(f"{chrom}:{a + 1}-{b}: no such sequence")
            continue
        pad = int((b - a) * max(0.0, margin))
        lo, hi = max(0, a - pad), min(names[chrom] or b + pad, b + pad)
        if hi <= lo or not panel._nav_select_chrom(chrom):
            skipped.append(f"{chrom}:{a + 1}-{b}: outside the sequence")
            continue
        panel._show_view()
        canvas.show_range(lo, hi)
        until = time.monotonic() + max(0.0, settle)
        while True:
            QApplication.processEvents()
            if time.monotonic() >= until:
                break
            time.sleep(0.02)
        stem = file_stem(chrom, a, b, name)
        n = 2
        while stem in used:
            stem = f"{file_stem(chrom, a, b, name)}_{n}"
            n += 1
        used.add(stem)
        try:
            written.append(canvas.save_image(Path(folder) / (stem + suffix)))
        except OSError as exc:
            skipped.append(f"{chrom}:{a + 1}-{b}: {exc}")
    if progress is not None:
        progress(len(regions), len(regions))
    if home is not None and panel._nav_select_chrom(home[0]):
        canvas.ppb = home[1]
        canvas._update_scrollbars()
        canvas._set_hpx(home[2])
        canvas.viewport().update()
    return written, skipped


def export_region_figures(window) -> None:
    """Tools > Figures for a list of regions…: one image file per line of a BED."""
    from pathlib import Path

    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QFileDialog, QInputDialog, QMessageBox, QProgressDialog

    from genomebrowser.backends.region_list import read_regions

    panel = window.panel
    if panel is None or getattr(panel.canvas, "model", None) is None:
        return
    start = str(panel._path.parent) if getattr(panel, "_path", None) else ""
    bed, _ = QFileDialog.getOpenFileName(
        window, "Regions to draw", start,
        "Regions (*.bed *.txt *.tsv);;All files (*)")
    if not bed:
        return
    try:
        regions, problems = read_regions(Path(bed))
    except OSError as exc:
        QMessageBox.warning(window, "Figures for regions", f"Could not read {bed}:\n{exc}")
        return
    if not regions:
        QMessageBox.information(window, "Figures for regions",
                                "No region was found in that file. Use BED lines "
                                "(sequence, start, end, name) or lines like "
                                "chr1:1,001-2,000.")
        return
    kind, ok = QInputDialog.getItem(window, "Figures for regions", "Save each figure as",
                                    ["PNG image", "PDF (vector)", "SVG (vector)"], 0, False)
    if not ok:
        return
    suffix = {"PNG": ".png", "PDF": ".pdf", "SVG": ".svg"}[kind.split()[0]]
    folder = QFileDialog.getExistingDirectory(window, "Folder for the figures",
                                              str(Path(bed).parent))
    if not folder:
        return
    bar = QProgressDialog("Drawing the regions…", "Stop", 0, len(regions), window)
    bar.setWindowModality(Qt.WindowModality.WindowModal)
    bar.setMinimumDuration(0)

    def on_progress(done: int, total: int) -> bool:
        bar.setValue(done)
        return not bar.wasCanceled()

    written, skipped = batch_export(panel, regions, folder, suffix, progress=on_progress)
    bar.close()
    text = f"{len(written):,} figures written to {Path(folder).name}."
    left = skipped + problems
    if left:
        text += f"\n\n{len(left):,} left out:\n" + "\n".join(left[:12])
        if len(left) > 12:
            text += f"\nand {len(left) - 12} more"
    QMessageBox.information(window, "Figures for regions", text)


def add_tool_actions(window, menu) -> None:
    """The region tools, after what the Tools menu already has."""
    menu.addSeparator()
    act = menu.addAction("Dot plot of the view…", lambda: open_dot_plot(window))
    act.setToolTip("The selected region (or the view) against itself: tandem repeats "
                   "are ladders of diagonals, inverted repeats run the other way")
    act = menu.addAction("Tandem repeat in the view…", lambda: open_tandem(window))
    act.setToolTip("The monomers of a satellite array, how alike they are, and its "
                   "higher-order repeat")
    act = menu.addAction("Statistics of the view…", lambda: open_region_stats(window))
    act.setToolTip("GC content, what each annotation covers and how methylated the "
                   "selected region (or the view) is")
    act = menu.addAction("Genome overview…", lambda: open_overview(window))
    act.setToolTip("Every main sequence to scale, shaded by the tracks you choose; "
                   "click a place to go there")
    act = menu.addAction("Figures for a list of regions…",
                         lambda: export_region_figures(window))
    act.setToolTip("Draw the view for every region of a BED file and save each as "
                   "PNG, PDF or SVG")
    menu.addSeparator()
    act = menu.addAction("Export curated features…", lambda: export_plain_features(window))
    act.setToolTip("Save an edited repeat, satellite or TE annotation as plain "
                   "features, one line each")
