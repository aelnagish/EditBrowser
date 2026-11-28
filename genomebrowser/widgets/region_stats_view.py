"""Tools > Statistics of the view: a small table of numbers for the selected region
(or what the genome view shows), with Copy.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QFont, QGuiApplication
from PySide6.QtWidgets import (
    QHeaderView,
    QTableWidget,
    QTableWidgetItem,
    QWidget,
)

from genomebrowser.backends import genome_tracks as gt
from genomebrowser.backends import region_stats as rs


def _pct(value: float | None, digits: int = 1) -> str:
    return "–" if value is None else f"{value:.{digits}f} %"


def region_rows(panel, region: tuple[str, int, int], sequence: str | None) -> list[tuple[str, str]]:
    """The table: (what, value) pairs; a pair with an empty value is a heading.
    ``sequence`` None: the region is too long for its bases to be counted."""
    name, start, end = region
    span = end - start
    rows: list[tuple[str, str]] = [("Region", f"{name}:{start + 1:,}-{end:,}"),
                                   ("Length", f"{span:,} bp")]
    rows.append(("Bases", ""))
    if sequence is None:
        rows.append(("not counted", f"the region is longer than {rs.MAX_SEQUENCE:,} bp"))
    elif not sequence:
        rows.append(("not counted", "the bases of this region are not available"))
    else:
        comp = rs.composition(sequence)
        rows += [("GC", _pct(comp.gc_percent, 2)),
                 ("A / C / G / T", f"{comp.a:,} / {comp.c:,} / {comp.g:,} / {comp.t:,}"),
                 ("N", f"{comp.n:,} ({_pct(comp.n_percent, 2)})"),
                 ("CpG", f"{comp.cpg:,}" + ("" if comp.cpg_obs_exp is None
                                           else f" (observed/expected {comp.cpg_obs_exp:.2f})"))]
    tracks = list(getattr(panel.canvas, "tracks", []))
    for t in tracks:
        if t.kind != gt.KIND_ANNOTATION:
            continue
        cov = rs.annotation_cover(t, name, start, end)
        rows.append((t.name, ""))
        if not cov.features:
            rows.append(("features", "none in this region"))
            continue
        rows.append(("features", f"{cov.features:,}"))
        rows.append(("covered", f"{cov.covered:,} bp ({_pct(100.0 * cov.covered / span)})"))
        if len(cov.by_kind) > 1 or (cov.by_kind and cov.by_kind[0][0] != "feature"):
            for kind, n, bases in cov.by_kind:
                rows.append((f"  {kind}", f"{n:,}, {bases:,} bp ({_pct(100.0 * bases / span)})"))
    seen_files = set()
    for t in tracks:
        if getattr(t, "format", "") != "methylation":
            continue
        # one file, one block of rows: the tracks of a file differ only by context
        key = (id(t._file), t.code)
        if key in seen_files:
            continue
        seen_files.add(key)
        from genomebrowser.backends.methylation import MOD_NAMES

        rows.append((f"{t.path.name} ({MOD_NAMES.get(t.code, t.code)})", ""))
        if t.sampled(start, end):
            rows.append(("not counted", "zoom in to 1 Mb or less for exact values"))
            continue
        got = rs.methylation_rows(t, name, start, end)
        if not got:
            rows.append(("calls", "none in this region"))
        for ctx, sites, pct in got:
            rows.append((ctx, f"{pct:.1f} % methylated ({sites:,} sites)"))
    return rows


def _base():
    from genomebrowser.widgets.dialogs import Dialog

    return Dialog


class RegionStatsDialog(_base()):
    """``source()`` gives (region, rows) for the genome view as it is now. In the
    app's dialog look (widgets/dialogs.py, qian 2026-11-27)."""

    def __init__(self, source, parent: QWidget | None = None) -> None:
        from genomebrowser.widgets import rail_style as rs_

        super().__init__(parent, "Statistics of the view", width=0)
        self.setModal(False)
        self._source = source
        self.rows: list[tuple[str, str]] = []
        self.table = QTableWidget(0, 2, self)
        rs_.flat_table(self.table, row_h=24)
        self.table.setAlternatingRowColors(False)
        self.table.horizontalHeader().setVisible(False)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionMode(QTableWidget.SelectionMode.NoSelection)
        self.table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.table.horizontalHeader().setSectionResizeMode(
            0, QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.body.addWidget(self.table, 1)
        self.note = self.hint("Overlapping features are counted once. Methylation is the "
                              "share of reads modified at the sites of the region.")
        self.refresh = self.button("Update from the view", self.update_from_view, left=True)
        self.copy = self.button("Copy", self.copy_table)
        self.copy.setToolTip("Copy the table as tab-separated text")
        self.button("Close", self.close, default=True)
        self.resize(520, 600)

    def update_from_view(self) -> None:
        self.rows = self._source() or [("No sequence is open.", "")]
        self.table.clearSpans()
        self.table.setRowCount(len(self.rows))
        bold = QFont(self.font())
        bold.setBold(True)
        muted = QColor(self.c["muted"])
        for r, (what, value) in enumerate(self.rows):
            a, b = QTableWidgetItem(what), QTableWidgetItem(value)
            if not value:
                a.setFont(bold)              # a section heading, as in the other windows
                self.table.setSpan(r, 0, 1, 2)
            else:
                a.setForeground(muted)
            self.table.setItem(r, 0, a)
            self.table.setItem(r, 1, b)

    def copy_table(self) -> None:
        QGuiApplication.clipboard().setText(rs.as_tsv(self.rows))
