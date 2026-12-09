"""GFF3 / GTF / BED files compressed with bgzip and indexed with tabix
(``genes.gff3.gz`` + ``genes.gff3.gz.tbi`` or ``.csi``).

``TabixAnnotationTrack`` reads one sequence at a time, when it is first shown,
through the index, instead of parsing the whole file when the track is added. Gene
models fold exactly as in a GFF track (a gene's parts all lie on one sequence).
pysam reads the index; without pysam (Windows) the file is read whole as before.
"""

from __future__ import annotations

import threading
from pathlib import Path

from genomebrowser.backends.bigbed import _LazyAnnotation
from genomebrowser.backends.genome_tracks import Track, TrackError

TABIX_TEXT_SUFFIXES = (".gff.gz", ".gff3.gz", ".gtf.gz", ".bed.gz")


def tabix_index(path: Path) -> Path | None:
    """The .tbi / .csi index beside ``path`` (None when there is none)."""
    path = Path(path)
    for end in (".tbi", ".csi"):
        p = path.with_name(path.name + end)
        if p.is_file():
            return p
    return None


def can_read_by_region(path: Path) -> bool:
    """A bgzipped GFF / GTF / BED with its tabix index, and pysam to read it."""
    if not Path(path).name.lower().endswith(TABIX_TEXT_SUFFIXES):
        return False
    if tabix_index(path) is None:
        return False
    from genomebrowser.backends.genome_tracks import pysam_available

    return pysam_available()


class TabixAnnotationTrack(_LazyAnnotation):
    format = "annotation"

    def __init__(self, path: Path, name: str | None = None, *, progress=None,
                 cancel=None) -> None:
        import pysam

        Track.__init__(self, path, name)
        index = tabix_index(self.path)
        try:
            self._tbx = pysam.TabixFile(str(self.path), index=str(index) if index else None)
            names = list(self._tbx.contigs)
        except (OSError, ValueError) as exc:
            raise TrackError(f"Cannot read {self.path.name}: {exc}") from exc
        if not names:
            raise TrackError(f"No features found in {self.path.name}.")
        self._lock = threading.Lock()
        self._bed = self.path.name.lower().endswith(".bed.gz")
        self._seen: dict = {}
        self._setup(names)
        if progress is not None:
            progress("Done", 1.0)

    def _lines(self, chrom: str) -> list[str]:
        with self._lock:
            return list(self._tbx.fetch(chrom))

    def _features(self, chrom: str) -> list:
        from genomebrowser.backends.feature_rows import bed_row_features, gff_line_feature

        out = []
        if self._bed:
            for line in self._lines(chrom):
                if line.startswith(("#", "track", "browser")):
                    continue
                out += bed_row_features(line.rstrip("\r\n").split("\t"), self._seen)
            return out
        for line in self._lines(chrom):
            f = gff_line_feature(line)
            if f is not None:
                out.append(f)
        return out
