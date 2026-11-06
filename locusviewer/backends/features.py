"""Annotation features on a reference, their display rows, and typed positions."""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass

FEATURE_TYPE_COLORS: dict[str, str] = {
    "LTR": "#c0392b",
    "TIR": "#8e44ad",
    # Magenta — distinct from domain/Pfam blue (#2980b9).
    "PBS": "#c2185b",
    "PPT": "#e67e22",
    "ORF": "#27ae60",
    # Deep blue (matches TEtrimmer / TEAid TSD arrows).
    "TSD": "#0000FF",
    "tandem repeat": "#000000",
    "domain": "#2980b9",
    "others": "#7f8c8d",
    # Legacy labels from older annotations
    "Domain": "#2980b9",
    "Other": "#7f8c8d",
}


@dataclass
class SequenceFeature:
    """1-based inclusive interval on the sequence."""

    start: int
    end: int
    name: str
    feature_type: str = "others"
    color: str = ""
    strand: str = "+"
    track: int = 0
    # GFF3 Parent attribute (e.g. exon → gene ID). Empty when top-level.
    parent: str = ""
    # Where the feature came from (import filename, or repeatviewer_internal).
    source: str = ""
    # BLAST percent identity (0 = unset / legacy). Used for Online BLAST coloring.
    pident: float = 0.0
    # Normalized subject accession for multi-HSP grouping (Online BLAST).
    subject_id: str = ""
    # Query coverage as a fraction 0–1 (Transfer annotation; 0 = unset).
    coverage: float = 0.0
    # 1-based inclusive coords on the Transfer source sequence (0 = unset).
    source_start: int = 0
    source_end: int = 0

    def __post_init__(self) -> None:
        self.start = int(self.start)
        self.end = int(self.end)
        if self.start > self.end:
            self.start, self.end = self.end, self.start
        if not self.color:
            self.color = FEATURE_TYPE_COLORS.get(
                self.feature_type,
                FEATURE_TYPE_COLORS["others"],
            )
        self.strand = self._normalize_strand(self.strand)
        self.track = max(0, int(self.track))
        self.parent = str(self.parent or "").strip()
        self.source = str(self.source or "").strip()
        try:
            self.pident = float(self.pident or 0.0)
        except (TypeError, ValueError):
            self.pident = 0.0
        self.subject_id = str(self.subject_id or "").strip()
        try:
            cov = float(self.coverage or 0.0)
        except (TypeError, ValueError):
            cov = 0.0
        # Accept legacy percent values (>1) and store as a 0–1 fraction.
        if cov > 1.0:
            cov = cov / 100.0
        self.coverage = max(0.0, min(1.0, cov))
        try:
            self.source_start = max(0, int(self.source_start or 0))
        except (TypeError, ValueError):
            self.source_start = 0
        try:
            self.source_end = max(0, int(self.source_end or 0))
        except (TypeError, ValueError):
            self.source_end = 0
        if (
            self.source_start > 0
            and self.source_end > 0
            and self.source_start > self.source_end
        ):
            self.source_start, self.source_end = self.source_end, self.source_start

    @staticmethod
    def _normalize_strand(strand: str) -> str:
        s = str(strand).strip().lower()
        if s in {"-", "minus", "reverse", "rev", "c"}:
            return "-"
        return "+"

    def is_forward(self) -> bool:
        return self.strand != "-"

    def gff_id(self) -> str:
        """Stable GFF3 ID used for Parent links (Name/ID in our exports)."""
        return str(self.name or "").strip()

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict) -> SequenceFeature:
        try:
            pident = float(data.get("pident", 0.0) or 0.0)
        except (TypeError, ValueError):
            pident = 0.0
        try:
            coverage = float(data.get("coverage", 0.0) or 0.0)
        except (TypeError, ValueError):
            coverage = 0.0
        try:
            source_start = int(data.get("source_start", 0) or 0)
        except (TypeError, ValueError):
            source_start = 0
        try:
            source_end = int(data.get("source_end", 0) or 0)
        except (TypeError, ValueError):
            source_end = 0
        return cls(
            start=int(data.get("start", 1)),
            end=int(data.get("end", 1)),
            name=str(data.get("name", "")),
            feature_type=str(data.get("feature_type", "others")),
            color=str(data.get("color", "")),
            strand=str(data.get("strand", "+")),
            track=int(data.get("track", 0)),
            parent=str(data.get("parent", "") or ""),
            source=str(data.get("source", "") or ""),
            pident=pident,
            subject_id=str(data.get("subject_id", "") or ""),
            coverage=coverage,
            source_start=source_start,
            source_end=source_end,
        )


def feature_display_pack_key(
    feat: SequenceFeature,
    *,
    split_by_source: bool,
) -> tuple[str, int]:
    """Layout key for annotation rows: ``(source, track)`` or track-only."""
    source = str(feat.source or "") if split_by_source else ""
    return (source, int(feat.track))


def ordered_feature_pack_keys(
    features: list[SequenceFeature],
    *,
    split_by_source: bool,
) -> list[tuple[str, int]]:
    """Empty/legacy source first, then sources alphabetically; tracks ascending."""
    keys = {
        feature_display_pack_key(feat, split_by_source=split_by_source)
        for feat in features
    }
    return sorted(keys, key=lambda item: (0 if item[0] == "" else 1, item[0].lower(), item[1]))


def _pack_feature_row_group(features: list[SequenceFeature]) -> tuple[list[int], int]:
    """Assign stacked rows for one pack band, packing overlaps vertically."""
    if not features:
        return [], 0
    row_for_index = [0] * len(features)
    row_ends: list[int] = []
    for idx, feat in sorted(enumerate(features), key=lambda item: item[1].start):
        for row, last_end in enumerate(row_ends):
            if feat.start > last_end:
                row_ends[row] = feat.end
                row_for_index[idx] = row
                break
        else:
            row_for_index[idx] = len(row_ends)
            row_ends.append(feat.end)
    return row_for_index, max(0, len(row_ends))


def _pack_feature_display_rows_internal(
    features: list[SequenceFeature],
    *,
    split_by_source: bool = True,
) -> tuple[list[int], int]:
    """Assign display rows by ``(source, track)`` or ``track``, stacking bands."""
    if not features:
        return [], 0
    keys = ordered_feature_pack_keys(features, split_by_source=split_by_source)
    row_for_index = [0] * len(features)
    row_offset = 0
    for key in keys:
        indices = [
            idx
            for idx, feat in enumerate(features)
            if feature_display_pack_key(feat, split_by_source=split_by_source) == key
        ]
        group = [features[idx] for idx in indices]
        group_rows, group_count = _pack_feature_row_group(group)
        for local_idx, global_idx in enumerate(indices):
            row_for_index[global_idx] = group_rows[local_idx] + row_offset
        row_offset += group_count
    return row_for_index, row_offset


def pack_feature_display_rows(
    features: list[SequenceFeature],
    *,
    split_by_source: bool = True,
) -> tuple[list[int], int]:
    """Assign display rows."""
    if not features:
        return [], 0
    return _pack_feature_display_rows_internal(features, split_by_source=split_by_source)


_POSITION = re.compile(
    r"^\s*(?:(?P<name>[^\s:]+)\s*:\s*)?(?P<start>[\d,_ ]*\d)\s*(?:(?:-|\.\.|–|to)\s*(?P<end>[\d,_ ]*\d))?\s*$",
    re.IGNORECASE,
)


def parse_position(text: str) -> tuple[str | None, int, int] | None:
    """Read a typed position for Go To Position: "114590001", "114,590,001",
    "1000-2000", "1,000..2,000", "scaffold_5:1000-2000". Returns (name, start,
    end) with start <= end, or None if the text is not a position."""
    match = _POSITION.match(text or "")
    if not match:
        return None

    def number(raw: str) -> int:
        return int(re.sub(r"[,_ ]", "", raw))

    start = number(match.group("start"))
    end = number(match.group("end")) if match.group("end") else start
    if start < 1 or end < 1:
        return None
    if end < start:
        start, end = end, start
    return match.group("name"), start, end

