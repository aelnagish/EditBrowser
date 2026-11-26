"""Peak files from ChIP-seq, ATAC-seq and CUT&RUN peak callers (MACS2/3, SEACR,
Genrich, HMMRATAC, ENCODE pipelines).

Read: ENCODE narrowPeak (BED6 + signalValue, pValue, qValue, summit offset),
broadPeak (BED6 + signalValue, pValue, qValue), gappedPeak (BED12 + signalValue,
pValue, qValue) and a plain BED whose file name says it holds peaks or summits
(``sample_peaks.bed``, ``sample_summits.bed``, ``x.peaks.bed.gz``). Any of them may
be gzipped.

Each peak is a ``TrackItem`` of type ``peak``: ``score`` is the BED score, and the
hover card lists Signal, p-value and q-value (both -log10, as the callers write
them) and the summit. ``info["_shade"]`` (0..1) is the peak's strength against the
rest of the file (see ``PeakTrack.shade_by``), used to draw weak peaks lighter;
``info["_summit"]`` is the summit position (0-based) when the file gives one.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from genomebrowser.backends.genome_tracks import (
    KIND_ANNOTATION,
    AnnotationTrack,
    ChromIndex,
    Track,
    TrackError,
    TrackItem,
    _open_text,
)

PEAK_KIND = "peak"
PEAK_SUFFIXES = (".narrowpeak", ".broadpeak", ".gappedpeak",
                 ".narrowpeak.gz", ".broadpeak.gz", ".gappedpeak.gz")
#: a BED whose name holds one of these words opens as peaks (MACS2 ``_summits.bed``,
#: ``_peaks.bed``; SEACR ``.peaks.stringent.bed``)
_PEAK_WORDS = ("peak", "summit")
_BED_SUFFIXES = (".bed", ".bed.gz")

#: what weak and strong peaks are told apart by (track setting ``shade_by``)
SHADE_CHOICES = (("signal", "Signal"), ("score", "Score"), ("q", "q-value"),
                 ("p", "p-value"), ("none", "Nothing (all the same)"))
DEFAULT_SHADE = "auto"     # signal when the file has it, else the score


def is_peak_file(path: Path) -> bool:
    """A peak file by its name: narrowPeak / broadPeak / gappedPeak, or a BED named
    after peaks or summits."""
    name = Path(path).name.lower()
    if name.endswith(PEAK_SUFFIXES):
        return True
    if name.endswith(_BED_SUFFIXES):
        stem = name[:-7] if name.endswith(".bed.gz") else name[:-4]
        return any(w in stem for w in _PEAK_WORDS)
    return False


def peak_format(path: Path) -> str:
    """'narrowPeak' / 'broadPeak' / 'gappedPeak' / 'BED'."""
    name = Path(path).name.lower().removesuffix(".gz")
    for fmt in ("narrowPeak", "broadPeak", "gappedPeak"):
        if name.endswith("." + fmt.lower()):
            return fmt
    return "BED"


def _num(text: str) -> float | None:
    """A number column; -1 (the formats' "not given") and text give None."""
    try:
        v = float(text)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(v) or v == -1:
        return None
    return v


def _fmt(v: float) -> str:
    if abs(v) >= 1000 or v == int(v):
        return f"{v:,.0f}" if abs(v) >= 1000 else f"{v:g}"
    return f"{v:.3g}" if abs(v) < 1 else f"{v:.2f}"


def parse_peak_line(fields: list[str], fmt: str) -> tuple[str, TrackItem] | None:
    """(chrom, item) of one line, or None for a header / broken line."""
    if len(fields) < 3:
        return None
    try:
        start, end = int(fields[1]), int(fields[2])
    except ValueError:
        return None
    if end <= start:
        return None
    name = fields[3] if len(fields) > 3 and fields[3] not in (".", "") else ""
    score = _num(fields[4]) if len(fields) > 4 else None
    strand = fields[5] if len(fields) > 5 and fields[5] in ("+", "-") else "."
    signal = p = q = None
    summit = None
    blocks: list[tuple[int, int, int]] = []
    if fmt == "gappedPeak" and len(fields) >= 15:
        try:
            n = int(fields[9])
            sizes = [int(x) for x in fields[10].strip(",").split(",")[:n]]
            offs = [int(x) for x in fields[11].strip(",").split(",")[:n]]
            blocks = [(start + o, start + o + s, 0) for s, o in zip(sizes, offs) if s > 0]
        except ValueError:
            blocks = []
        signal, p, q = _num(fields[12]), _num(fields[13]), _num(fields[14])
    elif fmt in ("narrowPeak", "broadPeak") or (fmt == "BED" and len(fields) >= 9):
        if len(fields) > 6:
            signal = _num(fields[6])
        if len(fields) > 7:
            p = _num(fields[7])
        if len(fields) > 8:
            q = _num(fields[8])
        if fmt != "broadPeak" and len(fields) > 9:
            off = _num(fields[9])
            if off is not None and 0 <= off < end - start:
                summit = start + int(off)
    if fmt == "BED" and end - start == 1 and summit is None:
        summit = start                       # a summits.bed: each line is one base
    info: dict = {}
    if signal is not None:
        info["Signal"] = _fmt(signal)
    if p is not None:
        info["p-value (-log10)"] = _fmt(p)
    if q is not None:
        info["q-value (-log10)"] = _fmt(q)
    if summit is not None:
        info["Summit"] = f"{summit + 1:,}"
        info["_summit"] = summit
    info["_signal"], info["_p"], info["_q"] = signal, p, q
    it = TrackItem(start, end, strand, name, PEAK_KIND, score=score, info=info,
                   blocks=blocks if len(blocks) > 1 else [])
    return fields[0], it


class PeakTrack(AnnotationTrack):
    """A peak file (see the module docstring). Drawn by the annotation painter:
    each peak a box, lighter when weak, with a mark at its summit."""

    kind = KIND_ANNOTATION
    format = "peaks"

    def __init__(self, path: Path, name: str | None = None) -> None:
        Track.__init__(self, path, name)
        self.peak_format = peak_format(self.path)
        by_chrom: dict[str, list[TrackItem]] = {}
        try:
            with _open_text(self.path) as fh:
                for line in fh:
                    if not line.strip() or line.startswith(("#", "track", "browser")):
                        continue
                    got = parse_peak_line(line.rstrip("\n").split("\t") if "\t" in line
                                          else line.split(), self.peak_format)
                    if got is not None:
                        by_chrom.setdefault(got[0], []).append(got[1])
        except (OSError, EOFError) as exc:
            raise TrackError(f"Cannot read {self.path.name}: {exc}") from exc
        if not by_chrom:
            raise TrackError(f"No peaks found in {self.path.name}.")
        for v in by_chrom.values():
            v.sort(key=lambda it: (it.start, it.end))
        self.kind_counts = {PEAK_KIND: sum(len(v) for v in by_chrom.values())}
        self._chroms = {c: ChromIndex(v) for c, v in by_chrom.items()}
        self._gene_rows: dict = {}
        self._gene_base: dict[str, int] = {}
        self._shaded = None
        self.shade()

    # strength of each peak, for drawing weak ones lighter

    def has(self, what: str) -> bool:
        """Whether any peak gives ``what`` ('signal', 'score', 'q', 'p')."""
        key = {"signal": "_signal", "q": "_q", "p": "_p"}.get(what)
        for ix in self._chroms.values():
            for it in ix.items:
                v = it.score if key is None else it.info.get(key)
                if v is not None:
                    return True
        return False

    def shade_by(self) -> str:
        """The value peaks are shaded by: the setting, or for 'auto' the signal when
        the file has one, else the score (a constant score shades nothing)."""
        want = str(self.settings.get("shade_by", DEFAULT_SHADE))
        if want != "auto":
            return want
        return "signal" if self.has("signal") else "score"

    def shade(self) -> None:
        """Set each peak's ``_shade`` (0..1): its value over the file's 95th
        percentile, so a few huge peaks do not leave all others pale. 1 everywhere
        when shading is off or the value is missing or the same for every peak."""
        by = self.shade_by()
        if self._shaded == by:
            return
        self._shaded = by
        key = {"signal": "_signal", "q": "_q", "p": "_p"}.get(by)
        items = [it for ix in self._chroms.values() for it in ix.items]
        vals = np.array([np.nan if v is None else float(v) for v in
                         ((it.score if key is None else it.info.get(key)) for it in items)]
                        if by != "none" else [np.nan] * len(items), dtype=np.float64)
        finite = vals[np.isfinite(vals)]
        lo = float(finite.min()) if finite.size else 0.0
        hi = float(np.percentile(finite, 95)) if finite.size else 0.0
        if not finite.size or hi <= lo:
            for it in items:
                it.info["_shade"] = 1.0
            return
        f = np.clip((np.nan_to_num(vals, nan=hi) - lo) / (hi - lo), 0.0, 1.0)
        for it, s in zip(items, f.tolist()):
            it.info["_shade"] = float(s)
