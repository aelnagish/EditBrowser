"""bigBed files (UCSC bbi format): plain bigBed, bigGenePred and bigNarrowPeak.

``BigBedReader`` reads the records of one region through the file's R-tree, so only
the blocks a sequence needs are read. It shares the B+ tree, R-tree and block code
of ``bigwig_io.BigWigReader`` (bigWig and bigBed are the same container).

Tracks:

- ``BigBedTrack``: BED rows, BED12 rows (exons and thick part) and bigGenePred rows,
  read one sequence at a time when it is first shown. bigGenePred transcripts are
  grouped under their gene (``name2``), so they are drawn and packed like a GFF
  gene track, and the Curate tools can start a GFF3 working copy from them
  (``write_gff3_copy``).
- ``BigPeakTrack``: bigNarrowPeak (and a bigBed with broadPeak columns), read whole,
  drawn like a narrowPeak file (see peaks.py).

No library is needed.
"""

from __future__ import annotations

import re

import struct
import threading
from collections.abc import Mapping
from pathlib import Path

from editbrowser.backends.bigwig_io import BigWigReader
from editbrowser.backends.genome_tracks import (
    AnnotationTrack,
    ChromIndex,
    Track,
    TrackError,
    TrackItem,
    _annotation_items_for_display,
    fold_gene_models,
)
from editbrowser.backends.peaks import PEAK_KIND, PeakTrack, parse_peak_line

BIGBED_MAGIC = 0x8789F2EB
BIGBED_SUFFIXES = (".bb", ".bigbed", ".biggenepred", ".bignarrowpeak")

_BED_FIELDS = ("chrom", "chromStart", "chromEnd", "name", "score", "strand",
               "thickStart", "thickEnd", "itemRgb", "blockCount", "blockSizes",
               "chromStarts")


def is_bigbed(path: Path) -> bool:
    if Path(path).name.lower().endswith(BIGBED_SUFFIXES):
        return True
    try:
        with open(path, "rb") as fh:
            head = fh.read(4)
    except OSError:
        return False
    return len(head) == 4 and struct.unpack("<I", head)[0] == BIGBED_MAGIC


class BigBedReader(BigWigReader):
    """Read-only access to a bigBed (thread-safe). ``source``: anything with
    ``read(offset, size)`` in place of the local file (a web reader, later)."""

    def __init__(self, path: Path, source=None) -> None:
        self.path = Path(path)
        self._source = source
        self._fh = None if source is not None else open(self.path, "rb")
        self._lock = threading.Lock()
        head = self._read(0, 64)
        if len(head) < 64:
            raise ValueError(f"{self.path.name} is not a bigBed file")
        (magic, _ver, n_zoom, ctree_off, self._data_off, self._index_off,
         self.field_count, self.defined_fields, as_off, self._summary_off,
         self._buf_size, _ext) = struct.unpack("<IHHQQQHHQQIQ", head)
        if magic != BIGBED_MAGIC:
            raise ValueError(f"{self.path.name} is not a bigBed file")
        self.zooms = []
        self._chroms: dict[str, tuple[int, int]] = {}
        self._read_bpt(ctree_off)
        self._names = {cid: name for name, (cid, _l) in self._chroms.items()}
        self._blocks: dict = {}
        self._memo = None
        (self.item_count,) = struct.unpack("<Q", self._read(self._data_off, 8))
        self.autosql = ""
        if as_off:
            raw = self._read(as_off, 1 << 16)
            self.autosql = raw.split(b"\0", 1)[0].decode(errors="replace")
        self.table, self.field_names = parse_autosql(self.autosql, self.field_count)

    def _read(self, off: int, size: int) -> bytes:
        if self._source is not None:
            return self._source.read(off, size)
        return super()._read(off, size)

    def close(self) -> None:
        if self._fh is not None:
            super().close()

    def records(self, chrom: str, start: int = 0, end: int | None = None
                ) -> list[list[str]]:
        """Rows (as BED columns, text) overlapping [start, end) of ``chrom``."""
        got = self._chroms.get(chrom)
        if got is None:
            return []
        cid, length = got
        end = length if end is None else int(end)
        start = int(start)
        out: list[list[str]] = []
        for off, size in self._blocks_over(self._index_off, cid, start, end):
            raw = self._block(off, size)
            p, n = 0, len(raw)
            while p + 12 <= n:
                rc, s, e = struct.unpack_from("<III", raw, p)
                z = raw.index(b"\0", p + 12)
                if rc == cid and s < end and e > start:
                    rest = raw[p + 12:z].decode("utf-8", errors="replace")
                    row = [chrom, str(s), str(e)]
                    if rest:
                        row += rest.split("\t")
                    out.append(row)
                p = z + 1
        out.sort(key=lambda r: (int(r[1]), int(r[2])))
        return out

    @property
    def kind(self) -> str:
        """'genepred', 'narrowpeak', 'broadpeak' or 'bed'."""
        names = {f.lower() for f in self.field_names}
        t = self.table.lower()
        if "genepred" in t or {"name2", "exonframes"} <= names:
            return "genepred"
        if {"signalvalue", "pvalue", "qvalue"} <= names:
            return "narrowpeak" if "peak" in names else "broadpeak"
        if "narrowpeak" in t:
            return "narrowpeak"
        if "broadpeak" in t:
            return "broadpeak"
        return "bed"


def parse_autosql(text: str, count: int) -> tuple[str, list[str]]:
    """(table name, field names) of an autoSql description (BED names when the file
    has none)."""
    table = ""
    names: list[str] = []
    for line in text.splitlines():
        s = line.strip()
        if not s:
            continue
        if s.lower().startswith("table"):
            parts = s.split()
            table = parts[1] if len(parts) > 1 else ""
            continue
        if s in ("(", ")") or s.startswith(('"', "(")):
            continue
        body = s.split(";", 1)[0].strip()
        if not body or ";" not in s:
            continue
        words = body.split()
        if len(words) >= 2:
            names.append(words[-1])
    if len(names) < count:
        names += list(_BED_FIELDS[len(names):count])
        names += [f"field{i + 1}" for i in range(len(names), count)]
    return table, names[:count] if count else names


def _row_extras(row: list[str], names: list[str], start: int) -> dict:
    """Columns past the BED12 ones, for the hover card (by their autoSql names)."""
    out = {}
    for i in range(start, min(len(row), len(names))):
        v = row[i].strip()
        if v and v not in (".", "-1", "none", "unk"):
            out[names[i]] = v
    return out


def genepred_features(rows: list[list[str]], names: list[str], seen: dict) -> list:
    """GffFeatures (gene, mRNA, exon, CDS) of the bigGenePred rows of one sequence.
    Transcripts are grouped into genes by name2 (the gene), overlapping on one
    strand; a gene name used again far away gets a numbered ID."""
    from editbrowser.backends.feature_rows import bed_row_features
    from editbrowser.backends.gff_features import GffFeature

    idx = {n.lower(): i for i, n in enumerate(names)}
    i2 = idx.get("name2", 12)
    # UCSC: geneName is the gene's ID (ENSG…), geneName2 / name2 its readable name
    ig = idx.get("genename2")
    ig1 = idx.get("genename")
    it = idx.get("genetype")
    rows = sorted(rows, key=lambda r: (int(r[1]), int(r[2])))
    genes: list[dict] = []
    open_genes: dict = {}
    for r in rows:
        tx = r[3] if len(r) > 3 else ""
        gname = (r[i2] if len(r) > i2 and r[i2] not in ("", ".") else "") or tx
        label = r[ig] if ig is not None and len(r) > ig and r[ig] else gname
        if gname == tx and ig1 is not None and len(r) > ig1 and r[ig1] not in ("", "."):
            # GENCODE knownGene: name2 is the transcript again and geneName the gene
            # (SLC47A1): group by it, so isoforms share a gene and the gene's ID is not
            # its transcript's (they clashed: every transcript was a gene of its own,
            # renamed "….t1" in the copy to edit; qian 2026-12-15)
            gname = r[ig1]
            if not re.match(r"ENS[A-Z]*G\d", gname) or label == tx:
                label = gname        # MANE: geneName the ENSG ID, geneName2 the name
        strand = r[5] if len(r) > 5 else "."
        key = (gname, strand)
        s, e = int(r[1]), int(r[2])
        g = open_genes.get(key)
        if g is None or s > g["end"]:
            g = {"name": gname, "strand": strand, "start": s, "end": e, "rows": [],
                 "label": label, "solo": gname == tx}
            open_genes[key] = g
            genes.append(g)
        g["end"] = max(g["end"], e)
        g["rows"].append(r)
    out = []
    for g in genes:
        # a gene known only by its transcript's name: not the same ID as the transcript
        gid = _unique_id(g["name"] + ("_gene" if g.get("solo") else ""), seen)
        chrom = g["rows"][0][0]
        attrs = {"ID": gid, "Name": g["label"]}
        if it is not None and len(g["rows"][0]) > it and g["rows"][0][it]:
            attrs["gene_biotype"] = g["rows"][0][it]
        out.append(GffFeature(chrom, "bigGenePred", "gene", g["start"] + 1, g["end"],
                              g["strand"] if g["strand"] in "+-" else ".", ".", ".",
                              attrs))
        for r in g["rows"]:
            out += bed_row_features(r[:12], seen, source="bigGenePred", parent=gid,
                                    extra=_row_extras(r, names, 12))
    return out


def _unique_id(name: str, seen: dict) -> str:
    key = ("gene", name)
    k = seen.get(key, 0) + 1
    seen[key] = k
    return name if k == 1 else f"{name}_{k}"


def bigbed_features(reader: BigBedReader, chrom: str, seen: dict | None = None) -> list:
    """GffFeatures of one sequence of a bigBed (any kind but peaks)."""
    from editbrowser.backends.feature_rows import bed_row_features

    seen = {} if seen is None else seen
    rows = reader.records(chrom)
    if reader.kind == "genepred":
        return genepred_features(rows, reader.field_names, seen)
    out = []
    names = reader.field_names
    for r in rows:
        out += bed_row_features(r[:12], seen, source="bigBed",
                                extra=_row_extras(r, names, 12) if len(r) > 12 else None)
    return out


class LazyChroms(Mapping):
    """Sequence name -> ChromIndex, each read only when first asked for. Names are
    known at once (from the file's index); iterating the values reads them all."""

    def __init__(self, names, load) -> None:
        self._names = list(dict.fromkeys(names))
        self._known = set(self._names)
        self._load = load
        self._got: dict = {}
        self._lock = threading.RLock()

    def __getitem__(self, key):
        if key not in self._known:
            raise KeyError(key)
        got = self._got.get(key)
        if got is None:
            with self._lock:
                got = self._got.get(key)
                if got is None:
                    got = self._got[key] = self._load(key)
        return got

    def __iter__(self):
        return iter(self._names)

    def __len__(self) -> int:
        return len(self._names)

    def __contains__(self, key) -> bool:
        return key in self._known

    def loaded(self) -> dict:
        return dict(self._got)


class _LazyAnnotation(AnnotationTrack):
    """An annotation track whose sequences are read when first shown."""

    def _setup(self, names) -> None:
        self._chroms = LazyChroms(names, self._index_for)
        self._gene_rows: dict = {}
        self._gene_base: dict[str, int] = {}

    def _features(self, chrom: str) -> list:
        raise NotImplementedError

    def _index_for(self, chrom: str) -> ChromIndex:
        try:
            feats = self._features(chrom)
        except (OSError, ValueError, struct.error) as exc:
            self.warnings.append(f"{chrom}: {exc}")
            feats = []
        items = [it for _c, it in fold_gene_models(feats)]
        return ChromIndex(_annotation_items_for_display(items))


# extra columns that would tie rows together in fold_gene_models: such files take
# the general way
_TIED = ("ID", "Parent", "transcript_id")


class _Label:
    """What ``GffFeature.label`` reads, without making a feature."""

    __slots__ = ("attributes", "feature_type")


def bed_rows_items(rows, names, seen: dict):
    """The items ``fold_gene_models(bigbed_features(...))`` gives for plain bigBed
    rows (each row on its own: one interval, or a transcript with its blocks),
    worked out without the GffFeature objects in between; three to four times
    faster for a RepeatMasker track of 130,000 rows. None when a row needs the
    general way (``seen`` is then as it was)."""
    from editbrowser.backends.feature_rows import _unique, bed_blocks
    from editbrowser.backends.genome_tracks import TrackItem, _merge_blocks
    from editbrowser.backends.gff_features import GffFeature

    before = dict(seen)
    label = GffFeature.label
    lab = _Label()
    out = []
    for r in rows:
        extra = _row_extras(r, names, 12) if len(r) > 12 else None
        if extra and any(k in extra for k in _TIED):
            seen.clear()
            seen.update(before)
            return None
        cols = r[:12]
        if len(cols) < 3:
            continue
        try:
            start0, end0 = int(cols[1]), int(cols[2])
        except ValueError:
            continue
        if end0 <= start0:
            continue
        name = cols[3].strip() if len(cols) > 3 else ""
        strand = cols[5].strip() if len(cols) > 5 else "."
        if strand not in ("+", "-"):
            strand = "."
        thick = None
        if len(cols) > 7:
            try:
                ts, te = int(cols[6]), int(cols[7])
                if te > ts and (ts, te) != (start0, start0):
                    thick = (max(ts, start0), min(te, end0))
            except ValueError:
                thick = None
        blocks = bed_blocks(cols)
        attrs = dict(extra) if extra else {}
        named = bool(name) and name != "."
        if named:
            attrs.setdefault("Name", name)
        if blocks is None:                     # one interval: a "gene" of its own
            if not named:
                attrs.setdefault("Name", "")
            lab.attributes, lab.feature_type = attrs, "gene"
            text = label(lab)
            info = dict(attrs)
            info["_gid"] = attrs.get("ID") or text or f"gene:{start0 + 1}"
            out.append(TrackItem(start0, end0, strand, text, "gene", info=info))
            continue
        if "," in name:                        # a Parent list would split it
            seen.clear()
            seen.update(before)
            return None
        attrs["ID"] = _unique(name if named else f"{cols[0]}:{start0 + 1}", seen)
        cds = []
        if thick is not None and thick[1] > thick[0]:
            cds = [(max(s, thick[0]), min(e, thick[1])) for s, e in blocks
                   if min(e, thick[1]) > max(s, thick[0])]
        kind = "mRNA" if cds else "transcript"
        lab.attributes, lab.feature_type = attrs, kind
        item = TrackItem(start0, end0, strand, label(lab), kind, info=dict(attrs))
        if blocks:
            item.blocks = _merge_blocks([(s, e, 0) for s, e in blocks])
        elif cds:
            item.blocks = [(s, e, 0) for s, e in sorted(cds)]
        item.thick = sorted(cds)
        out.append(item)
    return out


class BigBedTrack(_LazyAnnotation):
    format = "annotation"

    def __init__(self, path: Path, name: str | None = None, *, reader=None,
                 progress=None, cancel=None) -> None:
        Track.__init__(self, path, name)
        try:
            self.reader = reader or BigBedReader(self.path)
        except (OSError, ValueError, struct.error) as exc:
            raise TrackError(f"Cannot read {self.path.name}: {exc}") from exc
        names = [n for n in self.reader.chroms()]
        if not names or not self.reader.item_count:
            raise TrackError(f"No features found in {self.path.name}.")
        self._seen: dict = {}
        self._setup(names)
        if progress is not None:
            progress("Done", 1.0)

    @property
    def bed_kind(self) -> str:
        return self.reader.kind

    def _features(self, chrom: str) -> list:
        return bigbed_features(self.reader, chrom, self._seen)

    def _index_for(self, chrom: str) -> ChromIndex:
        if self.reader.kind != "genepred":
            try:
                items = bed_rows_items(self.reader.records(chrom),
                                       self.reader.field_names, self._seen)
            except (OSError, ValueError, struct.error) as exc:
                self.warnings.append(f"{chrom}: {exc}")
                return ChromIndex([])
            if items is not None:
                return ChromIndex(_annotation_items_for_display(items))
        return super()._index_for(chrom)


class BigPeakTrack(PeakTrack):
    """bigNarrowPeak (or a bigBed with broadPeak columns), drawn like a narrowPeak
    file. Peak files are small, so the whole file is read at once (the shading
    compares each peak with all the others)."""

    def __init__(self, path: Path, name: str | None = None, *, reader=None) -> None:
        Track.__init__(self, path, name)
        try:
            self.reader = reader or BigBedReader(self.path)
            fmt = "broadPeak" if self.reader.kind == "broadpeak" else "narrowPeak"
            by_chrom: dict[str, list[TrackItem]] = {}
            for c in self.reader.chroms():
                for row in self.reader.records(c):
                    got = parse_peak_line(row, fmt)
                    if got is not None:
                        by_chrom.setdefault(got[0], []).append(got[1])
        except (OSError, ValueError, struct.error) as exc:
            raise TrackError(f"Cannot read {self.path.name}: {exc}") from exc
        if not by_chrom:
            raise TrackError(f"No peaks found in {self.path.name}.")
        self.peak_format = fmt
        self.kind_counts = {PEAK_KIND: sum(len(v) for v in by_chrom.values())}
        self._chroms = {c: ChromIndex(v) for c, v in by_chrom.items()}
        self._gene_rows: dict = {}
        self._gene_base: dict[str, int] = {}
        self._shaded = None
        self.shade()


def write_gff3_copy(path: Path, dst: Path) -> Path:
    """The gene models of a bigBed / bigGenePred as a GFF3 file (for curation)."""
    from editbrowser.backends.feature_rows import write_gff3

    reader = BigBedReader(Path(path))
    try:
        seen: dict = {}

        def feats():
            for c in reader.chroms():
                yield from bigbed_features(reader, c, seen)

        return write_gff3(feats(), dst, header=[f"made by EditBrowser from {Path(path).name}"])
    finally:
        reader.close()


def has_gene_models(path: Path) -> bool:
    """A bigGenePred, or a bigBed whose rows have exons (BED12)."""
    try:
        reader = BigBedReader(Path(path))
    except (OSError, ValueError, struct.error):
        return False
    try:
        return reader.kind == "genepred" or (
            reader.kind == "bed" and reader.field_count >= 12)
    finally:
        reader.close()
