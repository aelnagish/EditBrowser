"""Multiple genome alignments in MAF (Multiple Alignment Format: UCSC Multiz, LAST,
Cactus ``hal2maf``, ``maf-convert``), shown as a track of the open genome.

The track has one row per aligned species, under the open genome (the reference):

* zoomed out, a bar where the species aligns, darker for higher identity, a single
  line where it has no bases (a gap inside an alignment, or an ``e`` line with status
  C), a double line where the sides align but the bases between do not (``e`` status
  I, n or T), nothing where nothing aligns;
* zoomed in to bases, the species' letters: bases that differ from the reference in
  their base colour, matching bases plain (or as dots), with a tick where the species
  has bases the reference does not (an insertion).

Files: ``.maf``, ``.maf.gz`` (BGZF or plain gzip), ``.maf.bgz``. A file is indexed
once into ``<file>.mafidx.npz`` beside it (or in the user's cache folder when that
folder cannot be written), so a region later loads in milliseconds: each block's file
offset (a BGZF virtual offset for a bgzipped file) and every ``s`` / ``e`` line's
sequence, forward-strand interval and identity to the block's first row. A plain
(non-BGZF) gzip has no random access: it is rewritten once as BGZF
``<name>.maf.bgz`` beside it (or in the cache folder) and read from that copy.

Species and sequence names: UCSC style ``species.sequence`` (``hg38.chr1``,
``bgh.scaffold_6``) gives the species before the first dot, when every block's rows
then name distinct species; otherwise (``scaffold_6`` alone, as LAST writes it) each
row of a block is its own species (row 1, row 2…). The reference species is the one
whose sequences match the open genome's names best (the track setting
``ref_species`` picks one by hand).
"""

from __future__ import annotations

import gzip
import json
import os
import struct
import threading
import zlib
from collections import OrderedDict
from pathlib import Path
from typing import Iterable, Iterator

import numpy as np

from genomebrowser.backends.genome_tracks import (
    Track,
    TrackError,
    match_chrom,
)

KIND_MAF = "multialign"
MAF_SUFFIXES = (".maf", ".maf.gz", ".maf.bgz", ".maf.bgzf")
INDEX_SUFFIX = ".mafidx.npz"
INDEX_VERSION = 1

#: views up to this wide are drawn base by base from the file; wider views from the
#: index (one bar per alignment block)
DETAIL_MAX = 300_000

# per-base states of a species row
NONE, ALIGNED, GAP, DOUBLE, MISSING = 0, 1, 2, 3, 4
# e-line status -> state (UCSC: C contiguous, I intervening bases, M missing data,
# n bridged N bases, T tandem duplication)
_E_STATE = {ord("C"): GAP, ord("I"): DOUBLE, ord("n"): DOUBLE, ord("T"): DOUBLE,
            ord("M"): MISSING}

_COMP = bytes.maketrans(b"ACGTUNacgtun", b"TGCAANtgcaan")
_BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


# --------------------------------------------------------------------------
# File type
# --------------------------------------------------------------------------


def _head(path: Path, n: int = 4096) -> bytes:
    try:
        with open(path, "rb") as fh:
            raw = fh.read(65536)
        if raw[:2] == b"\x1f\x8b":
            try:
                d = zlib.decompressobj(16 + zlib.MAX_WBITS)
                return d.decompress(raw, n)
            except zlib.error:
                return b""
        return raw[:n]
    except OSError:
        return b""


def is_maf_file(path: Path) -> bool:
    """A genome alignment MAF: by its name, or a ``##maf`` header in any file."""
    name = Path(path).name.lower()
    if name.endswith(MAF_SUFFIXES):
        return True
    if name.endswith((".txt", ".gz", ".bgz")):
        return _head(path, 64).lstrip().startswith(b"##maf")
    return False


def looks_like_mutation_maf(path: Path) -> bool:
    """A Mutation Annotation Format file (cancer variants, tab separated, a
    ``Hugo_Symbol`` header), which shares the .maf name."""
    head = _head(path)
    return b"Hugo_Symbol" in head and not head.lstrip().startswith(b"##maf")


def is_bgzf(path: Path) -> bool:
    try:
        with open(path, "rb") as fh:
            head = fh.read(18)
    except OSError:
        return False
    return len(head) >= 18 and head[:4] == b"\x1f\x8b\x08\x04" and head[12:14] == b"BC"


# --------------------------------------------------------------------------
# BGZF: blocks of at most 64 kb, each a gzip member, so a place in the file is
# (block start << 16 | offset in the block)
# --------------------------------------------------------------------------


class _Bgzf:
    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self._fh = open(self.path, "rb")
        self._cache: OrderedDict[int, tuple[bytes, int]] = OrderedDict()
        self._lock = threading.Lock()

    def close(self) -> None:
        try:
            self._fh.close()
        except OSError:
            pass

    def _read_block(self, coff: int) -> tuple[bytes, int] | None:
        """(data, next block start) of the block at ``coff``; None at the end."""
        fh = self._fh
        fh.seek(coff)
        head = fh.read(12)
        if len(head) < 12:
            return None
        if head[:4] != b"\x1f\x8b\x08\x04":
            raise TrackError(f"{self.path.name}: broken BGZF block at byte {coff:,}.")
        xlen = struct.unpack("<H", head[10:12])[0]
        extra = fh.read(xlen)
        bsize = None
        i = 0
        while i + 4 <= len(extra):
            sub, slen = extra[i:i + 2], struct.unpack("<H", extra[i + 2:i + 4])[0]
            if sub == b"BC" and slen == 2:
                bsize = struct.unpack("<H", extra[i + 4:i + 6])[0]
            i += 4 + slen
        if bsize is None:
            raise TrackError(f"{self.path.name}: not a BGZF file.")
        cdata = fh.read(bsize - xlen - 19)
        fh.read(8)
        try:
            data = zlib.decompress(cdata, -15)
        except zlib.error as exc:
            raise TrackError(f"{self.path.name}: broken BGZF block ({exc}).") from exc
        return data, coff + bsize + 1

    def block(self, coff: int) -> tuple[bytes, int] | None:
        got = self._cache.get(coff)
        if got is not None:
            self._cache.move_to_end(coff)
            return got
        got = self._read_block(coff)
        if got is not None:
            self._cache[coff] = got
            while len(self._cache) > 64:
                self._cache.popitem(last=False)
        return got

    def lines(self) -> Iterator[tuple[int, bytes]]:
        """(virtual offset, line) through the whole file."""
        coff, carry, carry_v = 0, b"", 0
        while True:
            got = self._read_block(coff)
            if got is None:
                break
            data, nxt = got
            pos = 0
            if carry:
                nl = data.find(b"\n")
                if nl < 0:
                    carry += data
                    coff = nxt
                    continue
                yield carry_v, carry + data[:nl + 1]
                pos, carry = nl + 1, b""
            find = data.find
            while True:
                nl = find(b"\n", pos)
                if nl < 0:
                    break
                yield (coff << 16) | pos, data[pos:nl + 1]
                pos = nl + 1
            if pos < len(data):
                carry, carry_v = data[pos:], (coff << 16) | pos
            coff = nxt
        if carry:
            yield carry_v, carry

    def read_from(self, voff: int) -> bytes:
        """The MAF block starting at ``voff`` (up to its blank line or the next block)."""
        with self._lock:
            coff, u = voff >> 16, voff & 0xFFFF
            out = b""
            first = True
            while True:
                got = self.block(coff)
                if got is None:
                    return out
                data, nxt = got
                piece = data[u:] if first else data
                out += piece
                end = _block_end(out)
                if end is not None:
                    return out[:end]
                first, u, coff = False, 0, nxt


def _block_end(buf: bytes) -> int | None:
    """Where the first MAF block in ``buf`` ends, or None when it may go on."""
    a = buf.find(b"\n\n")
    b = buf.find(b"\na", 1)
    hits = [x for x in (a, b) if x >= 0]
    return min(hits) + 1 if hits else None


def write_bgzf(src_lines: Iterable[bytes], out: Path, progress=None) -> None:
    """Write bytes as BGZF (what bgzip writes)."""
    tmp = Path(str(out) + ".part")
    with open(tmp, "wb") as fh:
        buf = bytearray()

        def flush(data: bytes) -> None:
            c = zlib.compressobj(6, zlib.DEFLATED, -15)
            cdata = c.compress(data) + c.flush()
            bsize = len(cdata) + 25
            fh.write(b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
                     + struct.pack("<H", bsize) + cdata
                     + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data)))

        for chunk in src_lines:
            buf += chunk
            while len(buf) >= 65280:
                flush(bytes(buf[:65280]))
                del buf[:65280]
            if progress is not None:
                progress()
        if buf:
            flush(bytes(buf))
        fh.write(_BGZF_EOF)
    os.replace(tmp, out)


# --------------------------------------------------------------------------
# Index
# --------------------------------------------------------------------------


def _fallback_dir() -> Path:
    from genomebrowser.backends.parse_cache import cache_dir

    return cache_dir().parent / "maf"


def _writable_beside(path: Path, name: str) -> Path:
    """``name`` beside ``path`` when that folder can be written, else in the cache."""
    beside = path.parent / name
    if os.access(path.parent, os.W_OK):
        return beside
    d = _fallback_dir()
    d.mkdir(parents=True, exist_ok=True)
    import hashlib

    tag = hashlib.sha1(str(path.resolve()).encode()).hexdigest()[:10]
    return d / f"{tag}_{name}"


def _stamp(path: Path) -> list[int]:
    st = path.stat()
    return [int(st.st_size), int(st.st_mtime_ns)]


def _parse_s(line: bytes):
    """(src, start, size, strand, src size, text) of an ``s`` line."""
    f = line.split()
    return f[1].decode("utf-8", "replace"), int(f[2]), int(f[3]), f[4], int(f[5]), f[6]


def _identity(ref: np.ndarray, row: np.ndarray) -> int:
    both = (ref != 45) & (row != 45)
    n = int(both.sum())
    if not n:
        return 255
    return int(round(100 * int(((ref == row) & both).sum()) / n))


class MafIndex:
    """Every ``s`` / ``e`` line of a MAF file: which block, which sequence, where."""

    def __init__(self, data: dict) -> None:
        self.names: list[str] = data["names"]
        self.sizes: list[int] = data["sizes"]
        self.e_src = data["e_src"]
        self.e_start = data["e_start"]
        self.e_end = data["e_end"]
        self.e_strand = data["e_strand"]
        self.e_block = data["e_block"]
        self.e_kind = data["e_kind"]
        self.e_ident = data["e_ident"]
        self.e_row = data["e_row"]
        self.b_off = data["b_off"]
        self.b_first = data["b_first"]
        self.b_score = data["b_score"]
        n = len(self.names)
        # entries grouped by sequence, sorted by start, for window queries
        order = np.lexsort((self.e_start, self.e_src))
        self._order = order
        src_sorted = self.e_src[order]
        self._src_lo = np.searchsorted(src_sorted, np.arange(n), side="left")
        self._src_hi = np.searchsorted(src_sorted, np.arange(n), side="right")
        self._starts = self.e_start[order]
        ends = self.e_end[order]
        self._cummax = np.empty_like(ends)
        for s in range(n):
            lo, hi = self._src_lo[s], self._src_hi[s]
            if hi > lo:
                self._cummax[lo:hi] = np.maximum.accumulate(ends[lo:hi])
        self._name_id = {nm: i for i, nm in enumerate(self.names)}

    @property
    def n_blocks(self) -> int:
        return len(self.b_off)

    def src_id(self, name: str) -> int | None:
        return self._name_id.get(name)

    def query(self, src: int, start: int, end: int, *, s_only: bool = True) -> np.ndarray:
        """Entries (indexes) of sequence ``src`` that overlap [start, end)."""
        lo, hi = int(self._src_lo[src]), int(self._src_hi[src])
        if hi <= lo:
            return np.zeros(0, dtype=np.int64)
        top = lo + int(np.searchsorted(self._starts[lo:hi], end, side="left"))
        first = lo + int(np.searchsorted(self._cummax[lo:top], start, side="right"))
        idx = self._order[first:top]
        idx = idx[self.e_end[idx] > start]
        if s_only:
            idx = idx[self.e_kind[idx] == 0]
        return np.sort(idx)

    def block_entries(self, blocks: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(entry indexes, the position in ``blocks`` each came from)."""
        if not len(blocks):
            return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
        a = self.b_first[blocks].astype(np.int64)
        b = self.b_first[blocks + 1].astype(np.int64)
        lens = b - a
        which = np.repeat(np.arange(len(blocks)), lens)
        starts = np.repeat(a - np.cumsum(lens) + lens, lens)
        idx = starts + np.arange(int(lens.sum()))
        return idx, which

    # ---- build / save / load

    @classmethod
    def build(cls, lines: Iterable[tuple[int, bytes]], *, total: int = 0,
              progress=None, cancel=None, name: str = "") -> "MafIndex":
        names: list[str] = []
        sizes: list[int] = []
        nid: dict[str, int] = {}
        e_src: list[int] = []
        e_start: list[int] = []
        e_end: list[int] = []
        e_strand: list[int] = []
        e_block: list[int] = []
        e_kind: list[int] = []
        e_ident: list[int] = []
        e_row: list[int] = []
        b_off: list[int] = []
        b_first: list[int] = []
        b_score: list[float] = []
        ref_row = None
        row = 0
        in_block = False
        nb = -1
        tick = 0

        def sid(src: str, size: int) -> int:
            i = nid.get(src)
            if i is None:
                i = nid[src] = len(names)
                names.append(src)
                sizes.append(size)
            return i

        for off, line in lines:
            c = line[:1]
            if c == b"a" and (len(line) == 2 or line[1:2] in (b" ", b"\t", b"\n", b"\r")):
                nb += 1
                b_off.append(off)
                b_first.append(len(e_src))
                score = np.nan
                for part in line.split()[1:]:
                    if part.startswith(b"score="):
                        try:
                            score = float(part[6:])
                        except ValueError:
                            pass
                b_score.append(score)
                in_block, row, ref_row = True, 0, None
                tick += 1
                if tick >= 2000:
                    tick = 0
                    if cancel is not None and cancel():
                        raise TrackError("Cancelled.")
                    if progress is not None and total:
                        progress(f"Indexing {name}…", min(0.99, (off >> 16 if off > total
                                                                 else off) / total))
            elif not in_block:
                continue
            elif c == b"s":
                try:
                    src, start, size, strand, srcsize, text = _parse_s(line)
                except (IndexError, ValueError):
                    continue
                fstart = start if strand == b"+" else srcsize - start - size
                seq = np.frombuffer(text.upper(), dtype=np.uint8)
                if ref_row is None:
                    ref_row = seq
                    ident = 255
                else:
                    ident = _identity(ref_row, seq) if len(seq) == len(ref_row) else 255
                e_src.append(sid(src, srcsize))
                e_start.append(fstart)
                e_end.append(fstart + size)
                e_strand.append(1 if strand == b"+" else -1)
                e_block.append(nb)
                e_kind.append(0)
                e_ident.append(ident)
                e_row.append(min(row, 254))
                row += 1
            elif c == b"e":
                f = line.split()
                try:
                    src, start, size, strand, srcsize = (f[1].decode("utf-8", "replace"),
                                                         int(f[2]), int(f[3]), f[4], int(f[5]))
                    status = f[6][0]
                except (IndexError, ValueError):
                    continue
                fstart = start if strand == b"+" else srcsize - start - size
                e_src.append(sid(src, srcsize))
                e_start.append(fstart)
                e_end.append(fstart + max(size, 0))
                e_strand.append(1 if strand == b"+" else -1)
                e_block.append(nb)
                e_kind.append(status)
                e_ident.append(255)
                e_row.append(min(row, 254))
                row += 1
            elif c in (b"\n", b"\r") or not line.strip():
                in_block = False
        if nb < 0:
            raise TrackError("No alignment blocks found (no 'a' lines).")
        b_first.append(len(e_src))
        data = {
            "names": names, "sizes": sizes,
            "e_src": np.asarray(e_src, dtype=np.int32),
            "e_start": np.asarray(e_start, dtype=np.int64),
            "e_end": np.asarray(e_end, dtype=np.int64),
            "e_strand": np.asarray(e_strand, dtype=np.int8),
            "e_block": np.asarray(e_block, dtype=np.int32),
            "e_kind": np.asarray(e_kind, dtype=np.uint8),
            "e_ident": np.asarray(e_ident, dtype=np.uint8),
            "e_row": np.asarray(e_row, dtype=np.uint8),
            "b_off": np.asarray(b_off, dtype=np.int64),
            "b_first": np.asarray(b_first, dtype=np.int64),
            "b_score": np.asarray(b_score, dtype=np.float32),
        }
        return cls(data)

    def save(self, path: Path, stamp: list[int]) -> None:
        meta = json.dumps({"version": INDEX_VERSION, "stamp": stamp,
                           "names": self.names, "sizes": self.sizes})
        tmp = Path(str(path) + ".part.npz")
        np.savez(tmp, meta=np.array(meta), e_src=self.e_src, e_start=self.e_start,
                 e_end=self.e_end, e_strand=self.e_strand, e_block=self.e_block,
                 e_kind=self.e_kind, e_ident=self.e_ident, e_row=self.e_row,
                 b_off=self.b_off, b_first=self.b_first, b_score=self.b_score)
        os.replace(tmp, path)

    @classmethod
    def load(cls, path: Path, stamp: list[int]) -> "MafIndex | None":
        try:
            with np.load(path, allow_pickle=False) as z:
                meta = json.loads(str(z["meta"]))
                if meta.get("version") != INDEX_VERSION or meta.get("stamp") != stamp:
                    return None
                data = {k: z[k] for k in z.files if k != "meta"}
        except (OSError, ValueError, KeyError):
            return None
        data["names"], data["sizes"] = meta["names"], meta["sizes"]
        return cls(data)


def _plain_lines(path: Path) -> Iterator[tuple[int, bytes]]:
    off = 0
    with open(path, "rb") as fh:
        for line in fh:
            yield off, line
            off += len(line)


# --------------------------------------------------------------------------
# A block, read back
# --------------------------------------------------------------------------


class _Row:
    __slots__ = ("src", "start", "size", "strand", "srcsize", "text", "status")

    def __init__(self, src, start, size, strand, srcsize, text=None, status=0):
        self.src, self.start, self.size = src, start, size
        self.strand, self.srcsize, self.text, self.status = strand, srcsize, text, status

    @property
    def fstart(self) -> int:
        return self.start if self.strand == "+" else self.srcsize - self.start - self.size


def parse_block(raw: bytes) -> list[_Row]:
    rows = []
    for line in raw.split(b"\n"):
        c = line[:1]
        if c == b"s":
            try:
                src, start, size, strand, srcsize, text = _parse_s(line)
            except (IndexError, ValueError):
                continue
            rows.append(_Row(src, start, size, strand.decode(), srcsize, text))
        elif c == b"e":
            f = line.split()
            try:
                rows.append(_Row(f[1].decode("utf-8", "replace"), int(f[2]), int(f[3]),
                                 f[4].decode(), int(f[5]), None, f[6][0]))
            except (IndexError, ValueError):
                continue
    return rows


# --------------------------------------------------------------------------
# The region of one species row, base by base on the reference
# --------------------------------------------------------------------------


class SpeciesRegion:
    """One species over [a, b) of the reference: ``state`` (NONE, ALIGNED, GAP,
    DOUBLE, MISSING), ``base`` (the species' letter, upper case; 0 where none),
    ``match`` (the letter equals the reference's), and insertions (reference
    position -> bases the species has before it)."""

    __slots__ = ("a", "b", "state", "base", "match", "ins")

    def __init__(self, a: int, b: int) -> None:
        n = max(0, b - a)
        self.a, self.b = a, b
        self.state = np.zeros(n, dtype=np.uint8)
        self.base = np.zeros(n, dtype=np.uint8)
        self.match = np.zeros(n, dtype=bool)
        self.ins: dict[int, int] = {}


class Region:
    """Everything drawn for [a, b) of one reference sequence."""

    def __init__(self, chrom: str, a: int, b: int, species: list[str]) -> None:
        self.chrom, self.a, self.b = chrom, a, b
        self.rows = {sp: SpeciesRegion(a, b) for sp in species}
        self.blocks: list[tuple[int, int, int]] = []    # (ref start, ref end, block)


# --------------------------------------------------------------------------
# The track
# --------------------------------------------------------------------------


class MafTrack(Track):
    """A MAF file (see the module docstring)."""

    kind = KIND_MAF
    format = "maf"

    def __init__(self, path: Path, name: str | None = None, *,
                 reference_names: Iterable[str] = (), progress=None, cancel=None) -> None:
        super().__init__(path, name)
        if looks_like_mutation_maf(self.path):
            raise TrackError(
                f"{self.path.name} is a Mutation Annotation Format file (cancer variants). "
                "GenomeBrowser opens MAF genome alignments (from Multiz, LAST or Cactus).")
        self.data_path = self._data_file(progress, cancel)
        self.index = self._load_index(progress, cancel)
        self._reader = _Bgzf(self.data_path) if is_bgzf(self.data_path) else None
        self._plain_lock = threading.Lock()
        self._sp_cache: dict = {}
        self._split_species = self._dotted_names()
        self._ref_names = list(reference_names)
        self._auto_ref = self._guess_reference(self._ref_names)
        self._region: Region | None = None
        self._region_lock = threading.Lock()

    # ---- files

    def _data_file(self, progress, cancel) -> Path:
        """The file read for regions: the MAF itself, or a BGZF copy of a plain gzip."""
        p = self.path
        with open(p, "rb") as fh:
            magic = fh.read(2)
        if magic != b"\x1f\x8b" or is_bgzf(p):
            return p
        stem = p.name[:-3] if p.name.lower().endswith(".gz") else p.name
        out = _writable_beside(p, stem + ".bgz")
        if out.is_file() and out.stat().st_mtime >= p.stat().st_mtime and is_bgzf(out):
            return out
        total = max(1, p.stat().st_size)
        raw = open(p, "rb")

        def chunks():
            with raw, gzip.GzipFile(fileobj=raw) as gz:
                while True:
                    if cancel is not None and cancel():
                        raise TrackError("Cancelled.")
                    data = gz.read(1 << 20)
                    if not data:
                        return
                    yield data

        def tick():
            if progress is not None:
                progress(f"Making {out.name} (block gzip, for fast reading)…",
                         0.5 * min(1.0, raw.tell() / total))

        try:
            write_bgzf(chunks(), out, tick)
        except (OSError, EOFError, zlib.error) as exc:
            raise TrackError(f"Cannot read {p.name}: {exc}") from exc
        return out

    def _load_index(self, progress, cancel) -> MafIndex:
        src = self.data_path
        stamp = _stamp(src)
        idx_path = _writable_beside(src, src.name + INDEX_SUFFIX)
        for cand in (src.parent / (src.name + INDEX_SUFFIX), idx_path):
            if cand.is_file():
                got = MafIndex.load(cand, stamp)
                if got is not None:
                    return got
        total = max(1, src.stat().st_size)
        bg = is_bgzf(src)
        lines = _Bgzf(src).lines() if bg else _plain_lines(src)

        def prog(status, frac):
            if progress is not None:
                progress(status, (0.5 + 0.5 * frac) if src != self.path else frac)

        try:
            ix = MafIndex.build(lines, total=total, progress=prog, cancel=cancel,
                                name=self.path.name)
        except (OSError, EOFError, zlib.error, UnicodeDecodeError) as exc:
            raise TrackError(f"Cannot read {self.path.name}: {exc}") from exc
        try:
            ix.save(idx_path, stamp)
        except OSError:
            pass            # used from memory this time
        return ix

    def _raw_block(self, b: int) -> bytes:
        off = int(self.index.b_off[b])
        if self._reader is not None:
            return self._reader.read_from(off)
        with self._plain_lock, open(self.data_path, "rb") as fh:
            fh.seek(off)
            out = b""
            while True:
                chunk = fh.read(1 << 16)
                if not chunk:
                    return out
                out += chunk
                end = _block_end(out)
                if end is not None:
                    return out[:end]

    # ---- species

    def _dotted_names(self) -> bool:
        """True when ``species.sequence`` names tell the species apart in every block."""
        ix = self.index
        if not ix.names or not all("." in nm for nm in ix.names):
            return False
        sp = np.array([self._prefix(nm) for nm in ix.names])
        if len(set(sp.tolist())) > 2000:
            return False
        # rows of one block must name different species (sampled blocks)
        step = max(1, ix.n_blocks // 2000)
        dup = 0
        seen = 0
        for blk in range(0, ix.n_blocks, step):
            a, b = int(ix.b_first[blk]), int(ix.b_first[blk + 1])
            names = sp[ix.e_src[a:b]]
            seen += 1
            if len(set(names.tolist())) < len(names):
                dup += 1
        return dup <= 0.2 * max(1, seen)

    @staticmethod
    def _prefix(src: str) -> str:
        return src.split(".", 1)[0]

    def species_of_entry(self, e: np.ndarray) -> np.ndarray:
        """Species key of each entry: its name's prefix, or its row ("#1", "#2"…)."""
        if self._split_species:
            pref = self._entry_species_table()
            return pref[self.index.e_src[e]]
        return np.char.add("#", (self.index.e_row[e].astype(np.int64) + 1).astype(str))

    def _entry_species_table(self) -> np.ndarray:
        got = self._sp_cache.get("table")
        if got is None:
            got = self._sp_cache["table"] = np.array(
                [self._prefix(nm) for nm in self.index.names], dtype=object)
        return got

    def species_of_src(self, src: str, row: int) -> str:
        return self._prefix(src) if self._split_species else f"#{row + 1}"

    def all_species(self) -> list[str]:
        """Every species, in the order they first appear (the tree order of Multiz)."""
        got = self._sp_cache.get("all")
        if got is None:
            ix = self.index
            if self._split_species:
                # names are numbered as first met, so that is the file's order
                order = np.unique(ix.e_src, return_index=True)
                firsts = sorted(zip(order[1].tolist(), order[0].tolist()))
                seen = dict.fromkeys(self._prefix(ix.names[s]) for _f, s in firsts)
                got = list(seen)
            else:
                rows = int(ix.e_row.max()) + 1 if len(ix.e_row) else 1
                got = [f"#{r + 1}" for r in range(rows)]
            self._sp_cache["all"] = got
        return got

    def _seqs_of(self, species: str) -> list[tuple[str, str]]:
        """(file name, sequence name) of a species' sequences."""
        ix = self.index
        if self._split_species:
            return [(nm, nm.split(".", 1)[1]) for nm in ix.names
                    if self._prefix(nm) == species]
        row = int(species[1:]) - 1
        srcs = np.unique(ix.e_src[ix.e_row == row])
        return [(ix.names[s], ix.names[s]) for s in srcs.tolist()]

    def _guess_reference(self, ref_names: list[str]) -> str:
        """The species whose sequences match the open genome's names best (first species
        when none does)."""
        species = self.all_species()
        if not ref_names:
            return species[0]
        want = set(ref_names)
        best, best_n = species[0], 0
        for sp in species:
            seqs = self._seqs_of(sp)
            n = sum(1 for full, short in seqs if full in want or short in want)
            if n == 0 and len(seqs) <= 5000:
                n = sum(1 for _f, short in seqs if match_chrom(ref_names, short) is not None)
            if n > best_n:
                best, best_n = sp, n
        return best

    @property
    def ref_species(self) -> str:
        want = self.settings.get("ref_species")
        return want if want in self.all_species() else self._auto_ref

    def set_reference_names(self, names: Iterable[str]) -> None:
        self._ref_names = list(names)
        self._auto_ref = self._guess_reference(self._ref_names)
        self._alias = {}
        self._region = None

    def species_label(self, sp: str) -> str:
        if not sp.startswith("#"):
            return sp
        others = [s for s in self.all_species() if s != self.ref_species]
        if len(others) == 1:
            return "Aligned" if sp != self.ref_species else "Reference"
        return f"Row {sp[1:]}"

    def shown_species(self) -> list[str]:
        """The rows drawn: every species but the reference, minus hidden ones."""
        hidden = set(self.settings.get("hidden_species") or ())
        ref = self.ref_species
        return [s for s in self.all_species() if s != ref and s not in hidden]

    # ---- names

    def chrom_names(self) -> list[str]:
        return [short for _f, short in self._seqs_of(self.ref_species)]

    def resolve(self, ref_id: str) -> str | None:
        """The file's name (``species.sequence``) of the open genome's ``ref_id``."""
        key = (self.ref_species, ref_id)
        if key not in self._alias:
            seqs = self._seqs_of(self.ref_species)
            full = {f: f for f, _s in seqs}
            short = {s: f for f, s in seqs}
            got = full.get(ref_id) or short.get(ref_id)
            if got is None:
                hit = match_chrom(list(short), ref_id)
                got = short.get(hit) if hit is not None else None
            self._alias[key] = got
        return self._alias[key]

    def count(self, ref_id: str) -> int:
        src = self.resolve(ref_id)
        sid = self.index.src_id(src) if src is not None else None
        if sid is None:
            return 0
        return int(self.index._src_hi[sid] - self.index._src_lo[sid])

    def fetch(self, ref_id, start, end):
        return []

    def row_count(self, ref_id: str) -> int:
        return len(self.shown_species())

    def coverage(self, ref_id, start, end, n):
        return None

    def find(self, text: str, limit: int = 50):
        return []

    def reads_visible(self, start: int, end: int) -> bool:
        return True

    # ---- wide views, from the index

    def overview(self, ref_id: str, a: int, b: int) -> dict:
        """Per species: (ref start, ref end, identity 0..100 or 255, state) arrays of
        the blocks over [a, b), from the index alone."""
        ix = self.index
        src = self.resolve(ref_id)
        sid = ix.src_id(src) if src is not None else None
        out: dict[str, tuple] = {}
        if sid is None:
            return out
        ref_e = ix.query(sid, a, b)
        if not len(ref_e):
            return out
        blocks = ix.e_block[ref_e].astype(np.int64)
        ent, which = ix.block_entries(blocks)
        keep = ent != ref_e[which]
        ent, which = ent[keep], which[keep]
        rs, re_ = ix.e_start[ref_e][which], ix.e_end[ref_e][which]
        ident = ix.e_ident[ent].astype(np.int64)
        # the block's first row has no identity of its own: it is the reference row's
        ref_ident = ix.e_ident[ref_e][which].astype(np.int64)
        ident = np.where(ix.e_row[ent] == 0, ref_ident, ident)
        kind = ix.e_kind[ent]
        state = np.full(len(ent), ALIGNED, dtype=np.uint8)
        for code, st in _E_STATE.items():
            state[kind == code] = st
        state[(kind != 0) & ~np.isin(kind, list(_E_STATE))] = DOUBLE
        sp = self.species_of_entry(ent)
        for name in self.shown_species():
            m = sp == name
            if m.any():
                out[name] = (rs[m], re_[m], ident[m], state[m])
        return out

    # ---- base by base

    def region(self, ref_id: str, a: int, b: int) -> Region | None:
        """The species rows over [a, b) (kept: a view inside the last region reads
        nothing again)."""
        src = self.resolve(ref_id)
        if src is None:
            return None
        species = self.shown_species()
        with self._region_lock:
            r = self._region
            if (r is not None and r.chrom == src and r.a <= a and b <= r.b
                    and list(r.rows) == species):
                return r
        span = max(1, b - a)
        lo, hi = max(0, a - span // 2), b + span // 2
        r = self._build_region(src, lo, hi, species)
        with self._region_lock:
            self._region = r
        return r

    def _build_region(self, src: str, a: int, b: int, species: list[str]) -> Region:
        ix = self.index
        size = ix.sizes[ix.src_id(src)]
        b = min(b, size)
        reg = Region(src, a, b, species)
        sid = ix.src_id(src)
        ref_e = ix.query(sid, a, b)
        want = set(species)
        for e in ref_e.tolist():
            blk = int(ix.e_block[e])
            rows = parse_block(self._raw_block(blk))
            ref_row = next((r for r in rows if r.text is not None and r.src == src
                            and r.fstart == int(ix.e_start[e])), None)
            if ref_row is None:
                continue
            reg.blocks.append((int(ix.e_start[e]), int(ix.e_end[e]), blk))
            self._project(reg, rows, ref_row, want)
        return reg

    def _project(self, reg: Region, rows: list[_Row], ref: _Row, want: set) -> None:
        """Lay one block's rows on the reference."""
        flip = ref.strand == "-"

        def seq(text: bytes) -> np.ndarray:
            t = text.upper()
            if flip:
                t = t.translate(_COMP)[::-1]
            return np.frombuffer(t, dtype=np.uint8)

        r = seq(ref.text)
        is_ref = r != 45
        pos = ref.fstart + np.cumsum(is_ref) - 1         # reference position per column
        in_view = is_ref & (pos >= reg.a) & (pos < reg.b)
        cols = np.flatnonzero(in_view)
        at = pos[cols] - reg.a
        r0 = max(reg.a, ref.fstart) - reg.a
        r1 = min(reg.b, ref.fstart + ref.size) - reg.a
        for k, row in enumerate(rows):
            if row is ref:
                continue
            sp = self.species_of_src(row.src, k)
            if sp not in want:
                continue
            out = reg.rows[sp]
            if row.text is None:
                st = _E_STATE.get(row.status, DOUBLE)
                if r1 > r0:
                    seg = out.state[r0:r1]
                    seg[seg == NONE] = st
                continue
            o = seq(row.text)
            if len(o) != len(r):
                continue
            ob = o[cols]
            has = ob != 45
            free = out.state[at] != ALIGNED        # a species' first row keeps its place
            put = free & has
            out.state[at[free & ~has]] = GAP
            out.state[at[put]] = ALIGNED
            out.base[at[put]] = ob[put]
            out.match[at[put]] = ob[put] == r[cols][put]
            # insertions: species bases in columns where the reference has none; they
            # sit before the next reference base
            ins_cols = np.flatnonzero(~is_ref & (o != 45))
            if len(ins_cols):
                nxt = pos[ins_cols] + 1                 # cumsum before the column + 1
                for p_, cnt in zip(*np.unique(nxt, return_counts=True)):
                    p_ = int(p_)
                    if reg.a <= p_ < reg.b:
                        out.ins[p_] = out.ins.get(p_, 0) + int(cnt)

    # ---- hover

    def describe(self, ref_id: str, species: str, bp: int) -> list[tuple[str, str]] | None:
        """What one species row holds at reference position ``bp``."""
        src = self.resolve(ref_id)
        if src is None:
            return None
        ix = self.index
        sid = ix.src_id(src)
        ref_e = ix.query(sid, bp, bp + 1)
        for e in ref_e.tolist():
            blk = int(ix.e_block[e])
            rows = parse_block(self._raw_block(blk))
            ref = next((r for r in rows if r.text is not None and r.src == src
                        and r.fstart == int(ix.e_start[e])), None)
            if ref is None:
                continue
            for k, row in enumerate(rows):
                if row is ref or self.species_of_src(row.src, k) != species:
                    continue
                return self._describe_row(ref, row, bp, blk, species)
        return None

    def _describe_row(self, ref: _Row, row: _Row, bp: int, blk: int, species: str):
        short = row.src.split(".", 1)[1] if self._split_species else row.src
        score = self.index.b_score[blk]
        lines: list[tuple[str, str]] = [("Species", self.species_label(species))]
        if row.text is None:
            what = {ord("C"): "no bases here (the sides are next to each other)",
                    ord("I"): "bases here do not align",
                    ord("M"): "missing data", ord("n"): "N bases",
                    ord("T"): "a tandem duplication"}.get(row.status, "no alignment")
            lines += [("Sequence", short), ("Here", what)]
            return lines
        flip = ref.strand == "-"
        rt = ref.text.upper()
        ot = row.text.upper()
        if flip:
            rt, ot = rt.translate(_COMP)[::-1], ot.translate(_COMP)[::-1]
        r = np.frombuffer(rt, dtype=np.uint8)
        o = np.frombuffer(ot, dtype=np.uint8)
        is_ref = r != 45
        col = int(np.flatnonzero(is_ref)[bp - ref.fstart])
        # the species' own position at that column, on its own forward strand
        o_has = o != 45
        k = int(o_has[:col + 1].sum())       # its bases up to this column
        # read along its forward strand (a gap: the last base before it)
        if (row.strand == "+") != flip:
            spos = row.fstart + k - 1
        else:
            spos = row.fstart + row.size - k
        here = chr(o[col]) if o_has[col] else "-"
        ref_b = chr(r[col])
        ident = _identity(r, o)
        strand = "same as" if (row.strand == ref.strand) else "opposite to"
        lines += [("Sequence", f"{short}:{spos + 1:,}" if o_has[col] else
                   f"{short}, gap after {spos + 1:,}"),
                  ("Base", f"{here} (reference {ref_b})" if here != ref_b else here),
                  ("Strand", f"{strand} the reference"),
                  ("Block", f"{ref.fstart + 1:,}–{ref.fstart + ref.size:,}, "
                            f"{ident}% identity" if ident <= 100 else
                            f"{ref.fstart + 1:,}–{ref.fstart + ref.size:,}")]
        if np.isfinite(score):
            lines.append(("Score", f"{score:,.0f}" if abs(score) >= 10 else f"{score:g}"))
        return lines

    def to_json(self) -> dict:
        return super().to_json()
