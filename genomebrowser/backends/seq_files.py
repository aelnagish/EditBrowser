"""Genome sequence files other than a plain FASTA: UCSC .2bit and bgzip-compressed
FASTA (``.fa.gz`` with ``.fai`` + ``.gzi``, as made by ``bgzip`` / ``samtools faidx``).

Both are read by position, without reading the whole file, through the same
``fasta_index`` / ``fetch_sequence`` calls the browser uses for a plain FASTA (see
genome_tracks). A FASTA compressed with plain gzip cannot be read by position: it is
told apart here (``is_plain_gzip``) so the app can offer to make a bgzip or an
uncompressed copy (``make_bgzip_copy``, ``make_plain_copy``).

Nothing here needs pysam. Every reader takes its bytes through ``_Source`` (seek +
read), so a reader for a file on a web server can be put in its place later.
"""

from __future__ import annotations

import gzip
import struct
import threading
import zlib
from bisect import bisect_right
from pathlib import Path

import numpy as np

TWOBIT_SUFFIXES = (".2bit",)
FASTA_SUFFIXES = (".fa", ".fasta", ".fna", ".fas", ".fsa", ".ffn", ".frn", ".mfa", ".seq")
FASTA_GZ_SUFFIXES = tuple(s + ".gz" for s in FASTA_SUFFIXES) + tuple(
    s + ".bgz" for s in FASTA_SUFFIXES)

_TWOBIT_MAGIC = 0x1A412743
_BGZF_MAX_IN = 0xFF00          # bytes of text per block, as bgzip writes them
_BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


class _Source:
    """Random access to a file's bytes (thread-safe)."""

    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self._fh = open(self.path, "rb")
        self._lock = threading.Lock()
        from .web_genome import source_for

        self._web = source_for(self.path)   # a genome from the web: through its mirror

    def read(self, off: int, size: int) -> bytes:
        if self._web is not None:
            return self._web.read(off, size)
        with self._lock:
            self._fh.seek(off)
            return self._fh.read(size)

    def size(self) -> int:
        return self.path.stat().st_size

    def close(self) -> None:
        try:
            self._fh.close()
        except OSError:
            pass


def _stamp(path: Path):
    try:
        st = Path(path).stat()
        return st.st_mtime_ns, st.st_size
    except OSError:
        return None


_OPEN: dict = {}
_OPEN_LOCK = threading.Lock()


def _cached(kind, path: Path, make):
    """One reader per file (made again when the file changes)."""
    key = (kind, str(Path(path)))
    stamp = _stamp(path)
    with _OPEN_LOCK:
        got = _OPEN.get(key)
        if got is not None and got[0] == stamp:
            return got[1]
    reader = make(Path(path))
    with _OPEN_LOCK:
        old = _OPEN.get(key)
        _OPEN[key] = (stamp, reader)
    if old is not None and hasattr(old[1], "close"):
        old[1].close()
    return reader


# --------------------------------------------------------------------------- names


def is_twobit(path: Path) -> bool:
    return Path(path).name.lower().endswith(TWOBIT_SUFFIXES)


def gzip_kind(path: Path) -> str | None:
    """'bgzf' for a bgzip file, 'gzip' for plain gzip, None when not compressed."""
    try:
        with open(path, "rb") as fh:
            head = fh.read(18)
    except OSError:
        return None
    if len(head) < 4 or head[:2] != b"\x1f\x8b":
        return None
    # bgzip: FEXTRA set and a 'BC' subfield holding the block size
    if head[3] & 4 and len(head) >= 18 and head[12:14] == b"BC":
        return "bgzf"
    return "gzip"


def is_bgzf(path: Path) -> bool:
    return gzip_kind(path) == "bgzf"


def is_plain_gzip(path: Path) -> bool:
    return gzip_kind(path) == "gzip"


def looks_like_fasta_gz(path: Path) -> bool:
    """A compressed FASTA by its name (genome.fa.gz, genome.fna.bgz…)."""
    return Path(path).name.lower().endswith(FASTA_GZ_SUFFIXES)


# --------------------------------------------------------------------------- .2bit


class TwoBitReader:
    """A UCSC .2bit file (versions 0 and 1, either byte order). Bases come back in
    upper case, with N where the file has blocks of unknown bases."""

    _DECODE = None

    def __init__(self, path: Path, source=None) -> None:
        self.path = Path(path)
        self._src = source or _Source(self.path)
        head = self._src.read(0, 16)
        if len(head) < 16:
            raise ValueError(f"{self.path.name} is not a .2bit file")
        for end in ("<", ">"):
            magic, version, count, _r = struct.unpack(end + "IIII", head)
            if magic == _TWOBIT_MAGIC:
                break
        else:
            raise ValueError(f"{self.path.name} is not a .2bit file")
        if version not in (0, 1):
            raise ValueError(f"{self.path.name}: .2bit version {version} is not supported")
        self._end = end
        off_size = 8 if version == 1 else 4
        # the index: name size, name, offset; read in one go (it is small)
        guess = 16 + count * (1 + 64 + off_size)
        raw = self._src.read(16, guess)
        self._offsets: dict[str, int] = {}
        p = 0
        for _i in range(count):
            if p >= len(raw):
                raw += self._src.read(16 + len(raw), 1 << 20)
            n = raw[p]
            while p + 1 + n + off_size > len(raw):
                more = self._src.read(16 + len(raw), 1 << 20)
                if not more:
                    raise ValueError(f"{self.path.name}: the .2bit index is cut short")
                raw += more
            name = raw[p + 1:p + 1 + n].decode(errors="replace")
            (off,) = struct.unpack(end + ("Q" if off_size == 8 else "I"),
                                   raw[p + 1 + n:p + 1 + n + off_size])
            self._offsets[name] = off
            p += 1 + n + off_size
        self._lengths: dict[str, int] = {}
        self._records: dict = {}
        self._lock = threading.Lock()

    def close(self) -> None:
        if hasattr(self._src, "close"):
            self._src.close()

    def names(self) -> list[str]:
        return list(self._offsets)

    def length(self, name: str) -> int:
        got = self._lengths.get(name)
        if got is None:
            (got,) = struct.unpack(self._end + "I", self._src.read(self._offsets[name], 4))
            self._lengths[name] = got
        return got

    def lengths(self) -> dict[str, int]:
        return {n: self.length(n) for n in self._offsets}

    def _record(self, name: str):
        """(length, N block starts, N block ends, offset of the packed bases)."""
        with self._lock:
            got = self._records.get(name)
        if got is not None:
            return got
        e = self._end
        off = self._offsets[name]
        size, n_count = struct.unpack(e + "II", self._src.read(off, 8))
        p = off + 8
        raw = self._src.read(p, 8 * n_count)
        n_starts = np.frombuffer(raw[:4 * n_count], dtype=e + "u4").astype(np.int64)
        n_sizes = np.frombuffer(raw[4 * n_count:], dtype=e + "u4").astype(np.int64)
        p += 8 * n_count
        (m_count,) = struct.unpack(e + "I", self._src.read(p, 4))
        p += 4 + 8 * m_count + 4               # mask blocks (case only) + reserved
        order = np.argsort(n_starts, kind="stable")
        got = (size, n_starts[order], n_starts[order] + n_sizes[order], p)
        with self._lock:
            self._records[name] = got
            self._lengths[name] = size
        return got

    @classmethod
    def _table(cls) -> np.ndarray:
        if cls._DECODE is None:
            letters = np.frombuffer(b"TCAG", dtype=np.uint8)
            codes = np.arange(256, dtype=np.uint8)
            cls._DECODE = np.stack([letters[(codes >> s) & 3] for s in (6, 4, 2, 0)],
                                   axis=1)
        return cls._DECODE

    def fetch(self, name: str, start: int = 0, end: int | None = None) -> str:
        size, ns, ne, data_off = self._record(name)
        end = size if end is None else min(int(end), size)
        start = max(0, int(start))
        if end <= start:
            return ""
        b0, b1 = start // 4, (end - 1) // 4 + 1
        packed = np.frombuffer(self._src.read(data_off + b0, b1 - b0), dtype=np.uint8)
        bases = self._table()[packed].reshape(-1)
        out = bases[start - 4 * b0:end - 4 * b0].copy()
        if len(ns):
            lo = int(np.searchsorted(ne, start, side="right"))
            for s, e in zip(ns[lo:].tolist(), ne[lo:].tolist()):
                if s >= end:
                    break
                a, b = max(s, start), min(e, end)
                if b > a:
                    out[a - start:b - start] = ord("N")
        return out.tobytes().decode("ascii")


def open_twobit(path: Path) -> TwoBitReader:
    reader = _cached("2bit", path, TwoBitReader)
    if not reader._lengths:
        from .web_genome import known_sizes

        reader._lengths.update(known_sizes(path) or {})   # a web .2bit: kept beside it
    return reader


# --------------------------------------------------------------------------- bgzip


def gzi_path(path: Path) -> Path:
    path = Path(path)
    return path.with_name(path.name + ".gzi")


def bgzf_blocks(path: Path, cancel=None, progress=None) -> list[tuple[int, int]]:
    """(compressed offset, uncompressed offset) of every block, from the block
    headers alone (nothing is inflated)."""
    out: list[tuple[int, int]] = []
    total = Path(path).stat().st_size
    with open(path, "rb") as fh:
        c = u = 0
        k = 0
        while True:
            head = fh.read(18)
            if len(head) < 18:
                break
            if head[:2] != b"\x1f\x8b" or head[12:14] != b"BC":
                raise ValueError(f"{Path(path).name} is not a bgzip file")
            (bsize,) = struct.unpack("<H", head[16:18])
            fh.seek(c + bsize + 1 - 4)
            (isize,) = struct.unpack("<I", fh.read(4))
            out.append((c, u))
            c += bsize + 1
            u += isize
            fh.seek(c)
            k += 1
            if k % 4096 == 0:
                if cancel is not None and cancel():
                    from .genome_tracks import IndexCancelled

                    raise IndexCancelled("Indexing cancelled.")
                if progress is not None:
                    progress(c, total)
    return out


def write_gzi(path: Path, blocks: list[tuple[int, int]]) -> None:
    """``<file>.gzi`` as ``bgzip -r`` writes it (every block but the first)."""
    rest = [b for b in blocks if b != (0, 0)]
    data = struct.pack("<Q", len(rest)) + b"".join(struct.pack("<QQ", c, u) for c, u in rest)
    gzi_path(path).write_bytes(data)


def read_gzi(path: Path) -> list[tuple[int, int]]:
    raw = gzi_path(path).read_bytes()
    (n,) = struct.unpack("<Q", raw[:8])
    arr = np.frombuffer(raw, dtype="<u8", count=2 * n, offset=8).reshape(-1, 2)
    return [(0, 0)] + [(int(c), int(u)) for c, u in arr]


def gzi_is_current(path: Path) -> bool:
    g = gzi_path(path)
    try:
        return g.is_file() and g.stat().st_mtime >= Path(path).stat().st_mtime
    except OSError:
        return False


class BgzfReader:
    """Bytes of a bgzip file by uncompressed offset (blocks found with its .gzi)."""

    def __init__(self, path: Path, source=None, blocks=None) -> None:
        self.path = Path(path)
        self._src = source or _Source(self.path)
        if blocks is None:
            blocks = read_gzi(self.path) if gzi_is_current(self.path) else \
                bgzf_blocks(self.path)
        self._c = [c for c, _u in blocks]
        self._u = [u for _c, u in blocks]
        self._cache: dict[int, bytes] = {}
        self._lock = threading.Lock()

    def close(self) -> None:
        if hasattr(self._src, "close"):
            self._src.close()

    def _block(self, i: int) -> bytes:
        with self._lock:
            got = self._cache.get(i)
        if got is not None:
            return got
        c0 = self._c[i]
        head = self._src.read(c0, 18)
        (bsize,) = struct.unpack("<H", head[16:18])
        raw = self._src.read(c0, bsize + 1)
        (xlen,) = struct.unpack("<H", raw[10:12])
        got = zlib.decompress(raw[12 + xlen:-8], -15)
        with self._lock:
            while len(self._cache) > 64:
                self._cache.pop(next(iter(self._cache)))
            self._cache[i] = got
        return got

    def read(self, off: int, size: int) -> bytes:
        """``size`` bytes of text from uncompressed offset ``off``."""
        if size <= 0:
            return b""
        i = max(0, bisect_right(self._u, off) - 1)
        parts = []
        need = size
        pos = off - self._u[i]
        while need > 0 and i < len(self._c):
            data = self._block(i)
            piece = data[pos:pos + need]
            parts.append(piece)
            need -= len(piece)
            pos = 0
            i += 1
        return b"".join(parts)


def open_bgzf(path: Path) -> BgzfReader:
    return _cached("bgzf", path, BgzfReader)


def ensure_gzi(path: Path, cancel=None, progress=None) -> None:
    """Write ``<file>.gzi`` when it is missing or older than the file (when the
    folder can be written; the blocks are found again on each open otherwise)."""
    if gzi_is_current(path):
        return
    blocks = bgzf_blocks(path, cancel=cancel, progress=progress)
    try:
        write_gzi(path, blocks)
    except OSError:
        pass


class _CountingReader:
    """A raw file whose position is read for progress while gzip inflates it."""

    def __init__(self, fh) -> None:
        self._fh = fh
        self.pos = 0

    def read(self, n=-1):
        got = self._fh.read(n)
        self.pos += len(got)
        return got

    def __getattr__(self, name):
        return getattr(self._fh, name)


def iter_text_lines(path: Path):
    """(lines of a bgzip file, a function giving the compressed bytes read so far)."""
    raw = open(path, "rb")
    counter = _CountingReader(raw)
    gz = gzip.GzipFile(fileobj=counter, mode="rb")

    def lines():
        try:
            yield from gz
        finally:
            gz.close()
            raw.close()

    return lines(), (lambda: counter.pos)


# --------------------------------------------------------------------------- copies


def bgzip_copy_path(path: Path) -> Path:
    """genome.fa.gz → genome.bgzip.fa.gz (beside it)."""
    path = Path(path)
    name = path.name
    low = name.lower()
    for s in FASTA_SUFFIXES:
        for z in (".gz", ".bgz"):
            if low.endswith(s + z):
                return path.with_name(name[:-len(s + z)] + ".bgzip" + s + ".gz")
    return path.with_name(name + ".bgzip.gz")


def plain_copy_path(path: Path) -> Path:
    """genome.fa.gz → genome.fa (beside it)."""
    path = Path(path)
    name = path.name
    for z in (".gz", ".bgz"):
        if name.lower().endswith(z):
            return path.with_name(name[:-len(z)])
    return path.with_name(name + ".fa")


def _bgzf_block(data: bytes, level: int = 6) -> bytes:
    comp = zlib.compressobj(level, zlib.DEFLATED, -15)
    body = comp.compress(data) + comp.flush()
    bsize = len(body) + 25
    head = (b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
            + struct.pack("<H", bsize))
    return head + body + struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data))


def _copy_text(src: Path, write, progress=None, cancel=None) -> None:
    total = max(1, Path(src).stat().st_size)
    raw = open(src, "rb")
    counter = _CountingReader(raw)
    try:
        with gzip.GzipFile(fileobj=counter, mode="rb") as gz:
            while True:
                if cancel is not None and cancel():
                    from .genome_tracks import IndexCancelled

                    raise IndexCancelled("Cancelled.")
                chunk = gz.read(_BGZF_MAX_IN * 16)
                if not chunk:
                    break
                write(chunk)
                if progress is not None:
                    progress(min(counter.pos, total), total)
    finally:
        raw.close()


def make_bgzip_copy(src: Path, dst: Path | None = None, progress=None,
                    cancel=None) -> Path:
    """A bgzip copy of a gzip (or plain) file, with its .gzi. Written under a
    temporary name and renamed at the end, so a cancelled copy leaves nothing."""
    src = Path(src)
    dst = Path(dst) if dst else bgzip_copy_path(src)
    tmp = dst.with_name(dst.name + ".part")
    blocks: list[tuple[int, int]] = []
    pos = {"c": 0, "u": 0}
    pending = bytearray()
    with open(tmp, "wb") as out:

        def flush(data: bytes) -> None:
            blk = _bgzf_block(data)
            blocks.append((pos["c"], pos["u"]))
            out.write(blk)
            pos["c"] += len(blk)
            pos["u"] += len(data)

        def write(chunk: bytes) -> None:
            pending.extend(chunk)
            while len(pending) >= _BGZF_MAX_IN:
                flush(bytes(pending[:_BGZF_MAX_IN]))
                del pending[:_BGZF_MAX_IN]

        try:
            if gzip_kind(src) is None:
                total = max(1, src.stat().st_size)
                with open(src, "rb") as fh:
                    while True:
                        if cancel is not None and cancel():
                            from .genome_tracks import IndexCancelled

                            raise IndexCancelled("Cancelled.")
                        chunk = fh.read(_BGZF_MAX_IN * 16)
                        if not chunk:
                            break
                        write(chunk)
                        if progress is not None:
                            progress(fh.tell(), total)
            else:
                _copy_text(src, write, progress, cancel)
            if pending:
                flush(bytes(pending))
            out.write(_BGZF_EOF)
        except BaseException:
            out.close()
            try:
                tmp.unlink()
            except OSError:
                pass
            raise
    tmp.replace(dst)
    try:
        write_gzi(dst, blocks)
    except OSError:
        pass
    return dst


def make_plain_copy(src: Path, dst: Path | None = None, progress=None,
                    cancel=None) -> Path:
    """The uncompressed text of a gzip file, beside it."""
    src = Path(src)
    dst = Path(dst) if dst else plain_copy_path(src)
    tmp = dst.with_name(dst.name + ".part")
    try:
        with open(tmp, "wb") as out:
            _copy_text(src, out.write, progress, cancel)
    except BaseException:
        try:
            tmp.unlink()
        except OSError:
            pass
        raise
    tmp.replace(dst)
    return dst


def copy_is_current(src: Path, dst: Path) -> bool:
    try:
        return Path(dst).is_file() and Path(dst).stat().st_mtime >= Path(src).stat().st_mtime
    except OSError:
        return False
