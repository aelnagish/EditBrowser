"""Region reads of bgzipped text files (VCF, GFF, GTF, BED, bedMethyl) through their
tabix (.tbi) or CSI index, without pysam.

pysam does not install on Windows. Where it is installed it is still used (the
results there stay as they were); elsewhere ``open_tabix`` returns this reader, which
has the small part of ``pysam.TabixFile`` the app uses: ``contigs``, ``header`` and
``fetch(contig, start, end)`` giving the lines (without their newline) that overlap
[start, end) (0-based, end excluded), in file order.

The index layouts are the ones in the SAM/tabix specification: a .tbi is a BGZF file
"TBI\\1" with the tabix settings, the sequence names and a binning + linear index per
sequence; a .csi ("CSI\\1") has its own min_shift / depth, the tabix settings in its
aux block, and a lowest offset per bin instead of the linear index.
"""

from __future__ import annotations

import gzip
import struct
import threading
import zlib
from pathlib import Path

_META_LINES = 2000          # header lines read at most (a VCF header is a few hundred)


def tabix_index_of(path: Path) -> Path | None:
    """The .tbi / .csi beside ``path``, or None."""
    path = Path(path)
    for end in (".tbi", ".csi"):
        p = path.with_name(path.name + end)
        if p.is_file():
            return p
    return None


def open_tabix(path: Path, index: Path | None = None):
    """``pysam.TabixFile`` when pysam is installed, else a ``TabixFile`` (raises
    OSError / ValueError as pysam does)."""
    try:
        import pysam
    except Exception:  # noqa: BLE001 - missing (Windows) or a broken build
        pysam = None
    if pysam is not None:
        return pysam.TabixFile(str(path), index=str(index) if index else None)
    return TabixFile(path, index)


def _reg2bins(beg: int, end: int, min_shift: int, depth: int) -> list[int]:
    """Bins that may hold records overlapping [beg, end) (hts_reg2bins)."""
    out: list[int] = []
    end = max(beg + 1, end) - 1
    s = min_shift + depth * 3
    t = 0
    for level in range(depth + 1):
        b = t + (beg >> s)
        e = t + (end >> s)
        out.extend(range(b, e + 1))
        s -= 3
        t += 1 << (level * 3)
    return out


class _Index:
    """A parsed .tbi / .csi."""

    def __init__(self, path: Path) -> None:
        raw = Path(path).read_bytes()
        if raw[:2] == b"\x1f\x8b":
            raw = gzip.decompress(raw)
        magic = raw[:4]
        p = 4
        if magic == b"TBI\x01":
            self.min_shift, self.depth = 14, 5
            (n_ref,) = struct.unpack_from("<i", raw, p)
            p += 4
            p = self._settings(raw, p)
            csi = False
        elif magic == b"CSI\x01":
            self.min_shift, self.depth, l_aux = struct.unpack_from("<iii", raw, p)
            p += 12
            aux_end = p + l_aux
            if l_aux >= 28:
                self._settings(raw, p)
            else:                               # a CSI without tabix settings
                self.fmt, self.col_seq, self.col_beg, self.col_end = 0, 1, 2, 3
                self.meta, self.skip, self.names = "#", 0, []
            p = aux_end
            (n_ref,) = struct.unpack_from("<i", raw, p)
            p += 4
            csi = True
        else:
            raise ValueError("not a tabix or CSI index")
        self.bins: list[dict[int, list[tuple[int, int]]]] = []
        self.loff: list[dict[int, int]] = []       # CSI: lowest offset per bin
        self.linear: list[list[int]] = []          # TBI: 16 kb linear index
        for _ in range(n_ref):
            (n_bin,) = struct.unpack_from("<i", raw, p)
            p += 4
            bins: dict[int, list[tuple[int, int]]] = {}
            loff: dict[int, int] = {}
            for _b in range(n_bin):
                if csi:
                    b, lo, n_chunk = struct.unpack_from("<IQi", raw, p)
                    p += 16
                    loff[b] = lo
                else:
                    b, n_chunk = struct.unpack_from("<Ii", raw, p)
                    p += 8
                chunks = [struct.unpack_from("<QQ", raw, p + 16 * k) for k in range(n_chunk)]
                p += 16 * n_chunk
                bins[b] = chunks
            self.bins.append(bins)
            self.loff.append(loff)
            if csi:
                self.linear.append([])
            else:
                (n_intv,) = struct.unpack_from("<i", raw, p)
                p += 4
                self.linear.append(list(struct.unpack_from(f"<{n_intv}Q", raw, p)))
                p += 8 * n_intv
        self.tid = {n: i for i, n in enumerate(self.names)}

    def _settings(self, raw: bytes, p: int) -> int:
        (self.fmt, self.col_seq, self.col_beg, self.col_end, meta, self.skip,
         l_nm) = struct.unpack_from("<iiiiiii", raw, p)
        p += 28
        self.meta = chr(meta) if meta else ""
        self.names = [n.decode("utf-8", "replace")
                      for n in raw[p:p + l_nm].split(b"\0") if n]
        return p + l_nm

    def chunks(self, tid: int, beg: int, end: int) -> list[tuple[int, int]]:
        """Merged (start, end) virtual offsets that may hold [beg, end)."""
        bins = self.bins[tid]
        end = min(end, 1 << (self.min_shift + 3 * self.depth))
        beg = min(beg, end - 1)
        if self.linear[tid]:
            lin = self.linear[tid]
            i = min(beg >> 14, len(lin) - 1)
            min_off = lin[i] if i >= 0 else 0
        else:
            min_off = 0
        got = []
        for b in _reg2bins(beg, end, self.min_shift, self.depth):
            if b not in bins:
                continue
            for s, e in bins[b]:
                if e > min_off:
                    got.append((max(s, min_off), e))
        got.sort()
        merged: list[tuple[int, int]] = []
        for s, e in got:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        return merged


class _Bgzf:
    """Blocks of a BGZF file by their file offset (a few kept)."""

    def __init__(self, path: Path) -> None:
        self._fh = open(path, "rb")             # noqa: SIM115 - closed in close()
        self._cache: dict[int, tuple[bytes, int]] = {}

    def close(self) -> None:
        self._fh.close()

    def block(self, coff: int) -> tuple[bytes, int]:
        """(data, file offset of the next block) of the block at ``coff``."""
        got = self._cache.get(coff)
        if got is not None:
            return got
        self._fh.seek(coff)
        head = self._fh.read(18)
        if len(head) < 18:
            return b"", coff
        if head[:4] != b"\x1f\x8b\x08\x04":
            raise ValueError("not a BGZF file (compress it with bgzip)")
        (xlen,) = struct.unpack_from("<H", head, 10)
        bsize = None
        extra = head[12:18] + self._fh.read(max(0, xlen - 6))
        q = 0
        while q + 4 <= len(extra):
            si1, si2, slen = extra[q], extra[q + 1], struct.unpack_from("<H", extra, q + 2)[0]
            if si1 == 66 and si2 == 67:
                (bsize,) = struct.unpack_from("<H", extra, q + 4)
            q += 4 + slen
        if bsize is None:
            raise ValueError("not a BGZF file (compress it with bgzip)")
        self._fh.seek(coff)
        member = self._fh.read(bsize + 1)
        data = zlib.decompress(member[12 + xlen:-8], -15) if len(member) > 26 + xlen else b""
        if len(self._cache) > 64:
            self._cache.clear()
        got = self._cache[coff] = (data, coff + bsize + 1)
        return got

    def lines(self, start: int, stop: int):
        """Lines (bytes, no newline) starting at virtual offset ``start`` up to the
        line that starts at or after ``stop``."""
        coff, uoff = start >> 16, start & 0xFFFF
        pending = b""
        while True:
            data, nxt = self.block(coff)
            if not data and nxt == coff:            # end of file
                if pending:
                    yield pending
                return
            pos = uoff
            while True:
                if not pending and ((coff << 16) | pos) >= stop:
                    return
                nl = data.find(b"\n", pos)
                if nl < 0:
                    pending += data[pos:]
                    break
                line = pending + data[pos:nl]
                pending = b""
                pos = nl + 1
                yield line.rstrip(b"\r")
            coff, uoff = nxt, 0


class TabixFile:
    """The part of ``pysam.TabixFile`` the app uses, read with the standard library."""

    def __init__(self, path, index=None) -> None:
        self.path = Path(path)
        ix = Path(index) if index else tabix_index_of(self.path)
        if ix is None:
            raise OSError(f"{self.path.name} has no index (.tbi / .csi)")
        try:
            self._ix = _Index(ix)
        except (struct.error, zlib.error, EOFError) as exc:
            raise ValueError(f"cannot read the index {ix.name}: {exc}") from exc
        self._bgzf = _Bgzf(self.path)
        self._lock = threading.Lock()
        self._header: list[str] | None = None

    @property
    def contigs(self) -> list[str]:
        return list(self._ix.names)

    @property
    def header(self) -> list[str]:
        """The meta lines at the top of the file (``#...``)."""
        if self._header is None:
            out: list[str] = []
            meta = self._ix.meta or "#"
            with self._lock:
                for k, line in enumerate(self._bgzf.lines(0, 1 << 62)):
                    text = line.decode("utf-8", "replace")
                    if k >= _META_LINES or not text.startswith(meta):
                        break
                    out.append(text)
            self._header = out
        return self._header

    def close(self) -> None:
        self._bgzf.close()

    def _interval(self, cols: list[str]) -> tuple[int, int] | None:
        ix = self._ix
        try:
            beg = int(cols[ix.col_beg - 1])
        except (IndexError, ValueError):
            return None
        zero_based = bool(ix.fmt & 0x10000)
        if not zero_based:
            beg -= 1
        fmt = ix.fmt & 0xFFFF
        end = beg + 1
        if fmt == 2:                                    # VCF: REF length, or INFO END=
            ref = cols[3] if len(cols) > 3 else "N"
            end = beg + max(1, len(ref))
            if len(cols) > 7 and "END=" in cols[7]:
                for kv in cols[7].split(";"):
                    if kv.startswith("END="):
                        try:
                            end = max(end, int(kv[4:]))
                        except ValueError:
                            pass
                        break
        elif ix.col_end and ix.col_end != ix.col_beg:
            try:
                end = int(cols[ix.col_end - 1])
            except (IndexError, ValueError):
                end = beg + 1
        return beg, max(end, beg + 1)

    def fetch(self, contig=None, start=None, end=None, **_kw):
        """Lines overlapping [start, end) of ``contig`` (all of it without a range)."""
        if contig is None:
            raise ValueError("a sequence name is needed")
        tid = self._ix.tid.get(contig)
        if tid is None:
            # pysam raises ValueError for a name the index does not know
            raise ValueError(f"could not create iterator for region '{contig}'")
        beg = max(0, int(start or 0))
        stop = int(end) if end is not None else (1 << 29) * 4
        ix = self._ix
        meta = ix.meta
        col_seq = ix.col_seq - 1
        out: list[str] = []
        with self._lock:
            for c0, c1 in ix.chunks(tid, beg, stop):
                for raw in self._bgzf.lines(c0, c1):
                    text = raw.decode("utf-8", "replace")
                    if not text or (meta and text.startswith(meta)):
                        continue
                    cols = text.split("\t")
                    if len(cols) <= col_seq or cols[col_seq] != contig:
                        continue
                    iv = self._interval(cols)
                    if iv is None:
                        continue
                    if iv[0] >= stop:
                        break
                    if iv[1] > beg:
                        out.append(text)
        return iter(out)
