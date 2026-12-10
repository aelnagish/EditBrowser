"""Genomes from the web, read in pieces the way IGV and JBrowse read them.

A .2bit, or a FASTA (plain or bgzip) with its ``.fai`` (and ``.gzi``) on the server,
is not downloaded whole: it gets a sparse mirror in the web cache (see
``web_files``). Opening reads the header and the index only (a few kB to a few
MB); bases are fetched when something reads them, by HTTP range requests, and
stay in the cache for next time.

* .2bit: the sequence list is in the header; the lengths come from the server's
  ``chrom.sizes`` when there is one (UCSC bigZips and GenArk have it), otherwise
  from each record's first bytes. They are kept beside the mirror (``.sizes``).
* FASTA + ``.fai`` and bgzip FASTA + ``.fai`` + ``.gzi``: the index files are
  downloaded beside the mirror under the names the readers look for.
* Anything else (a plain FASTA without ``.fai``, a plain-gzip FASTA such as
  UCSC's hg38.fa.gz, a server that does not send parts of files) is downloaded
  whole, as before (``web_files.download_genome``).

Reads go through the mirror from ``seq_files._Source`` (2bit, bgzip) and
``genome_tracks.fetch_sequence`` (plain FASTA), so nothing ever reads the holes of
a sparse file. They wait for the network; the genome browser loads a
chromosome's bases in the background (``widgets.web_open.web_sequence_later``) so
the window does not wait for them.

Bases are fetched only where they are looked at (``PartRef``), the way IGV and
JBrowse do it: a wide view fetches none; a view of 2 Mb or less fetches its blocks
and a little either side; anything that reads a stretch it does not have yet asks
for it. A whole chromosome is never fetched just because it was opened.
"""

from __future__ import annotations

import os
import struct
import urllib.parse
from bisect import bisect_right
from pathlib import Path
from typing import Callable

from . import web_files as wf

SIZES_SUFFIX = ".sizes"
FASTA_ENDINGS = (".fa", ".fasta", ".fna", ".fas", ".faa", ".ffn", ".mfa", ".seq")

class _Whole(wf.WebError):
    """This genome can only be downloaded whole (the reason is the message)."""

# --------------------------------------------------------------------------- kinds

def _bare_name(url: str) -> str:
    return wf.url_name(url).lower()

def piece_kind(url: str) -> str | None:
    """'2bit', 'fasta' or 'bgzf' for addresses that may be read in pieces."""
    n = _bare_name(url)
    if n.endswith(".2bit"):
        return "2bit"
    if n.endswith((".gz", ".bgz")):
        stem = n.rsplit(".", 1)[0]
        return "bgzf" if stem.endswith(FASTA_ENDINGS) else None
    if n.endswith(FASTA_ENDINGS):
        return "fasta"
    return None

def _with_suffix(url: str, suffix: str) -> str:
    parts = urllib.parse.urlsplit(wf.as_url(url))
    return parts._replace(path=parts.path + suffix).geturl()

def _replace_end(url: str, old: str, new: str) -> str | None:
    parts = urllib.parse.urlsplit(wf.as_url(url))
    if not parts.path.lower().endswith(old):
        return None
    return parts._replace(path=parts.path[:len(parts.path) - len(old)] + new).geturl()

# --------------------------------------------------------------------------- opening

def open_genome(url: str, *, progress: Callable[[str, float], None] | None = None,
                cancel: Callable[[], bool] | None = None) -> Path:
    """The local path of a web genome: a mirror read in pieces when the file allows
    it, otherwise the whole download (reused when it was downloaded before)."""
    url = wf.as_url(url)
    whole = wf.genome_path(url)
    if whole.is_file() and wf._load_meta(whole) is not None:  # noqa: SLF001
        return whole                      # downloaded whole earlier: all local
    kind = piece_kind(url)
    if kind is not None:
        try:
            return _open_in_pieces(url, kind, progress, cancel)
        except _Whole as why:
            if progress is not None:
                progress(f"{why} Downloading the whole genome…", 0.0)
    return wf.download_genome(url, progress=progress, cancel=cancel)

def _open_in_pieces(url, kind, progress, cancel) -> Path:
    if progress is not None:
        progress("Asking the server…", 0.02)
    info = wf.probe(url)
    if info["size"] is None or not info["ranges"]:
        raise _Whole("The server does not send parts of this file.")
    if kind != "2bit":
        # the index must be there before the mirror is worth making
        need = [".fai"] + ([".gzi"] if kind == "bgzf" else [])
        for suffix in need:
            try:
                got = wf.probe(_with_suffix(url, suffix))
            except wf.WebError as exc:
                if exc.kind in ("missing", "refused") or "HTTP 4" in exc.detail:
                    raise _Whole(f"No {suffix} index on the server.") from exc
                raise
            if not got.get("size"):
                raise _Whole(f"No {suffix} index on the server.")
    m = wf.open_mirror(url, "genome", progress=progress, cancel=cancel)
    if kind == "2bit":
        if progress is not None:
            progress("Reading the sequence list…", 0.7)
        _twobit_sizes(m, url, cancel)
    else:
        if kind == "bgzf":
            from . import seq_files as sf

            if sf.gzip_kind(m.path) != "bgzf":
                raise _Whole("The file is compressed with plain gzip.")
        if progress is not None:
            progress("Downloading the index…", 0.7)
        made = float(m.meta.get("made") or 0)
        for suffix in [".fai"] + ([".gzi"] if kind == "bgzf" else []):
            dest = m.path.with_name(m.path.name + suffix)
            try:
                fresh = dest.is_file() and dest.stat().st_size > 0 \
                    and dest.stat().st_mtime >= made
            except OSError:
                fresh = False
            if not fresh:
                wf.download(_with_suffix(url, suffix), dest, cancel=cancel)
                _newer_than(dest, made)
    m.flush()
    if progress is not None:
        progress("Ready", 1.0)
    return m.path

def _newer_than(path: Path, made: float) -> None:
    """Index files must not look older than the mirror (readers check)."""
    try:
        st = path.stat()
        if st.st_mtime < made + 1:
            os.utime(path, (st.st_atime, made + 1))
    except OSError:
        pass

# --------------------------------------------------------------------------- .2bit sizes

def sizes_path(path: Path) -> Path:
    path = Path(path)
    return path.with_name(path.name + SIZES_SUFFIX)

def known_sizes(path) -> dict[str, int] | None:
    """Sequence lengths of a web .2bit (from ``<mirror>.sizes``), else None."""
    p = sizes_path(Path(path))
    try:
        text = p.read_text(encoding="utf-8")
    except OSError:
        return None
    out: dict[str, int] = {}
    for line in text.splitlines():
        c = line.split("\t")
        if len(c) >= 2 and c[1].strip().isdigit():
            out[c[0]] = int(c[1])
    return out or None

def _sizes_candidates(url: str) -> list[str]:
    out = []
    for new in (".chrom.sizes", ".chrom.sizes.txt"):
        u = _replace_end(url, ".2bit", new)
        if u:
            out.append(u)
    return out

def _parse_sizes(text: str) -> dict[str, int]:
    out: dict[str, int] = {}
    for line in text.splitlines():
        c = line.split()
        if len(c) >= 2 and c[1].isdigit():
            out[c[0]] = int(c[1])
    return out

def _twobit_sizes(m: wf.Mirror, url: str, cancel) -> dict[str, int]:
    from . import seq_files as sf

    made = float(m.meta.get("made") or 0)
    dest = sizes_path(m.path)
    have = known_sizes(m.path)
    try:
        if have and dest.stat().st_mtime >= made:
            return have
    except OSError:
        pass
    reader = sf.TwoBitReader(m.path, source=MirrorSource(m))
    names = reader.names()
    sizes: dict[str, int] | None = None
    for cand in _sizes_candidates(url):
        if cancel is not None and cancel():
            raise wf.WebError("Cancelled.")
        try:
            got = _parse_sizes(wf.fetch_text(cand))
        except wf.WebError:
            continue
        if got and all(n in got for n in names):
            sizes = {n: got[n] for n in names}
            break
    if sizes is None:
        # each record starts with its length: fetch those bytes (small pieces)
        offs = reader._offsets  # noqa: SLF001
        m.ensure([(o, o + 4) for o in offs.values()], wait=True, min_fetch=wf.BLOCK)
        end = "<" if reader._end == "<" else ">"  # noqa: SLF001
        sizes = {}
        with open(m.path, "rb") as fh:
            for n, o in offs.items():
                fh.seek(o)
                (sizes[n],) = struct.unpack(end + "I", fh.read(4))
    tmp = dest.with_name(dest.name + ".tmp")
    tmp.write_text("".join(f"{n}\t{ln}\n" for n, ln in sizes.items()), encoding="utf-8")
    os.replace(tmp, dest)
    _newer_than(dest, made)
    return sizes

# --------------------------------------------------------------------------- reading

class MirrorSource:
    """``seq_files`` byte source over a web mirror (waits for the network)."""

    def __init__(self, mirror: wf.Mirror) -> None:
        self.m = mirror
        self.path = mirror.path

    def read(self, off: int, size: int) -> bytes:
        return self.m.read(off, size, wait=True)

    def size(self) -> int:
        return self.m.size

    def close(self) -> None:
        pass

def mirror_of(path) -> wf.Mirror | None:
    """The mirror behind a web genome read in pieces (None for anything else,
    including a genome that was downloaded whole)."""
    if path is None:
        return None
    try:
        if not wf.is_web_path(path) or wf.is_url(path):
            return None
        return wf.mirror_for(path)
    except Exception:  # noqa: BLE001
        return None

def source_for(path) -> MirrorSource | None:
    m = mirror_of(path)
    return MirrorSource(m) if m is not None else None

def read_bytes(path, offset: int, size: int) -> bytes | None:
    """Bytes of a plain web FASTA (None when ``path`` is not one)."""
    m = mirror_of(path)
    if m is None:
        return None
    return m.read(offset, size, wait=True)

def is_web_genome(path) -> bool:
    return mirror_of(path) is not None

def byte_span(path, entry) -> tuple[int, int] | None:
    """File bytes holding one sequence (``entry``: a genome_tracks.FaiEntry)."""
    from . import seq_files as sf

    m = mirror_of(path)
    if m is None:
        return None
    name = Path(path).name.lower()
    if name.endswith(".2bit"):
        r = sf.open_twobit(Path(path))
        offs = sorted(r._offsets.values())  # noqa: SLF001
        a = r._offsets[entry.name]  # noqa: SLF001
        i = bisect_right(offs, a)
        return a, (offs[i] if i < len(offs) else m.size)
    if entry.line_bases <= 0:
        return entry.offset, entry.offset
    rows = -(-entry.length // entry.line_bases)
    a, b = entry.offset, entry.offset + rows * entry.line_bytes
    if name.endswith((".gz", ".bgz")):
        blocks = sf.read_gzi(Path(path)) if sf.gzi_is_current(Path(path)) else None
        if not blocks:
            return 0, m.size
        us = [u for _c, u in blocks]
        cs = [c for c, _u in blocks]
        i = max(0, bisect_right(us, a) - 1)
        j = bisect_right(us, b)
        return cs[i], (cs[j] if j < len(cs) else m.size)
    return a, b

def sequence_is_local(path, entry) -> bool:
    """True when the bytes of ``entry`` are in the cache (reading them is quick)."""
    m = mirror_of(path)
    if m is None:
        return True
    try:
        span = byte_span(path, entry)
    except Exception:  # noqa: BLE001 - a 2bit header not fetched yet
        return False
    return span is None or m.have(*span)

def missing_bytes(path) -> int:
    """Bytes of a web genome not in the cache yet (0 for a local genome)."""
    m = mirror_of(path)
    if m is None or m.complete:
        return 0
    return max(0, m.size - m.fetched_bytes())

def fetch_all(path, progress=None, cancel=None) -> None:
    """The whole genome into the cache (for work that reads every base)."""
    m = mirror_of(path)
    if m is not None and not m.complete:
        m.ensure_all(progress=progress, cancel=cancel)

_MB = 1024 * 1024

def size_text(n: int) -> str:
    return f"{n / 1e9:.1f} GB" if n >= 1e9 else f"{max(1, round(n / _MB))} MB"


# --------------------------------------------------------------------------- bases in parts

PART_BLOCK = 1 << 16          # bases are fetched in blocks of 64 kb
PART_ASK_MAX = 2_000_000      # a read of a longer stretch does not fetch it by itself


class PartRef(str):
    """A chromosome of a web genome whose bases come block by block. It is a full
    length ``str`` (so everything that reads a reference reads it as usual); bases
    not fetched yet read as N, which read differences and checks skip. Reading a
    stretch that is not here yet asks ``want(start, end)`` for it, so it comes."""

    def __new__(cls, text: str, known=frozenset(), want=None):
        s = super().__new__(cls, text)
        s.known = frozenset(known)
        s.want = want
        return s

    @property
    def n_blocks(self) -> int:
        return (len(self) + PART_BLOCK - 1) // PART_BLOCK

    @property
    def complete(self) -> bool:
        return len(self.known) >= self.n_blocks

    def is_known(self, start: int, end: int) -> bool:
        if end <= start:
            return True
        k = self.known
        return all(i in k for i in range(max(0, start) // PART_BLOCK,
                                         (min(end, len(self)) - 1) // PART_BLOCK + 1))

    def upper(self) -> str:          # already upper case (fetch_sequence, N)
        return self

    def __getitem__(self, key):
        out = str.__getitem__(self, key)
        want = self.want
        if want is not None and len(self.known) < self.n_blocks:
            try:
                if isinstance(key, slice):
                    a, b, _step = key.indices(len(self))
                else:
                    a = key + len(self) if key < 0 else key
                    b = a + 1
                if 0 < b - a <= PART_ASK_MAX and not self.is_known(a, b):
                    want(a, b)
            except Exception:  # noqa: BLE001 - a read never fails for this
                pass
        return out

    def __reduce__(self):            # copies and pickles are plain text
        return (str, (str(self),))

