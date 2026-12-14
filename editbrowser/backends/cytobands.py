"""Chromosome bands (cytobands) for the overview bar above the tracks, drawn like an
ideogram: grey bands, a red pinched centromere (qian 2026-12-13).

Where the bands come from, first found wins:

- a band file beside the genome file on this computer: ``<genome>.cytoBand.txt``,
  ``<genome stem>.cytoBand.txt``, ``cytoBandIdeo.txt`` or ``cytoBand.txt`` (each may
  be ``.gz``), in UCSC's layout: chrom, start, end, name, stain;
- for a UCSC genome (opened from UCSC, or a genome file linked to one with Tracks ›
  Link to an online genome), UCSC's ``cytoBandIdeo.txt.gz``, fetched once in the
  background and kept in the web cache.

A genome with none (most non-model genomes) gets a plain rounded bar: bands are
never made up.
"""

from __future__ import annotations

import gzip
import re
import threading
from pathlib import Path

STAINS = ("gneg", "gpos25", "gpos33", "gpos50", "gpos66", "gpos75", "gpos100",
          "acen", "gvar", "stalk")

# chrom -> [(start, end, name, stain)], by file; None when the file has no bands
_parsed: dict[str, dict[str, list[tuple[int, int, str, str]]] | None] = {}
_fetching: set[str] = set()
_failed: set[str] = set()
_lock = threading.Lock()
_listeners: list = []


def parse(text: str) -> dict[str, list[tuple[int, int, str, str]]]:
    """UCSC cytoBand / cytoBandIdeo text: chrom -> bands by start. A sequence whose
    only "band" is one unnamed stretch (UCSC lists unplaced sequences that way)
    has no bands and is left out."""
    out: dict[str, list[tuple[int, int, str, str]]] = {}
    for line in text.splitlines():
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        parts = line.split("\t") if "\t" in line else line.split()
        if len(parts) < 3:
            continue
        try:
            s, e = int(parts[1]), int(parts[2])
        except ValueError:
            continue
        name = parts[3].strip() if len(parts) > 3 else ""
        stain = parts[4].strip().lower() if len(parts) > 4 else ""
        if e <= s:
            continue
        out.setdefault(parts[0], []).append((s, e, name, stain or "gneg"))
    for chrom in list(out):
        bands = sorted(out[chrom])
        if not any(n or st != "gneg" for _s, _e, n, st in bands):
            del out[chrom]                      # no real bands on it
        else:
            out[chrom] = bands
    return out


def _read(path: Path) -> dict | None:
    key = str(path)
    with _lock:
        if key in _parsed:
            return _parsed[key]
    try:
        data = path.read_bytes()
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        got = parse(data.decode("utf-8", errors="replace")) or None
    except (OSError, EOFError, ValueError):
        got = None
    with _lock:
        _parsed[key] = got
    return got


def local_files(reference) -> list[Path]:
    """Band files that may sit beside a genome file on this computer."""
    try:
        ref = Path(str(reference)).expanduser()
    except (TypeError, ValueError):
        return []
    stem = ref.name
    for ext in (".gz", ".fa", ".fasta", ".fna", ".2bit"):
        if stem.lower().endswith(ext):
            stem = stem[: -len(ext)]
    names = [f"{ref.name}.cytoBand.txt", f"{stem}.cytoBand.txt",
             f"{stem}.cytoBandIdeo.txt", "cytoBandIdeo.txt", "cytoBand.txt"]
    out = []
    for n in names:
        for x in (n, n + ".gz"):
            out.append(ref.parent / x)
    return out


def _cache_file(db: str) -> Path:
    from editbrowser.backends import web_files as wf

    safe = re.sub(r"[^\w.-]", "_", db)
    return wf.cache_root() / "cytobands" / f"{safe}.cytoBandIdeo.txt.gz"


def ucsc_url(db: str) -> str:
    from editbrowser.backends import track_hubs as th

    return f"{th.UCSC_DOWNLOAD}/goldenPath/{db}/database/cytoBandIdeo.txt.gz"


def on_fetched(fn) -> None:
    """``fn()`` is called (on the fetching thread) when a genome's bands arrive."""
    _listeners.append(fn)


def _fetch(db: str) -> None:
    from editbrowser.backends import web_files as wf

    dest = _cache_file(db)
    try:
        wf.download(ucsc_url(db), dest)
        ok = True
    except Exception:  # noqa: BLE001 - no bands for this genome (or no network)
        ok = False
    with _lock:
        _fetching.discard(db)
        if not ok:
            _failed.add(db)
        _parsed.pop(str(dest), None)
    for fn in list(_listeners):
        try:
            fn()
        except Exception:  # noqa: BLE001, S110
            pass


def ucsc_bands(db: str, *, fetch: bool = True) -> dict | None:
    """The bands of UCSC genome ``db``: from the cache, else None while (or after
    failing) fetching them in the background."""
    dest = _cache_file(db)
    if dest.is_file():
        return _read(dest)
    with _lock:
        if not fetch or db in _fetching or db in _failed:
            return None
        _fetching.add(db)
    threading.Thread(target=_fetch, args=(db,), name="cytobands", daemon=True).start()
    return None


def save_beside(url: str, genome: Path) -> Path | None:
    """Download this computer a copy of a web genome's bands (qian 2026-12-13): the
    UCSC band file is saved beside the downloaded ``genome`` as
    ``<genome name>.cytoBand.txt``, so the chromosome bands still show offline.
    The file written, or None when the genome has no bands (no error)."""
    from editbrowser.backends import web_files as wf

    db = _ucsc_db(url)
    if not db:
        return None
    cache = _cache_file(db)
    if not cache.is_file():
        try:
            wf.download(ucsc_url(db), cache)
        except Exception:  # noqa: BLE001 - this genome has no bands (or no network)
            return None
        with _lock:
            _parsed.pop(str(cache), None)
            _failed.discard(db)
    if not _read(cache):
        return None
    try:
        data = cache.read_bytes()
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        out = Path(genome).with_name(Path(genome).name + ".cytoBand.txt")
        out.write_bytes(data)
    except (OSError, EOFError, ValueError):
        return None
    return out


def _ucsc_db(url: str) -> str:
    from editbrowser.backends import genome_catalog as gc

    src = gc.genome_source(url or "")
    return src[1] if src is not None and src[0] == "ucsc" else ""


def for_reference(reference, *, fetch: bool = True):
    """(bands by chrom, aliases or None) for a genome (its file or web address), or
    (None, None). ``aliases``: the linked assembly's name groups (chr1 =
    NC_051336.1), to find a sequence under its other name."""
    from editbrowser.backends import web_files as wf

    ref = str(reference or "")
    if not ref:
        return None, None
    url = ""
    if wf.is_url(ref):
        url = ref
    elif wf.is_web_path(ref):
        url = wf.url_of(ref) or ""
    if not url:
        for p in local_files(ref):
            if p.is_file():
                got = _read(p)
                if got:
                    return got, None
        try:
            from editbrowser.backends import genome_links as gl

            key = gl.key_for(ref)
        except Exception:  # noqa: BLE001
            key = ""
        db = _ucsc_db(gl.key_url(key)) if key else ""
        if not db:
            return None, None
        return ucsc_bands(db, fetch=fetch), gl.cached_aliases(key)
    db = _ucsc_db(url)
    return (ucsc_bands(db, fetch=fetch), None) if db else (None, None)


def bands_of(bands: dict | None, aliases, chrom: str):
    """The bands of ``chrom`` (or of its other name in the linked assembly)."""
    if not bands:
        return None
    got = bands.get(chrom)
    if got is not None or not aliases:
        return got
    for group in aliases:
        if chrom in group:
            for n in group:
                if n in bands:
                    return bands[n]
    return None


def band_at(bands, bp: float) -> str:
    """The name of the band holding position ``bp`` ("" when none)."""
    for s, e, name, _st in bands or ():
        if s <= bp < e:
            return name
    return ""
