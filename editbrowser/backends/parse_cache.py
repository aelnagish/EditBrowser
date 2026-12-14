"""Parsed annotation files kept between runs, so a big GFF opens quickly the next time.

A genome GFF3 (a million lines, ~300 MB) takes seconds to parse in Python, and a saved
session parses it again at every start. The parsed result is pickled once into the
user's cache folder (never next to the data) and read back while the file is
unchanged: same path, size and modification time, and the same EditBrowser parser code
(any edit to the parsers makes old entries unusable, so they are simply parsed again).

Only files of ``MIN_BYTES`` or more are cached, one entry per file (a newer version
replaces it); the folder keeps the ``MAX_ENTRIES`` most recently used entries. Every failure here (no space, a broken entry, a read-only
folder) falls back to parsing the file, as before.
"""

from __future__ import annotations

import hashlib
import os
import pickle
import sys
import tempfile
import threading
import time
from pathlib import Path

CACHE_VERSION = 1
MIN_BYTES = 8 << 20          # smaller files parse in well under a second
MAX_ENTRIES = 12
_SUFFIX = ".gfcache"
# a change to any of these (an update, a local edit) retires the cached entries
_CODE = ("gff_features.py", "genome_tracks.py", "gene_models.py", "parse_cache.py")


def cache_dir() -> Path:
    env = (os.environ.get("EDITBROWSER_CACHE_DIR") or os.environ.get("GENOMEFLOW_CACHE_DIR"))
    if env:
        return Path(env).expanduser()
    home = Path.home()
    if sys.platform == "darwin":
        base = home / "Library" / "Caches" / "EditBrowser"
    elif os.name == "nt":
        base = Path(os.environ.get("LOCALAPPDATA") or home / "AppData" / "Local") / \
            "EditBrowser" / "Cache"
    else:
        base = Path(os.environ.get("XDG_CACHE_HOME") or home / ".cache") / "editbrowser"
    return base / "parsed"


_code_stamp_memo: list[str] = []


def _code_stamp() -> str:
    if not _code_stamp_memo:
        here = Path(__file__).resolve().parent
        parts = []
        for name in _CODE:
            try:
                st = (here / name).stat()
                parts.append(f"{name}:{st.st_size}:{st.st_mtime_ns}")
            except OSError:
                parts.append(f"{name}:-")
        if getattr(sys, "frozen", False):      # a packed app: its build stands for the code
            try:
                st = Path(sys.executable).stat()
                parts.append(f"app:{st.st_size}:{st.st_mtime_ns}")
            except OSError:
                pass
        _code_stamp_memo.append("|".join(parts))
    return _code_stamp_memo[0]


def stamp(path: Path) -> tuple | None:
    """What identifies this version of the file; take it *before* parsing."""
    try:
        st = Path(path).stat()
    except OSError:
        return None
    if st.st_size < MIN_BYTES:
        return None
    return (str(Path(path).resolve()), st.st_size, st.st_mtime_ns)


def _entry(kind: str, file_stamp: tuple) -> Path:
    """One entry per file and kind: a newer version of the file replaces the old one."""
    text = f"{kind}|{file_stamp[0]}"
    return cache_dir() / (hashlib.sha1(text.encode()).hexdigest() + _SUFFIX)


def _header(kind: str, file_stamp: tuple) -> tuple:
    return (CACHE_VERSION, kind, file_stamp, _code_stamp())


def load(path: Path, kind: str):
    """The object saved for this file, or None (not cached, changed, or unreadable)."""
    got = stamp(path)
    if got is None:
        return None
    entry = _entry(kind, got)
    try:
        with entry.open("rb") as fh:
            head = pickle.load(fh)
            if head != _header(kind, got):
                return None
            obj = pickle.load(fh)
    except FileNotFoundError:
        return None
    except Exception:               # noqa: BLE001 - a broken entry: parse instead
        try:
            entry.unlink()
        except OSError:
            pass
        return None
    try:
        os.utime(entry)             # most recently used: pruned last
    except OSError:
        pass
    return obj


def save(path: Path, kind: str, obj, file_stamp: tuple | None) -> None:
    """Keep ``obj`` for this file, if it has not changed since ``file_stamp``."""
    if file_stamp is None or stamp(path) != file_stamp:
        return
    folder = cache_dir()
    tmp = None
    try:
        folder.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=folder, suffix=".part")
        with os.fdopen(fd, "wb") as fh:
            pickle.dump(_header(kind, file_stamp), fh, protocol=pickle.HIGHEST_PROTOCOL)
            pickle.dump(obj, fh, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp, _entry(kind, file_stamp))
        tmp = None
    except Exception:               # noqa: BLE001 - caching is only ever a bonus
        return
    finally:
        if tmp is not None:
            try:
                os.unlink(tmp)
            except OSError:
                pass
    _prune(folder)


_pending: list[threading.Thread] = []


def save_in_background(path: Path, kind: str, obj, file_stamp: tuple | None) -> None:
    """``save`` on a worker thread, so the track is shown without waiting for it.
    ``obj`` must not change afterwards (parsed tracks and gene documents do not: edits
    work on copies)."""
    if file_stamp is None:
        return
    _pending[:] = [t for t in _pending if t.is_alive()]
    job = threading.Thread(target=save, args=(path, kind, obj, file_stamp),
                           name="editbrowser-parse-cache", daemon=True)
    _pending.append(job)
    job.start()


def wait() -> None:
    """Until the background saves are written (tests)."""
    for job in list(_pending):
        job.join()
    _pending.clear()


def _prune(folder: Path) -> None:
    try:
        entries = sorted(folder.glob("*" + _SUFFIX), key=lambda p: p.stat().st_mtime,
                         reverse=True)
    except OSError:
        return
    for old in entries[MAX_ENTRIES:]:
        try:
            old.unlink()
        except OSError:
            pass
    # a write cut short (the app quit mid-save) leaves a .part behind
    now = time.time()
    for part in folder.glob("*.part"):
        try:
            if now - part.stat().st_mtime > 3600:
                part.unlink()
        except OSError:
            pass
