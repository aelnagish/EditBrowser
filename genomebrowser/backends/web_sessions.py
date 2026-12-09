"""Online and local sessions (qian 2026-12-09).

A session whose genome is a web address (a 2bit or FASTA read from the web, kept in
the web cache) is an *online* session; one whose genome is a file on this computer is
*local*, even when some of its tracks come from the web.

Online sessions are kept in their own folder, ``Documents/GenomeBrowser/Online
sessions`` (``GENOMEBROWSER_ONLINE_SESSIONS`` overrides it), never in the web cache,
so clearing the cache never takes them. They hold only addresses (plus the place in
view, bookmarks and track settings), so they are small and open on any computer: when
the genome is not in this computer's cache, it is opened from its address again
(``web_open.reopen_session_genome``).
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path

from . import web_files as wf

_override: Path | None = None
_cache: dict[str, tuple[float, str]] = {}


def online_dir() -> Path:
    """The folder online sessions are saved in (made when first needed)."""
    if _override is not None:
        return _override
    env = os.environ.get("GENOMEBROWSER_ONLINE_SESSIONS")
    if env:
        return Path(env).expanduser()
    return Path.home() / "Documents" / "GenomeBrowser" / "Online sessions"


def set_online_dir(path: Path | None) -> None:
    """Tests: put online sessions somewhere else (None: back to the default)."""
    global _override
    _override = Path(path) if path is not None else None
    _cache.clear()


def genome_url_of(path: Path) -> str:
    """The web address of a session's genome ("" for a local genome or an unreadable
    file). Read from the file itself, remembered while the file is unchanged."""
    path = Path(path)
    try:
        mtime = path.stat().st_mtime
    except OSError:
        return ""
    hit = _cache.get(str(path))
    if hit is not None and hit[0] == mtime:
        return hit[1]
    url = ""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(data, dict):
            url = str(data.get("reference_url") or "")
            ref = str(data.get("reference") or "")
            if not url and ref:
                if wf.is_url(ref):
                    url = wf.as_url(ref)
                elif wf.is_web_path(ref):
                    url = wf.url_of(ref) or ""
    except (OSError, ValueError):
        url = ""
    _cache[str(path)] = (mtime, url)
    return url


def is_online_session(path: Path) -> bool:
    return bool(genome_url_of(path))


def safe_name(name: str) -> str:
    stem = re.sub(r"[^\w .,()+-]+", "_", name or "").strip(" ._") or "web session"
    return stem[:80]


def online_session_path(name: str) -> Path:
    """``<online folder>/<name>.rvgb`` (the folder is made)."""
    from .genome_tracks import SESSION_SUFFIX

    folder = online_dir()
    folder.mkdir(parents=True, exist_ok=True)
    return folder / f"{safe_name(name)}{SESSION_SUFFIX}"


def unique_path(path: Path) -> Path:
    from .genome_tracks import SESSION_SUFFIX

    if not path.exists():
        return path
    stem = path.name[:-len(SESSION_SUFFIX)] if path.name.endswith(SESSION_SUFFIX) else path.stem
    k = 2
    while True:
        cand = path.with_name(f"{stem} {k}{SESSION_SUFFIX}")
        if not cand.exists():
            return cand
        k += 1


def in_cache(path: Path) -> bool:
    try:
        Path(path).resolve().relative_to(wf.cache_root().resolve())
        return True
    except (ValueError, OSError):
        return False


def move_out_of_cache(path: Path) -> Path | None:
    """An online session that an earlier version saved in the web cache: moved to the
    online sessions folder (the cache may be cleared). The new path, or None when it
    stays where it is."""
    path = Path(path)
    if not path.is_file() or not in_cache(path) or not is_online_session(path):
        return None
    target = unique_path(online_dir() / path.name)
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        data = json.loads(path.read_text(encoding="utf-8"))
        data["written_in"] = str(target.parent.resolve())
        target.write_text(json.dumps(data, indent=1), encoding="utf-8")
        try:
            path.unlink()
        except OSError:
            pass
    except (OSError, ValueError):
        return None
    _cache.pop(str(path), None)
    return target


def set_reference(path: Path, reference: Path) -> None:
    """Point a session at its genome's new place (opened again from the web)."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    data["reference"] = str(reference)
    Path(path).write_text(json.dumps(data, indent=1), encoding="utf-8")
    _cache.pop(str(path), None)
