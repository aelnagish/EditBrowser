"""Per-base shares of a BAM's reads, drawn on its coverage track (qian 2026-12-14):

* **mismatch share**: at each base, the share of reads that differ from the
  reference there, split by the base they show (A, C, G, T) or a deletion;
* **methylated C share**: for a modBAM (MM / ML tags), the share of 5mC calls at a
  C that say methylated (a call of 50 % or more).

Counted once per sequence by a pass over its reads (compiled helpers, several
threads, the window stays free) and kept beside the BAM in
``<name>_rv.shares/<sequence>.npz``, so a wide view or the next start costs
nothing. Only bases where at least ``MIN_ALT`` reads and ``MIN_SHARE`` of the
depth differ are kept for mismatches (sequencing errors at a deep base stay out);
every C with a 5mC call is kept.

No Qt here.
"""

from __future__ import annotations

import os
import re
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

VERSION = 1
MIN_SHARE = 0.05                 # mismatch bases kept: 5 % of the reads or more
MIN_ALT = 2                      # ... and at least 2 reads
PYRAMID_FROM = 20_000            # more kept bases than this in view: read from bins
SHARD_BP = 1 << 20               # bases counted per piece of work
MISMATCH, METHYL = "mismatch", "methyl"
KINDS = (MISMATCH, METHYL)
BASES = "ACGT"

_lock = threading.Lock()
_loaded: dict[tuple[str, str], "Shares | None"] = {}
_building: dict[tuple[str, str], float] = {}       # key -> fraction done
_failed: dict[tuple[str, str], str] = {}
_listeners: list = []


class Shares:
    """The kept bases of one sequence of one BAM."""

    def __init__(self, mm: np.ndarray, ref: np.ndarray, me: np.ndarray,
                 mod_reads: int) -> None:
        mm = np.asarray(mm, dtype=np.int64).reshape(-1, 7)
        self.mm_pos = mm[:, 0].copy()
        depth = np.maximum(mm[:, 1], 1).astype(np.float64)
        counts = mm[:, 2:7].astype(np.float64)              # A C G T deleted
        ref = np.asarray(ref, dtype=np.int64)
        alt = counts.copy()
        if len(ref):
            ok = ref < 4
            alt[np.flatnonzero(ok), ref[ok]] = 0.0          # the reference base is no change
        self.mm_depth = mm[:, 1].copy()
        self.mm_ref = ref
        self.mm_alt = (alt / depth[:, None]).astype(np.float32)     # share per kind
        self.mm_share = self.mm_alt.sum(axis=1)
        me = np.asarray(me, dtype=np.int64).reshape(-1, 3)
        self.me_pos = me[:, 0].copy()
        self.me_calls = me[:, 1].copy()
        self.me_meth = me[:, 2].copy()
        self._c_calls = np.concatenate(([0], np.cumsum(self.me_calls)))
        self._c_meth = np.concatenate(([0], np.cumsum(self.me_meth)))
        self.mod_reads = int(mod_reads)
        self._levels: dict[int, np.ndarray] = {}

    # ---- columns of a view: [a, b) in n pixel columns

    def _edges(self, a: int, b: int, n: int) -> np.ndarray:
        return a + (b - a) * np.arange(n + 1, dtype=np.float64) / max(1, n)

    def mismatch_columns(self, a: int, b: int, n: int):
        """(share, parts) per column: the base with the highest mismatch share under
        the column, and its shares by A, C, G, T, deleted (n x 5). 0 where none."""
        share = np.zeros(n, dtype=np.float32)
        parts = np.zeros((n, 5), dtype=np.float32)
        if not len(self.mm_pos) or n <= 0 or b <= a:
            return share, parts
        i0, i1 = np.searchsorted(self.mm_pos, [a, b])
        if i1 <= i0:
            return share, parts
        if b - a < n:
            # zoomed in: a base spans one column or more; each column shows its base
            base = np.floor(self._edges(a, b, n)[:-1]).astype(np.int64)
            j = np.searchsorted(self.mm_pos, base)
            ok = j < len(self.mm_pos)
            ok[ok] = self.mm_pos[j[ok]] == base[ok]
            share[ok] = self.mm_share[j[ok]]
            parts[ok] = self.mm_alt[j[ok]]
            return share, parts
        if i1 - i0 > PYRAMID_FROM:
            # many bases in view (a long sequence zoomed out): from the kept best
            # base per bin, so a frame costs the columns, not the bases
            return self._mismatch_from_bins(a, b, n)
        pos = self.mm_pos[i0:i1]
        col = np.clip(((pos - a) * n // max(1, b - a)).astype(np.int64), 0, n - 1)
        sh = self.mm_share[i0:i1]
        # the highest share per column: sort by column, then share, take the last
        order = np.lexsort((sh, col))
        last = np.r_[col[order][1:] != col[order][:-1], True]
        pick = order[last]
        share[col[pick]] = sh[pick]
        parts[col[pick]] = self.mm_alt[i0:i1][pick]
        return share, parts

    def _bins(self, size: int) -> np.ndarray:
        """Per bin of ``size`` bases: the index of its highest-share base (-1: none)."""
        got = self._levels.get(size)
        if got is None:
            nb = int(self.mm_pos[-1] // size) + 1
            b = self.mm_pos // size
            order = np.lexsort((self.mm_share, b))
            last = np.r_[b[order][1:] != b[order][:-1], True]
            got = np.full(nb, -1, dtype=np.int64)
            got[b[order][last]] = order[last]
            self._levels[size] = got
        return got

    def _mismatch_from_bins(self, a, b, n):
        share = np.zeros(n, dtype=np.float32)
        parts = np.zeros((n, 5), dtype=np.float32)
        bpp = (b - a) / max(1, n)
        size = 64
        while size * 8 <= bpp:          # a few bins a column: few straddle two
            size *= 2
        best = self._bins(size)
        k0, k1 = int(a // size), min(len(best), int(np.ceil(b / size)))
        if k1 <= k0:
            return share, parts
        idx = best[k0:k1]
        idx = idx[idx >= 0]
        # each bin's best base goes to the column it lies in
        col = np.clip(((self.mm_pos[idx] - a) / max(1e-9, b - a) * n).astype(np.int64),
                      0, n - 1)
        sh = self.mm_share[idx]
        order = np.lexsort((sh, col))
        last = np.r_[col[order][1:] != col[order][:-1], True]
        pick = order[last]
        share[col[pick]] = sh[pick]
        parts[col[pick]] = self.mm_alt[idx[pick]]
        return share, parts

    def methyl_columns(self, a: int, b: int, n: int):
        """(share, calls) per column: methylated calls / calls of the C bases under
        it (NaN share where no call)."""
        calls = np.zeros(n, dtype=np.int64)
        share = np.full(n, np.nan, dtype=np.float32)
        if not len(self.me_pos) or n <= 0 or b <= a:
            return share, calls
        e = self._edges(a, b, n)
        if b - a < n:            # zoomed in: each column shows the base under it
            lo = np.floor(e[:-1]).astype(np.int64)
            hi = lo + 1
        else:
            edges = np.ceil(e).astype(np.int64)
            lo, hi = edges[:-1], edges[1:]
        ilo = np.searchsorted(self.me_pos, lo)
        ihi = np.searchsorted(self.me_pos, hi)
        c = self._c_calls[ihi] - self._c_calls[ilo]
        m = self._c_meth[ihi] - self._c_meth[ilo]
        calls[:] = c
        have = c > 0
        share[have] = m[have] / c[have]
        return share, calls

    def at(self, kind: str, a: int, b: int) -> dict | None:
        """What a hover over [a, b) shows: the highest-share base (mismatch) or the
        calls together (methylated C)."""
        if kind == MISMATCH:
            i0, i1 = np.searchsorted(self.mm_pos, [a, b])
            if i1 <= i0:
                return None
            j = i0 + int(np.argmax(self.mm_share[i0:i1]))
            return {"pos": int(self.mm_pos[j]), "depth": int(self.mm_depth[j]),
                    "share": float(self.mm_share[j]),
                    "parts": [float(x) for x in self.mm_alt[j]],
                    "ref": "ACGTN"[min(4, int(self.mm_ref[j]))] if len(self.mm_ref) else "N"}
        i0, i1 = np.searchsorted(self.me_pos, [a, b])
        c = int(self._c_calls[i1] - self._c_calls[i0])
        if c <= 0:
            return None
        m = int(self._c_meth[i1] - self._c_meth[i0])
        return {"calls": c, "methylated": m, "share": m / c, "sites": int(i1 - i0)}


def shares_dir(bam: Path) -> Path:
    bam = Path(bam)
    return bam.with_name(bam.stem + "_rv.shares")


def file_for(bam: Path, chrom: str) -> Path:
    safe = re.sub(r"[^\w.-]", "_", str(chrom))
    return shares_dir(bam) / f"{safe}.npz"


def bam_for_coverage(path) -> Path | None:
    """The BAM / CRAM a coverage bigWig was made from (``x_rv.bw`` → ``x.bam``)."""
    p = Path(str(path or ""))
    name = p.name
    if name.endswith("_rv.bw"):
        stem = name[: -len("_rv.bw")]
        for ext in (".bam", ".cram"):
            cand = p.with_name(stem + ext)
            if cand.is_file():
                return cand
    elif name.endswith(".bam.bw"):
        cand = p.with_name(name[:-3])
        if cand.is_file():
            return cand
    return None


def on_ready(fn) -> None:
    """``fn()`` is called (on a worker thread) when a sequence's shares are made."""
    _listeners.append(fn)


def _stamp(bam: Path) -> tuple[int, int]:
    st = Path(bam).stat()
    return int(st.st_size), int(st.st_mtime)


def _load(bam: Path, chrom: str) -> Shares | None:
    f = file_for(bam, chrom)
    try:
        with np.load(f) as z:
            if int(z["version"]) != VERSION or tuple(z["stamp"].tolist()) != _stamp(bam):
                return None
            return Shares(z["mm"], z["ref"], z["me"], int(z["mod_reads"]))
    except (OSError, KeyError, ValueError, EOFError):
        return None


def status(bam: Path, chrom: str) -> tuple[str, float]:
    """("ready" | "building" | "failed: <why>" | "none", fraction done)."""
    key = (str(bam), str(chrom))
    with _lock:
        if _loaded.get(key) is not None:
            return "ready", 1.0
        if key in _building:
            return "building", _building[key]
        if key in _failed:
            return "failed: " + _failed[key], 0.0
    return "none", 0.0


def get(bam: Path, chrom: str, reference=None, *, build: bool = True) -> Shares | None:
    """The shares of ``chrom``: kept ones at once, else None while they are counted
    on worker threads (``reference``: the sequence's bases, needed to count)."""
    bam = Path(bam)
    key = (str(bam), str(chrom))
    with _lock:
        if key in _loaded:
            got = _loaded[key]
            if got is not None:
                return got
        if key in _building or key in _failed:
            return None
    got = _load(bam, chrom)
    with _lock:
        if got is not None:
            _loaded[key] = got
            return got
        if not build or reference is None or key in _building:
            return None
        _building[key] = 0.0
    threading.Thread(target=_build_job, args=(bam, str(chrom), reference),
                     name="read-shares", daemon=True).start()
    return None


def _build_job(bam: Path, chrom: str, reference) -> None:
    key = (str(bam), chrom)
    try:
        sh = build(bam, chrom, reference,
                   progress=lambda f: _building.__setitem__(key, f))
        with _lock:
            _loaded[key] = sh
            _building.pop(key, None)
    except Exception as exc:  # noqa: BLE001 - said on the track instead
        with _lock:
            _failed[key] = str(exc) or type(exc).__name__
            _building.pop(key, None)
    for fn in list(_listeners):
        try:
            fn()
        except Exception:  # noqa: BLE001, S110
            pass


def forget(bam: Path | None = None) -> None:
    """Drop what is kept in memory (and failures), for one BAM or all."""
    with _lock:
        for d in (_loaded, _failed):
            for k in [k for k in d if bam is None or k[0] == str(bam)]:
                d.pop(k, None)


def build(bam: Path, chrom: str, reference, *, progress=None, workers: int | None = None,
          min_share: float = MIN_SHARE, min_alt: int = MIN_ALT) -> Shares:
    """Count the shares of ``chrom`` and keep them beside the BAM."""
    from .genome_tracks import _RVC_SKIP_FLAGS, bam_index_path, require_rust

    bam = Path(bam)
    ix = bam_index_path(bam)
    if ix is None or ix.suffix.lower() not in (".bai", ".csi"):
        raise RuntimeError(f"{bam.name} has no .bai / .csi index")
    from . import web_files as wf

    mirror = wf.mirror_for(bam)
    if mirror is not None and not mirror.complete:
        raise RuntimeError(f"{bam.name} is read from the web in pieces; download it "
                           "whole first")
    rs = require_rust()
    if not hasattr(rs.BamFile, "share_scan"):
        raise RuntimeError("the compiled helpers are older: start EditBrowser again "
                           "with ./EditBrowser.py to build them")
    length = len(reference)
    shards = [(s, min(length, s + SHARD_BP)) for s in range(0, length, SHARD_BP)]
    n = workers or max(1, min(8, (os.cpu_count() or 4), len(shards)))
    local = threading.local()
    done = [0]

    def one(span):
        s, e = span
        f = getattr(local, "f", None)
        if f is None:
            f = local.f = rs.BamFile(str(bam), str(ix))
        refb = str(reference[s:e]).upper().encode("ascii", "replace")
        mm, me, mods = f.share_scan(chrom, s, e, refb, _RVC_SKIP_FLAGS, min_share,
                                    min_alt)
        ref = np.frombuffer(refb, dtype=np.uint8)
        codes = np.full(256, 4, dtype=np.int64)
        for k, ch in enumerate(b"ACGT"):
            codes[ch] = k
        rc = codes[ref[mm[:, 0] - s]] if len(mm) else np.zeros(0, dtype=np.int64)
        with _lock:
            done[0] += e - s
        if progress is not None:
            progress(done[0] / max(1, length))
        return mm, rc, me, mods

    if n <= 1 or len(shards) <= 1:
        rows = [one(sp) for sp in shards]
    else:
        with ThreadPoolExecutor(max_workers=n, thread_name_prefix="read-shares") as pool:
            rows = list(pool.map(one, shards))
    mm = np.concatenate([r[0] for r in rows]) if rows else np.zeros((0, 7), np.int64)
    rc = np.concatenate([r[1] for r in rows]) if rows else np.zeros(0, np.int64)
    me = np.concatenate([r[2] for r in rows]) if rows else np.zeros((0, 3), np.int64)
    mods = int(sum(r[3] for r in rows))
    out = file_for(bam, chrom)
    try:
        out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_name(out.name + ".part.npz")
        np.savez_compressed(tmp, version=np.int64(VERSION),
                            stamp=np.array(_stamp(bam), dtype=np.int64),
                            mm=mm.astype(np.int64), ref=rc.astype(np.uint8),
                            me=me.astype(np.int64), mod_reads=np.int64(mods))
        os.replace(tmp, out)
    except OSError:
        pass                     # a read-only folder: counted again next time
    return Shares(mm, rc, me, mods)
