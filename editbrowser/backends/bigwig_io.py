"""Coverage bigWig files.

``write_bigwig`` stores per-bin depth profiles (one value per ``bin_size`` bases,
as made by ``build_bam_coverage``) as a standard bigWig (UCSC bbi format, version 4)
with zoom levels, so IGV, deepTools or any genome browser reads it and a whole
scaffold is drawn from a few small zoom blocks. pyBigWig writes it when installed
(the usual case); without it (a Python where pyBigWig cannot be built) the same
format is written here with numpy + zlib.

``BigWigReader`` (``open_bigwig``) reads any bigWig (bedGraph, variable- and
fixed-step sections, zoom levels) for drawing: ``max_profile`` gives the highest
value under each of ``n`` columns, from the coarsest zoom level that still has at
least eight records per column.
"""

from __future__ import annotations

import struct
import threading
import zlib
from pathlib import Path

import numpy as np

BIGWIG_MAGIC = 0x888FFC26
_BPT_MAGIC = 0x78CA8C91
_CIR_MAGIC = 0x2468ACE0
_ITEMS_PER_SLOT = 1024
_BLOCK = 256                     # B+ tree / R-tree fan-out
_ZOOM_FACTOR = 4
_MAX_ZOOMS = 10
_SEC_FIXED = 3


try:                                     # optional: the built-in code below is used without it
    import pyBigWig as _pbw
except ImportError:                      # pragma: no cover - depends on the install
    _pbw = None


def _columns_max(s: np.ndarray, e: np.ndarray, v: np.ndarray, start: int, end: int,
                 n: int, empty: float = 0.0) -> np.ndarray:
    """Highest of the values ``v`` over [``s``, ``e``) under each of ``n`` equal
    columns across [start, end) (``empty`` where nothing lies)."""
    out = np.full(n, -np.inf, dtype=np.float32)
    keep = (e > start) & (s < end) & np.isfinite(v)
    s, e, v = s[keep], e[keep], v[keep]
    if not len(s):
        out[:] = empty
        return out
    scale = n / (end - start)
    p0 = np.clip(np.floor((s - start) * scale).astype(np.int64), 0, n - 1)
    p1 = np.clip(np.ceil((e - start) * scale).astype(np.int64), 1, n)
    p1 = np.maximum(p1, p0 + 1)
    lens = p1 - p0
    idx = np.repeat(p0, lens) + (np.arange(int(lens.sum()))
                                 - np.repeat(np.cumsum(lens) - lens, lens))
    np.maximum.at(out, idx, np.repeat(v.astype(np.float32), lens))
    out[np.isneginf(out)] = empty
    return out


def _columns_mean(s: np.ndarray, e: np.ndarray, total: np.ndarray, bases: np.ndarray,
                  start: int, end: int, n: int, empty: float = 0.0) -> np.ndarray:
    """Mean value under each of ``n`` equal columns across [start, end), each record
    [``s``, ``e``) holding ``total`` (sum of value x base) over ``bases`` covered
    bases, shared out to the columns it overlaps by length (``empty`` where no
    data lies)."""
    keep = (e > start) & (s < end) & np.isfinite(total) & (bases > 0)
    s, e, total, bases = s[keep], e[keep], total[keep], bases[keep]
    out = np.full(n, empty, dtype=np.float32)
    if not len(s):
        return out
    scale = n / (end - start)
    p0 = np.clip(np.floor((s - start) * scale).astype(np.int64), 0, n - 1)
    p1 = np.clip(np.ceil((e - start) * scale).astype(np.int64), 1, n)
    p1 = np.maximum(p1, p0 + 1)
    lens = p1 - p0
    idx = np.repeat(p0, lens) + (np.arange(int(lens.sum()))
                                 - np.repeat(np.cumsum(lens) - lens, lens))
    rs, re_ = np.repeat(s, lens), np.repeat(e, lens)
    c0 = start + idx / scale
    c1 = start + (idx + 1) / scale
    part = (np.minimum(re_, c1) - np.maximum(rs, c0)) / np.maximum(re_ - rs, 1)
    part = np.clip(part, 0.0, 1.0)
    tot = np.zeros(n, dtype=np.float64)
    cnt = np.zeros(n, dtype=np.float64)
    np.add.at(tot, idx, np.repeat(total.astype(np.float64), lens) * part)
    np.add.at(cnt, idx, np.repeat(bases.astype(np.float64), lens) * part)
    ok = cnt > 0
    out[ok] = (tot[ok] / cnt[ok]).astype(np.float32)
    return out


SUMMARIES = ("max", "mean")      # what a column shows: the highest value, or the mean


def _chunks_with_data(prof: np.ndarray) -> list[tuple[int, int]]:
    """[c0, c1) bin ranges made of 1,024-bin chunks that are not all zero (merged)."""
    nb = len(prof)
    runs: list[tuple[int, int]] = []
    for c0 in range(0, nb, _ITEMS_PER_SLOT):
        c1 = min(nb, c0 + _ITEMS_PER_SLOT)
        if not np.any(prof[c0:c1]):
            continue
        if runs and runs[-1][1] == c0:
            runs[-1] = (runs[-1][0], c1)
        else:
            runs.append((c0, c1))
    return runs


# --------------------------------------------------------------------------- writing


def write_bigwig(path: Path, chroms: list[tuple[str, int]], profiles: dict,
                 bin_size: int) -> Path:
    """Write ``profiles`` (chrom -> one value per ``bin_size`` bases from 0) as a
    bigWig at ``path`` (written to ``<path>.part`` first, then renamed). Stretches
    of 1,024 bins that are all zero are left out (no data there)."""
    if _pbw is None:
        return _write_bigwig_builtin(path, chroms, profiles, bin_size)
    path = Path(path)
    bin_size = max(1, int(bin_size))
    tmp = path.with_name(path.name + ".part")
    tmp.unlink(missing_ok=True)
    bw = _pbw.open(str(tmp), "w")
    if bw is None:
        raise OSError(f"Cannot write {tmp}")
    try:
        bw.addHeader([(str(c), int(n)) for c, n in chroms], maxZooms=_MAX_ZOOMS)
        for name, length in chroms:
            name, length = str(name), int(length)
            prof = np.asarray(profiles.get(name, ()), dtype=np.float32)
            prof = prof[:min(len(prof), -(-length // bin_size))]
            for c0, c1 in _chunks_with_data(prof):
                full = c1 if c1 * bin_size <= length else c1 - 1   # last bin may be short
                if full > c0:
                    bw.addEntries(name, c0 * bin_size, values=prof[c0:full],
                                  span=bin_size, step=bin_size)
                if full < c1:
                    bw.addEntries([name], [full * bin_size], ends=[length],
                                  values=[float(prof[full])])
    finally:
        bw.close()
    tmp.replace(path)
    return path


def _bpt_bytes(names: list[bytes], ids: list[int], sizes: list[int], base: int) -> bytes:
    """Chromosome B+ tree (keys sorted bytewise) placed at file offset ``base``."""
    order = sorted(range(len(names)), key=lambda i: names[i])
    key_size = max(1, max((len(n) for n in names), default=1))
    bs = max(1, min(_BLOCK, len(names)))
    head = struct.pack("<IIIIQQ", _BPT_MAGIC, bs, key_size, 8, len(names), 0)
    items = [(names[i].ljust(key_size, b"\0"), ids[i], sizes[i]) for i in order]
    # levels from the leaves up: each level groups the one below by bs
    levels: list[int] = []
    n = len(items)
    while True:
        levels.append(n)
        if n <= bs:
            break
        n = -(-n // bs)
    levels.reverse()                      # root first
    node_size = 4 + bs * (key_size + 8)
    offs = []
    pos = base + len(head)
    for count in levels:
        nodes = -(-count // bs) if count > bs else 1
        offs.append(pos)
        pos += nodes * node_size
    out = bytearray(head)
    leaf_keys = [it[0] for it in items]
    # first key of each group, per level
    for li, count in enumerate(levels):
        leaf = li == len(levels) - 1
        if leaf:
            for g in range(0, len(items), bs):
                grp = items[g:g + bs]
                node = bytearray(struct.pack("<BBH", 1, 0, len(grp)))
                for key, cid, size in grp:
                    node += key + struct.pack("<II", cid, size)
                out += node.ljust(node_size, b"\0")
        else:
            # child level li + 1; one child node per bs entries of that level
            span = bs ** (len(levels) - 1 - li)          # leaf items under each child
            child_count = levels[li + 1]
            n_children = -(-child_count // bs) if child_count > bs else 1
            keys = [leaf_keys[c * span] for c in range(n_children)]
            for g in range(0, n_children, bs):
                grp = range(g, min(n_children, g + bs))
                node = bytearray(struct.pack("<BBH", 0, 0, len(grp)))
                for c in grp:
                    node += keys[c] + struct.pack("<Q", offs[li + 1] + c * node_size)
                out += node.ljust(node_size, b"\0")
    return bytes(out)


def _cir_bytes(items: list[tuple[int, int, int, int, int, int]], base: int) -> bytes:
    """R-tree over (chrom, start, chrom, end, offset, size) items, at offset ``base``."""
    bs = _BLOCK
    if items:
        first, last = items[0], items[-1]
        head = struct.pack("<IIQIIIIQII", _CIR_MAGIC, bs, len(items), first[0], first[1],
                           last[2], last[3], base, _ITEMS_PER_SLOT, 0)
    else:
        head = struct.pack("<IIQIIIIQII", _CIR_MAGIC, bs, 0, 0, 0, 0, 0, base,
                           _ITEMS_PER_SLOT, 0)
    leaf_size = 4 + bs * 32
    node_size = 4 + bs * 24
    # bounding boxes per level, leaves first
    level = [it[:4] for it in items]
    levels_boxes = []                     # for each upper level: boxes of its children
    while len(level) > bs:
        boxes = []
        for g in range(0, len(level), bs):
            grp = level[g:g + bs]
            boxes.append((grp[0][0], grp[0][1], grp[-1][2], grp[-1][3]))
        levels_boxes.append(boxes)
        level = boxes
    # layout root first: upper levels (from the top), then the leaves
    uppers = list(reversed(levels_boxes))    # uppers[0]: children of the root

    pos = base + len(head)
    plan = []                              # (kind, n_nodes, start offset)
    if not items:
        plan.append(("leaf", 1, pos))
    else:
        for boxes in uppers:
            n_nodes = -(-len(boxes) // bs)
            plan.append(("node", n_nodes, pos))
            pos += n_nodes * node_size
        plan.append(("leaf", -(-len(items) // bs), pos))
    out = bytearray(head)
    if not items:
        out += struct.pack("<BBH", 1, 0, 0).ljust(leaf_size, b"\0")
        return bytes(out)
    # the root level has one node holding uppers[0] (or the leaves when no uppers)
    for li, (kind, n_nodes, start) in enumerate(plan):
        if kind == "leaf":
            for g in range(0, len(items), bs):
                grp = items[g:g + bs]
                node = bytearray(struct.pack("<BBH", 1, 0, len(grp)))
                for it in grp:
                    node += struct.pack("<IIIIQQ", *it)
                out += node.ljust(leaf_size, b"\0")
        else:
            boxes = uppers[li]
            child_start = plan[li + 1][2]
            child_size = leaf_size if plan[li + 1][0] == "leaf" else node_size
            for g in range(0, len(boxes), bs):
                grp = range(g, min(len(boxes), g + bs))
                node = bytearray(struct.pack("<BBH", 0, 0, len(grp)))
                for c in grp:
                    node += struct.pack("<IIIIQ", *boxes[c], child_start + c * child_size)
                out += node.ljust(node_size, b"\0")
    return bytes(out)


def _write_bigwig_builtin(path: Path, chroms: list[tuple[str, int]], profiles: dict,
                          bin_size: int) -> Path:
    """``write_bigwig`` without pyBigWig (numpy + zlib)."""
    path = Path(path)
    bin_size = max(1, int(bin_size))
    names = [str(c).encode() for c, _l in chroms]
    order = sorted(range(len(chroms)), key=lambda i: names[i])
    cid_of = {chroms[i][0]: k for k, i in enumerate(order)}
    sizes = {c: int(n) for c, n in chroms}
    max_len = max(sizes.values(), default=0)
    reductions = []
    r = bin_size * _ZOOM_FACTOR
    while len(reductions) < _MAX_ZOOMS and r < max(max_len, 1) * 2:
        reductions.append(r)
        r *= _ZOOM_FACTOR

    header_size = 64 + 24 * len(reductions)
    summary_off = header_size
    ctree_off = summary_off + 40
    ctree = _bpt_bytes([names[i] for i in order], list(range(len(order))),
                       [chroms[i][1] for i in order], ctree_off)
    data_off = ctree_off + len(ctree)
    body = bytearray()
    body += b"\0" * 8                      # section count, filled in below
    sections: list[tuple[int, int, int, int, int, int]] = []
    max_raw = 0
    covered = 0
    vmin, vmax, vsum, vsq = np.inf, -np.inf, 0.0, 0.0
    masks: dict = {}                       # chrom -> bins written (have data)
    for i in order:
        name, length = chroms[i]
        cid = cid_of[name]
        prof = np.asarray(profiles.get(name, ()), dtype=np.float32)
        nb = min(len(prof), -(-int(length) // bin_size))
        prof = prof[:nb]
        mask = np.zeros(nb, dtype=bool)
        for c0 in range(0, nb, _ITEMS_PER_SLOT):
            c1 = min(nb, c0 + _ITEMS_PER_SLOT)
            chunk = prof[c0:c1]
            if not np.any(chunk):
                continue
            mask[c0:c1] = True
            s, e = c0 * bin_size, min(int(length), c1 * bin_size)
            full = c1 if c1 * bin_size <= length else c1 - 1   # last bin may be short
            parts = []
            if full > c0:
                vals = prof[c0:full]
                parts.append(struct.pack("<IIIIIBBH", cid, s, full * bin_size, bin_size,
                                         bin_size, _SEC_FIXED, 0, len(vals))
                             + vals.astype("<f4").tobytes())
            if full < c1:
                bs_ = full * bin_size
                parts.append(struct.pack("<IIIIIBBH", cid, bs_, int(length), 0, 0, 1, 0, 1)
                             + struct.pack("<IIf", bs_, int(length), float(prof[full])))
            for raw in parts:
                cs, ce = struct.unpack("<II", raw[4:12])
                comp = zlib.compress(raw, 6)
                sections.append((cid, cs, cid, ce, data_off + len(body), len(comp)))
                body += comp
                max_raw = max(max_raw, len(raw))
            w = np.full(len(chunk), float(bin_size))
            if c1 * bin_size > length:
                w[-1] = int(length) - (c1 - 1) * bin_size
            covered += int(w.sum())
            vmin = min(vmin, float(chunk.min()))
            vmax = max(vmax, float(chunk.max()))
            vsum += float((chunk * w).sum())
            vsq += float((chunk.astype(np.float64) ** 2 * w).sum())
        masks[name] = mask
    body[0:8] = struct.pack("<Q", len(sections))
    index_off = data_off + len(body)
    index = _cir_bytes(sections, index_off)

    # zoom levels: min / max / sum / sum of squares of the data under each record
    zoom_parts = []
    pos = index_off + len(index)
    for red in reductions:
        k = red // bin_size
        items = []
        zbody = bytearray(b"\0" * 4)       # record count, filled in below
        n_rec = 0
        buf: list[bytes] = []
        buf_box = None

        def flush():
            nonlocal buf, buf_box, max_raw
            if not buf:
                return
            raw = b"".join(buf)
            comp = zlib.compress(raw, 6)
            items.append((*buf_box, pos + len(zbody), len(comp)))
            zbody.extend(comp)
            max_raw = max(max_raw, len(raw))
            buf, buf_box = [], None

        for i in order:
            name, length = chroms[i]
            cid = cid_of[name]
            mask = masks.get(name)
            if mask is None or not mask.any():
                continue
            prof = np.asarray(profiles[name], dtype=np.float64)[:len(mask)]
            nb = len(mask)
            pad = (-nb) % k
            pm = np.concatenate([mask, np.zeros(pad, dtype=bool)]).reshape(-1, k)
            pv = np.concatenate([prof, np.zeros(pad)]).reshape(-1, k)
            w = np.full(nb + pad, float(bin_size))
            if nb * bin_size > length:
                w[nb - 1] = int(length) - (nb - 1) * bin_size
            w[nb:] = 0
            w = w.reshape(-1, k) * pm
            have = pm.any(axis=1)
            vmin_r = np.where(pm, pv, np.inf).min(axis=1)
            vmax_r = np.where(pm, pv, -np.inf).max(axis=1)
            sums = (pv * w).sum(axis=1)
            sqs = (pv * pv * w).sum(axis=1)
            cnt = w.sum(axis=1)
            for j in np.flatnonzero(have):
                s = int(j) * red
                e = min(int(length), s + red)
                rec = struct.pack("<IIIIffff", cid, s, e, int(cnt[j]), float(vmin_r[j]),
                                  float(vmax_r[j]), float(sums[j]), float(sqs[j]))
                if buf_box is not None and (buf_box[0] != cid
                                            or len(buf) >= _ITEMS_PER_SLOT):
                    flush()
                buf.append(rec)
                buf_box = (cid, s, cid, e) if buf_box is None else (
                    buf_box[0], buf_box[1], cid, e)
                n_rec += 1
        flush()
        zbody[0:4] = struct.pack("<I", n_rec)
        zindex_off = pos + len(zbody)
        zindex = _cir_bytes(items, zindex_off)
        zoom_parts.append((red, pos, zindex_off, bytes(zbody), zindex))
        pos = zindex_off + len(zindex)

    if covered == 0:
        vmin = vmax = 0.0
    head = struct.pack("<IHHQQQHHQQIQ", BIGWIG_MAGIC, 4, len(reductions), ctree_off,
                       data_off, index_off, 0, 0, 0, summary_off, max(max_raw, 1), 0)
    zheads = b"".join(struct.pack("<IIQQ", red, 0, d, ix)
                      for red, d, ix, _b, _i in zoom_parts)
    summary = struct.pack("<Qdddd", covered, vmin, vmax, vsum, vsq)
    tmp = path.with_name(path.name + ".part")
    with open(tmp, "wb") as fh:
        fh.write(head + zheads)
        fh.write(summary)
        fh.write(ctree)
        fh.write(body)
        fh.write(index)
        for _red, _d, _ix, zb, zi in zoom_parts:
            fh.write(zb)
            fh.write(zi)
        fh.write(struct.pack("<I", BIGWIG_MAGIC))     # trailing magic, as UCSC writes
    tmp.replace(path)
    return path


# --------------------------------------------------------------------------- reading


class BigWigReader:
    """Read-only access to a bigWig (thread-safe; decoded blocks are remembered)."""

    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self._fh = open(self.path, "rb")
        self._lock = threading.Lock()
        head = self._read(0, 64)
        (magic, _ver, n_zoom, ctree_off, self._data_off, self._index_off, _fc, _dfc,
         _as, self._summary_off, self._buf_size, _r) = struct.unpack("<IHHQQQHHQQIQ", head)
        if magic != BIGWIG_MAGIC:
            raise ValueError(f"{self.path.name} is not a bigWig file")
        self.zooms = []
        zh = self._read(64, 24 * n_zoom)
        for i in range(n_zoom):
            red, _r2, d_off, ix_off = struct.unpack("<IIQQ", zh[24 * i:24 * (i + 1)])
            self.zooms.append((red, d_off, ix_off))
        self.zooms.sort()
        self._chroms: dict[str, tuple[int, int]] = {}   # name -> (id, length)
        self._read_bpt(ctree_off)
        self._names = {cid: name for name, (cid, _l) in self._chroms.items()}
        self._blocks: dict = {}
        self._memo = None

    def close(self) -> None:
        try:
            self._fh.close()
        except OSError:
            pass

    def _read(self, off: int, size: int) -> bytes:
        with self._lock:
            self._fh.seek(off)
            return self._fh.read(size)

    # chromosomes
    def _read_bpt(self, off: int) -> None:
        magic, _bs, key_size, val_size, _n, _r = struct.unpack("<IIIIQQ", self._read(off, 32))
        if magic != _BPT_MAGIC:
            raise ValueError("bad chromosome tree")

        def node(at: int) -> None:
            is_leaf, _r, count = struct.unpack("<BBH", self._read(at, 4))
            item = key_size + (val_size if is_leaf else 8)
            raw = self._read(at + 4, count * item)
            for j in range(count):
                rec = raw[j * item:(j + 1) * item]
                key = rec[:key_size].rstrip(b"\0").decode(errors="replace")
                if is_leaf:
                    cid, size = struct.unpack("<II", rec[key_size:key_size + 8])
                    self._chroms[key] = (cid, size)
                else:
                    node(struct.unpack("<Q", rec[key_size:key_size + 8])[0])

        node(off + 32)

    def chroms(self) -> dict[str, int]:
        return {name: length for name, (_cid, length) in self._chroms.items()}

    def __contains__(self, name: str) -> bool:
        return name in self._chroms

    # R-tree
    def _blocks_over(self, index_off: int, cid: int, start: int, end: int) -> list:
        got: list = []

        def overlaps(sc, sb, ec, eb) -> bool:
            return (sc, sb) < (cid, end) and (ec, eb) > (cid, start)

        def node(at: int) -> None:
            is_leaf, _r, count = struct.unpack("<BBH", self._read(at, 4))
            size = 32 if is_leaf else 24
            raw = self._read(at + 4, count * size)
            for j in range(count):
                if is_leaf:
                    sc, sb, ec, eb, off, n = struct.unpack("<IIIIQQ", raw[32 * j:32 * j + 32])
                    if overlaps(sc, sb, ec, eb):
                        got.append((off, n))
                else:
                    sc, sb, ec, eb, child = struct.unpack("<IIIIQ", raw[24 * j:24 * j + 24])
                    if overlaps(sc, sb, ec, eb):
                        node(child)

        node(index_off + 48)
        return got

    def _block(self, off: int, size: int) -> bytes:
        got = self._blocks.get(off)
        if got is None:
            raw = self._read(off, size)
            got = zlib.decompress(raw) if self._buf_size else raw
            with self._lock:
                while len(self._blocks) > 256:
                    self._blocks.pop(next(iter(self._blocks)))
                self._blocks[off] = got
        return got

    def _intervals(self, cid: int, start: int, end: int):
        """(starts, ends, values) of the base data over [start, end)."""
        ss, es, vs = [], [], []
        for off, size in self._blocks_over(self._index_off, cid, start, end):
            raw = self._block(off, size)
            p = 0
            while p + 24 <= len(raw):
                (scid, s0, _e0, step, span, typ, _r,
                 count) = struct.unpack("<IIIIIBBH", raw[p:p + 24])
                p += 24
                if typ == 1:
                    a = np.frombuffer(raw, dtype=np.dtype([("s", "<u4"), ("e", "<u4"),
                                                           ("v", "<f4")]),
                                      count=count, offset=p)
                    st, en, va = a["s"].astype(np.int64), a["e"].astype(np.int64), a["v"]
                    p += 12 * count
                elif typ == 2:
                    a = np.frombuffer(raw, dtype=np.dtype([("s", "<u4"), ("v", "<f4")]),
                                      count=count, offset=p)
                    st, va = a["s"].astype(np.int64), a["v"]
                    en = st + span
                    p += 8 * count
                else:
                    va = np.frombuffer(raw, dtype="<f4", count=count, offset=p)
                    st = s0 + step * np.arange(count, dtype=np.int64)
                    en = st + span
                    p += 4 * count
                if scid != cid:
                    continue
                ss.append(st)
                es.append(en)
                vs.append(va)
        if not ss:
            z = np.zeros(0, dtype=np.int64)
            return z, z, np.zeros(0, dtype=np.float32)
        return np.concatenate(ss), np.concatenate(es), np.concatenate(vs)

    def _zoom_records(self, zoom, cid: int, start: int, end: int, full: bool = False):
        """(starts, ends, max values) of zoom records over [start, end); with
        ``full``, (starts, ends, sums, bases covered) for means."""
        _red, _d, ix_off = zoom
        rec_t = np.dtype([("c", "<u4"), ("s", "<u4"), ("e", "<u4"), ("n", "<u4"),
                          ("mn", "<f4"), ("mx", "<f4"), ("sum", "<f4"), ("sq", "<f4")])
        parts = []
        for off, size in self._blocks_over(ix_off, cid, start, end):
            raw = self._block(off, size)
            a = np.frombuffer(raw, dtype=rec_t, count=len(raw) // 32)
            parts.append(a[a["c"] == cid])
        if not parts:
            z = np.zeros(0, dtype=np.int64)
            f = np.zeros(0, dtype=np.float32)
            return (z, z, f, f) if full else (z, z, f)
        a = np.concatenate(parts)
        if full:
            return (a["s"].astype(np.int64), a["e"].astype(np.int64), a["sum"],
                    a["n"].astype(np.float64))
        return a["s"].astype(np.int64), a["e"].astype(np.int64), a["mx"]

    def max_profile(self, chrom: str, start: int, end: int, n: int,
                    empty: float = 0.0) -> np.ndarray | None:
        """Highest value under each of ``n`` columns across [start, end) (``empty``
        where the file has no data). None for a sequence the file does not have."""
        return self.profile(chrom, start, end, n, empty)

    def profile(self, chrom: str, start: int, end: int, n: int, empty: float = 0.0,
                how: str = "max") -> np.ndarray | None:
        """``max_profile``, or with ``how="mean"`` the mean value under each column
        (each base counted once: a GC percent file of 5-base windows has a 100 %
        window under nearly every column of a wide view, so its highest values
        filled the whole track)."""
        got = self._chroms.get(chrom)
        if got is None:
            return None
        cid, length = got
        n = int(n)
        if n <= 0:
            return np.zeros(0, dtype=np.float32)
        mean = how == "mean"
        key = (chrom, int(start), int(end), n, empty if empty == empty else "nan", mean)
        memo = self._memo
        if memo is not None and memo[0] == key:
            return memo[1]
        out = np.full(n, empty, dtype=np.float32)
        a, b = max(0, int(start)), min(length, int(end))
        if b > a and end > start:
            bpp = (end - start) / n
            zoom = None
            # coarsest with >= 8 records per column (a mean: >= 32, since a record
            # across a column edge is shared out by length, as if even inside)
            per = 32 if mean else 8
            for z in self.zooms:
                if z[0] * per <= bpp:
                    zoom = z
            if mean:
                if zoom is not None:
                    s, e, tot, cnt = self._zoom_records(zoom, cid, a, b, full=True)
                else:
                    s, e, v = self._intervals(cid, a, b)
                    cnt = (e - s).astype(np.float64)
                    tot = v.astype(np.float64) * cnt
                out = _columns_mean(s, e, tot, cnt, int(start), int(end), n, empty)
            else:
                s, e, v = (self._zoom_records(zoom, cid, a, b) if zoom is not None
                           else self._intervals(cid, a, b))
                out = _columns_max(s, e, v, int(start), int(end), n, empty)
        self._memo = (key, out)
        return out

    def bins(self, chrom: str) -> tuple[np.ndarray, int] | None:
        """Every value of a fixed-step file for ``chrom`` as one array (from base 0),
        with its step. None when the file has no such data."""
        got = self._chroms.get(chrom)
        if got is None:
            return None
        cid, length = got
        s, e, v = self._intervals(cid, 0, length)
        if not len(s):
            return np.zeros(0, dtype=np.float32), 1
        step = int(np.max(e - s)) or 1     # the last bin of a sequence may be shorter
        out = np.zeros(-(-length // step), dtype=np.float32)
        out[(s // step).astype(np.int64)] = v
        return out, step

    def summary(self) -> dict:
        covered, mn, mx, total, sq = struct.unpack("<Qdddd", self._read(self._summary_off, 40))
        return {"bases": covered, "min": mn, "max": mx, "sum": total, "sum_sq": sq}



def open_bigwig(path: Path) -> BigWigReader:
    """Open a bigWig for drawing.

    Read here rather than through pyBigWig: pyBigWig's ``stats`` walks the index
    and unpacks blocks again for every column (about 200 ms for 1,500 columns),
    while ``BigWigReader`` unpacks each zoom block once (under 10 ms for a 30 Mb
    sequence), with the same values."""
    return BigWigReader(path)
