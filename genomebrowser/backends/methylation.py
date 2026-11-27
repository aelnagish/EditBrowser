"""Per-site methylation calls: modkit bedMethyl (ONT) and Bismark (EM-seq, bisulfite).

Three file layouts are read, told apart by their columns (``sniff``):

* **bedMethyl** from ``modkit pileup``: chrom, start (0-based), end, modification
  code (``m``, ``h``, ``a``…, with the motif after a comma when several motifs were
  asked for), score, strand, …, column 10 = valid coverage, column 12 = reads with
  the modification. The percentage is taken from the two counts, so it does not
  matter whether column 11 holds a fraction or a percentage.
* **Bismark coverage** (``.cov``): chrom, start (1-based), end, percent, reads
  methylated, reads unmethylated.
* **Bismark cytosine report** (``CX_report`` / ``CpG_report``): chrom, position
  (1-based), strand, reads methylated, reads unmethylated, context, trinucleotide.

A site's context (CG, CHG, CHH) comes from the file when it says so (cytosine
report; a bedMethyl made with motifs) and from the reference otherwise.

A file small enough is read whole. A bgzipped file with a tabix index is read by
window, so a whole-genome cytosine report of tens of gigabytes opens at once.

No Qt here. Developer: Abdullah Yusuf
"""

from __future__ import annotations

import gzip
import os
from collections import OrderedDict
from pathlib import Path

import numpy as np

CONTEXTS = ("CG", "CHG", "CHH")
ALL = "all"                       # every site, whatever its context
UNKNOWN = 255                     # context code of a site not yet (or never) classified
FORMATS = ("bedmethyl", "bismark_cov", "bismark_cx")
# files read whole up to this size on disk; larger ones need a tabix index
WHOLE_FILE_LIMIT = 1_500_000_000
WHOLE_GZ_LIMIT = 300_000_000
BLOCK = 1 << 17                   # an indexed file is read in blocks of 131,072 bp
MAX_BLOCKS = 8                    # wider views (over 1 Mb) are sampled, not read in full
SAMPLE_BP = 200                   # bases read at each place of a sampled view
SAMPLE_CELLS = 400                # places read across a sampled view, at least
_BLOCK_CACHE = 96
_SAMPLE_CACHE = 60_000
CONTEXT_COLORS = {"CG": "#c0392b", "CHG": "#2e6fb7", "CHH": "#3a9a5c", ALL: "#7d5ba6"}
MOD_NAMES = {"m": "5mC", "h": "5hmC", "a": "6mA", "f": "5fC", "c": "5caC"}
SNIFF_SUFFIXES = (".bed", ".bed.gz", ".bedmethyl", ".bedmethyl.gz", ".cov", ".cov.gz",
                  ".txt", ".txt.gz", ".tsv", ".tsv.gz")


class MethylationError(RuntimeError):
    """The file cannot be shown; the message says why and what to do."""


def _open_text(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def _is_int(text: str) -> bool:
    return text.isdigit()


def line_format(fields: list[str]) -> str | None:
    """Which of the three layouts one line (already split on blanks) has."""
    n = len(fields)
    if (n >= 12 and _is_int(fields[1]) and _is_int(fields[2]) and fields[5] in "+-."
            and len(fields[5]) == 1 and _is_int(fields[9]) and _is_int(fields[11])
            and fields[3][:1].isalnum()):
        return "bedmethyl"
    if (n in (6, 7) and _is_int(fields[1]) and fields[2] in ("+", "-")
            and _is_int(fields[3]) and _is_int(fields[4])
            and fields[5].upper() in ("CG", "CHG", "CHH", "CPG")):
        return "bismark_cx"
    if n == 6 and _is_int(fields[1]) and _is_int(fields[2]) and _is_int(fields[4]) \
            and _is_int(fields[5]):
        try:
            pct = float(fields[3])
        except ValueError:
            return None
        return "bismark_cov" if 0.0 <= pct <= 100.0 else None
    return None


def sniff(path: Path, lines: int = 40) -> str | None:
    """The file's layout from its first data lines, None when it is none of them."""
    seen: dict[str, int] = {}
    try:
        with _open_text(Path(path)) as fh:
            k = 0
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                fmt = line_format(line.split())
                if fmt is None:
                    return None
                seen[fmt] = seen.get(fmt, 0) + 1
                k += 1
                if k >= lines:
                    break
    except (OSError, EOFError, UnicodeError):
        return None
    return max(seen, key=seen.get) if len(seen) == 1 else None


def _ctx_code(name: str) -> int:
    name = name.upper()
    if name in ("CG", "CPG"):
        return 0
    if name == "CHG":
        return 1
    if name == "CHH":
        return 2
    return UNKNOWN


def parse_line(fmt: str, f: list[str]):
    """(chrom, pos0, strand, context code, reads modified, reads in all, mod code)
    of one line, or None when the line holds no usable call."""
    try:
        if fmt == "bedmethyl":
            total = int(f[9])
            if total <= 0:
                return None
            code = f[3]
            ctx = UNKNOWN
            if "," in code:                     # "m,CHG,0": the motif says the context
                parts = code.split(",")
                code = parts[0]
                ctx = _ctx_code(parts[1]) if len(parts) > 1 else UNKNOWN
            strand = 1 if f[5] == "+" else -1 if f[5] == "-" else 0
            return f[0], int(f[1]), strand, ctx, int(f[11]), total, code
        if fmt == "bismark_cx":
            mod, unmod = int(f[3]), int(f[4])
            if mod + unmod <= 0:
                return None
            return (f[0], int(f[1]) - 1, 1 if f[2] == "+" else -1, _ctx_code(f[5]),
                    mod, mod + unmod, "m")
        mod, unmod = int(f[4]), int(f[5])       # bismark_cov
        if mod + unmod <= 0:
            return None
        return f[0], int(f[1]) - 1, 0, UNKNOWN, mod, mod + unmod, "m"
    except (ValueError, IndexError):
        return None


class Sites:
    """The calls of one sequence (or one window of it), in order of position."""

    __slots__ = ("pos", "strand", "ctx", "mod", "tot", "code")

    def __init__(self, pos, strand, ctx, mod, tot, code) -> None:
        order = np.argsort(pos, kind="stable")
        self.pos = np.asarray(pos, dtype=np.int64)[order]
        self.strand = np.asarray(strand, dtype=np.int8)[order]
        self.ctx = np.asarray(ctx, dtype=np.uint8)[order]
        self.mod = np.asarray(mod, dtype=np.float64)[order]
        self.tot = np.asarray(tot, dtype=np.float64)[order]
        self.code = np.asarray(code, dtype=np.uint8)[order]     # ord of the mod code

    def __len__(self) -> int:
        return len(self.pos)

    @classmethod
    def empty(cls) -> "Sites":
        return cls([], [], [], [], [], [])

    @classmethod
    def from_rows(cls, rows: list) -> "Sites":
        if not rows:
            return cls.empty()
        cols = list(zip(*rows))
        return cls(cols[0], cols[1], cols[2], cols[3], cols[4],
                   [ord(c[:1] or "m") for c in cols[5]])


def classify(fasta: np.ndarray, entry, sites: Sites) -> None:
    """Fill in the context of the sites that do not have one, from the reference.

    ``fasta`` is the FASTA file as bytes (a memory map), ``entry`` the sequence's
    index line (length, offset, line_bases, line_bytes). A site whose strand the
    file does not give takes it from the base there: C is the forward strand, G the
    reverse. A site that is not a cytosine keeps ``UNKNOWN``."""
    todo = np.flatnonzero(sites.ctx == UNKNOWN)
    if not len(todo) or entry is None or entry.line_bases <= 0:
        return
    pos = sites.pos[todo]
    length = int(entry.length)
    lb, lB, off = int(entry.line_bases), int(entry.line_bytes), int(entry.offset)

    def base(p: np.ndarray) -> np.ndarray:
        ok = (p >= 0) & (p < length)
        q = np.where(ok, p, 0)
        at = off + (q // lb) * lB + q % lb
        at = np.minimum(at, len(fasta) - 1)
        b = np.asarray(fasta[at]) & 0xDF                 # upper case
        return np.where(ok, b, 0)

    C, G = ord("C"), ord("G")
    here = base(pos)
    strand = sites.strand[todo].copy()
    strand = np.where(strand == 0, np.where(here == C, 1, np.where(here == G, -1, 0)),
                      strand).astype(np.int8)
    fwd, rev = strand == 1, strand == -1
    n1 = np.where(fwd, base(pos + 1), base(pos - 1))
    n2 = np.where(fwd, base(pos + 2), base(pos - 2))
    partner = np.where(fwd, G, C)                        # the G of CG, read on that strand
    is_c = (fwd & (here == C)) | (rev & (here == G))
    known = np.isin(n1, (65, 67, 71, 84)) & np.isin(n2, (65, 67, 71, 84))
    ctx = np.full(len(todo), UNKNOWN, dtype=np.uint8)
    cg = is_c & (n1 == partner)
    ctx[cg] = 0
    chg = is_c & ~cg & known & (n2 == partner)
    ctx[chg] = 1
    ctx[is_c & ~cg & ~chg & known] = 2
    sites.ctx[todo] = ctx
    sites.strand[todo] = strand


def summarize(sites: Sites, start: int, end: int, n: int, *, context: str = ALL,
              code: str = "m", min_cov: int = 1) -> np.ndarray:
    """Percent methylated in each of ``n`` columns of [start, end): reads modified
    over reads in all, summed over the column's sites. NaN where it has none."""
    out = np.full(max(0, n), np.nan, dtype=np.float32)
    if n <= 0 or end <= start or not len(sites):
        return out
    lo, hi = np.searchsorted(sites.pos, [start, end])
    if hi <= lo:
        return out
    keep = sites.code[lo:hi] == ord(code[:1])
    if context != ALL:
        keep &= sites.ctx[lo:hi] == _ctx_code(context)
    if min_cov > 1:
        keep &= sites.tot[lo:hi] >= min_cov
    if not keep.any():
        return out
    pos = sites.pos[lo:hi][keep]
    col = np.minimum(((pos - start) * n) // (end - start), n - 1)
    mod = np.bincount(col, weights=sites.mod[lo:hi][keep], minlength=n)
    tot = np.bincount(col, weights=sites.tot[lo:hi][keep], minlength=n)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(tot > 0, 100.0 * mod / tot, np.nan).astype(np.float32)
    return out


def index_help(path: Path, fmt: str) -> str:
    """The commands that make a file readable by window."""
    name = Path(path).name
    plain = name[:-3] if name.lower().endswith(".gz") else name
    cat = "gzip -dc" if name.lower().endswith(".gz") else "cat"
    if fmt == "bedmethyl":
        sort, tabix = "sort -k1,1 -k2,2n", "tabix -p bed"
    elif fmt == "bismark_cx":
        sort, tabix = "sort -k1,1 -k2,2n", "tabix -s 1 -b 2 -e 2"
    else:
        sort, tabix = "sort -k1,1 -k2,2n", "tabix -s 1 -b 2 -e 3"
    return (f"{cat} {name} | {sort} | bgzip > {plain}.bgz.gz\n"
            f"{tabix} {plain}.bgz.gz")


def tabix_index_of(path: Path) -> Path | None:
    for ext in (".tbi", ".csi"):
        p = Path(str(path) + ext)
        if p.is_file():
            return p
    return None


class MethylationFile:
    """One file, shared by the tracks that show its contexts."""

    def __init__(self, path: Path, reference_fasta: Path | None = None,
                 progress=None, cancel=None) -> None:
        self.path = Path(path)
        fmt = sniff(self.path)
        if fmt is None:
            raise MethylationError(
                f"{self.path.name} is not a modkit bedMethyl, a Bismark coverage file or "
                "a Bismark cytosine report.")
        self.format = fmt
        self._fasta_path = Path(reference_fasta) if reference_fasta else None
        self._fasta = None
        self._fai = None
        self._classified: set[str] = set()
        self._classified_as: set[tuple[str, str]] = set()
        self._whole: dict[str, Sites] | None = None
        self._tabix = None
        self._blocks: OrderedDict = OrderedDict()
        self._samples: dict = {}
        self._contigs: list[str] = []
        size = self.path.stat().st_size
        gz = self.path.name.lower().endswith(".gz")
        if gz and tabix_index_of(self.path) is not None:
            self._open_tabix()
        elif size > (WHOLE_GZ_LIMIT if gz else WHOLE_FILE_LIMIT):
            raise MethylationError(
                f"{self.path.name} is {size / 1e9:.1f} GB: too large to read whole. "
                "Sort it, compress it with bgzip and index it with tabix, then add the "
                ".gz file:\n\n" + index_help(self.path, fmt))
        else:
            self._read_whole(progress, cancel)
        self.pairs = self._find_pairs()

    # reading ------------------------------------------------------------------

    def _open_tabix(self) -> None:
        try:
            import pysam
        except ImportError as exc:                       # pragma: no cover
            raise MethylationError("pysam is needed to read an indexed file.") from exc
        try:
            self._tabix = pysam.TabixFile(str(self.path))
            self._contigs = list(self._tabix.contigs)
        except (OSError, ValueError) as exc:
            raise MethylationError(f"Cannot open {self.path.name} by its index: {exc}") from exc

    def _read_whole(self, progress, cancel) -> None:
        rows: dict[str, list] = {}
        size = max(1, self.path.stat().st_size)
        fmt = self.format
        try:
            with _open_text(self.path) as fh:
                raw = getattr(fh, "buffer", fh)
                raw = getattr(raw, "fileobj", raw)        # the compressed file under gzip
                for k, line in enumerate(fh):
                    if not (k & 0xFFFF):
                        if cancel is not None and cancel():
                            raise MethylationError("Cancelled.")
                        if progress is not None:
                            try:
                                progress("Reading…", min(0.99, raw.tell() / size))
                            except (OSError, ValueError, AttributeError):
                                pass
                    if line[:1] in "#tb" and line.startswith(("#", "track", "browser")):
                        continue
                    got = parse_line(fmt, line.split())
                    if got is not None:
                        rows.setdefault(got[0], []).append(got[1:])
        except (OSError, EOFError) as exc:
            raise MethylationError(f"Cannot read {self.path.name}: {exc}") from exc
        if not rows:
            raise MethylationError(f"No methylation calls found in {self.path.name}.")
        self._whole = {c: Sites.from_rows(r) for c, r in rows.items()}
        self._contigs = list(self._whole)

    def _fetch_tabix(self, chrom: str, start: int, end: int) -> Sites:
        rows = []
        fmt = self.format
        try:
            for line in self._tabix.fetch(chrom, max(0, start), max(start + 1, end)):
                got = parse_line(fmt, line.split())
                if got is not None and start <= got[1] < end:
                    rows.append(got[1:])
        except (ValueError, OSError):
            pass
        return Sites.from_rows(rows)

    # context from the reference -------------------------------------------------

    def _reference(self, ref_id: str):
        if self._fasta_path is None:
            return None, None
        if self._fai is None:
            from genomebrowser.backends import genome_tracks as gt

            try:
                self._fai = gt.fasta_index(self._fasta_path)
                self._fasta = np.memmap(self._fasta_path, dtype=np.uint8, mode="r")
            except (OSError, ValueError, gt.TrackError):
                self._fai, self._fasta_path = {}, None
                return None, None
        return self._fasta, self._fai.get(ref_id)

    def _classify(self, ref_id: str, sites: Sites) -> None:
        fasta, entry = self._reference(ref_id)
        if fasta is not None and entry is not None:
            classify(fasta, entry, sites)

    # what the file holds ---------------------------------------------------------

    def contigs(self) -> list[str]:
        return list(self._contigs)

    def has_reference(self) -> bool:
        return self._fasta_path is not None

    def needs_reference(self) -> bool:
        """True when the file itself does not say each site's context."""
        return self.format == "bismark_cov" or (
            self.format == "bedmethyl" and not self._motif_coded)

    def _find_pairs(self) -> list[tuple[str, str]]:
        """(mod code, context) of the tracks worth offering, in a fixed order."""
        codes: list[str] = []
        ctx_seen: set[int] = set()
        self._motif_coded = False

        def look(chrom: str, s: Sites) -> None:
            for c in np.unique(s.code).tolist():
                if chr(c) not in codes:
                    codes.append(chr(c))
            if UNKNOWN in s.ctx:
                self._file_gives_context = False
            elif len(s):
                self._motif_coded = self.format == "bedmethyl"
            # the reference fills in what the file leaves out (when the names agree)
            self._classify(chrom, s)
            ctx_seen.update(np.unique(s.ctx).tolist())

        self._file_gives_context = True
        if self._whole is not None:
            for chrom, s in self._whole.items():
                look(chrom, s)
                self._classified.add(chrom)
        else:
            for chrom in self._contigs[:3]:
                rows = []
                try:
                    for k, line in enumerate(self._tabix.fetch(chrom)):
                        got = parse_line(self.format, line.split())
                        if got is not None:
                            rows.append(got[1:])
                        if k >= 20_000:
                            break
                except (ValueError, OSError):
                    continue
                look(chrom, Sites.from_rows(rows))
        codes = codes or ["m"]
        # 5mC first, then the other cytosine modifications, then the rest
        codes.sort(key=lambda c: ("mhfc".index(c) if c in "mhfc" else 9, c))
        found = sorted(c for c in ctx_seen if c != UNKNOWN)
        pairs: list[tuple[str, str]] = []
        for code in codes:
            if code not in ("m", "h", "f", "c"):          # not a cytosine: no C context
                pairs.append((code, ALL))
            elif found and (self._whole is not None or self._file_gives_context):
                # every site was looked at (or the file names each one's context)
                pairs += [(code, CONTEXTS[c]) for c in found]
            elif self.has_reference() or found:
                pairs += [(code, c) for c in CONTEXTS]
            else:
                pairs.append((code, ALL))
        return pairs

    # values ------------------------------------------------------------------------

    def _whole_sites(self, chrom: str, ref_id: str) -> Sites:
        s = self._whole[chrom]
        if (chrom, ref_id) not in self._classified_as:
            # the reference may name the sequence differently from the file
            self._classified_as.add((chrom, ref_id))
            self._classify(ref_id, s)
        return s

    def _block(self, chrom: str, ref_id: str, k: int) -> Sites:
        key = (chrom, k)
        got = self._blocks.get(key)
        if got is None:
            got = self._fetch_tabix(chrom, k * BLOCK, (k + 1) * BLOCK)
            self._classify(ref_id, got)
            self._blocks[key] = got
            while len(self._blocks) > _BLOCK_CACHE:
                self._blocks.popitem(last=False)
        else:
            self._blocks.move_to_end(key)
        return got

    def _sample(self, chrom: str, ref_id: str, step: int, k: int) -> Sites:
        """The sites of the short stretch read at place ``k`` of the grid of ``step``
        bases (every context and modification: the tracks of a file share it)."""
        key = (chrom, step, k)
        got = self._samples.get(key)
        if got is None:
            a = k * step
            got = self._fetch_tabix(chrom, a, a + min(step, SAMPLE_BP))
            self._classify(ref_id, got)
            if len(self._samples) > _SAMPLE_CACHE:
                self._samples.clear()
            self._samples[key] = got
        return got

    def sampled(self, start: int, end: int) -> bool:
        """True when a view this wide shows a sample of its sites, not all of them."""
        return self._tabix is not None and (end - start) > MAX_BLOCKS * BLOCK

    def signal(self, chrom: str, ref_id: str, start: int, end: int, n: int, *,
               context: str = ALL, code: str = "m", min_cov: int = 1) -> np.ndarray:
        """Percent methylated per column (see ``summarize``)."""
        start, end = int(start), int(end)
        if n <= 0 or end <= start:
            return np.full(max(0, n), np.nan, dtype=np.float32)
        if self._whole is not None:
            if chrom not in self._whole:
                return np.full(n, np.nan, dtype=np.float32)
            return summarize(self._whole_sites(chrom, ref_id), start, end, n,
                             context=context, code=code, min_cov=min_cov)
        if not self.sampled(start, end):
            mod = np.zeros(n)
            tot = np.zeros(n)
            for k in range(start // BLOCK, (end - 1) // BLOCK + 1):
                s = self._block(chrom, ref_id, k)
                lo, hi = np.searchsorted(s.pos, [start, end])
                if hi <= lo:
                    continue
                keep = s.code[lo:hi] == ord(code[:1])
                if context != ALL:
                    keep &= s.ctx[lo:hi] == _ctx_code(context)
                if min_cov > 1:
                    keep &= s.tot[lo:hi] >= min_cov
                col = np.minimum(((s.pos[lo:hi][keep] - start) * n) // (end - start), n - 1)
                mod += np.bincount(col, weights=s.mod[lo:hi][keep], minlength=n)
                tot += np.bincount(col, weights=s.tot[lo:hi][keep], minlength=n)
            with np.errstate(invalid="ignore", divide="ignore"):
                return np.where(tot > 0, 100.0 * mod / tot, np.nan).astype(np.float32)
        # a wide view: a short stretch read at each place of a grid that does not
        # move with the view, so scrolling reuses what was read. The grid has a few
        # hundred places across the view; a place fills the columns it spans.
        span = end - start
        cells = min(n, SAMPLE_CELLS)
        step = 1
        while step * 2 * cells <= span:
            step *= 2
        mod = np.zeros(n)
        tot = np.zeros(n)
        want = ord(code[:1])
        for k in range(start // step, (end - 1) // step + 1):
            s = self._sample(chrom, ref_id, step, k)
            if not len(s):
                continue
            keep = s.code == want
            if context != ALL:
                keep &= s.ctx == _ctx_code(context)
            if min_cov > 1:
                keep &= s.tot >= min_cov
            t_ = float(s.tot[keep].sum())
            if t_ <= 0:
                continue
            c0 = min(n - 1, max(0, ((k * step - start) * n) // span))
            c1 = min(n - 1, max(c0, (((k + 1) * step - 1 - start) * n) // span))
            mod[c0:c1 + 1] += float(s.mod[keep].sum())
            tot[c0:c1 + 1] += t_
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(tot > 0, 100.0 * mod / tot, np.nan).astype(np.float32)

    def region_totals(self, chrom: str, ref_id: str, start: int, end: int, *,
                      code: str = "m", min_cov: int = 1) -> dict[str, tuple[int, float, float]]:
        """For a region read in full: context -> (sites, reads modified, reads in
        all). Empty when the region is too wide to read in full."""
        if self.sampled(start, end):
            return {}
        parts: list[Sites] = []
        if self._whole is not None:
            if chrom in self._whole:
                parts.append(self._whole_sites(chrom, ref_id))
        else:
            parts = [self._block(chrom, ref_id, k)
                     for k in range(start // BLOCK, (max(start, end - 1)) // BLOCK + 1)]
        out: dict[str, tuple[int, float, float]] = {}
        for s in parts:
            lo, hi = np.searchsorted(s.pos, [start, end])
            keep = s.code[lo:hi] == ord(code[:1])
            if min_cov > 1:
                keep &= s.tot[lo:hi] >= min_cov
            for name, c in (("CG", 0), ("CHG", 1), ("CHH", 2), ("other", UNKNOWN)):
                k_ = keep & (s.ctx[lo:hi] == c)
                if k_.any():
                    old = out.get(name, (0, 0.0, 0.0))
                    out[name] = (old[0] + int(k_.sum()),
                                 old[1] + float(s.mod[lo:hi][k_].sum()),
                                 old[2] + float(s.tot[lo:hi][k_].sum()))
        return out


_OPEN: dict = {}


def open_file(path: Path, reference_fasta: Path | None = None, progress=None,
              cancel=None) -> MethylationFile:
    """The file, read once however many tracks show it (until it changes on disk)."""
    path = Path(path)
    st = os.stat(path)
    key = (str(path.resolve()), st.st_mtime_ns, st.st_size,
           str(reference_fasta) if reference_fasta else "")
    got = _OPEN.get(key)
    if got is None:
        for old in [k for k in _OPEN if k[0] == key[0]]:
            del _OPEN[old]
        got = _OPEN[key] = MethylationFile(path, reference_fasta, progress, cancel)
    return got
