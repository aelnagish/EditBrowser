"""UCSC tracks kept only as tables in UCSC's database (no file to read), read
through UCSC's data service (https://api.genome.ucsc.edu, ``getData/track``).

qian 2026-12-09 asked why hg19's Chromosome Band, Gap, FISH Clones … were "Can't be
shown here". The data service returns a table's rows for one sequence as JSON, so
the simple kinds can be drawn like a BED file:

- bed (any number of columns), genePred, psl, rmsk, ctgPos, narrowPeak / broadPeak,
  pgSnp, gvf, peptideMapping, factorSource: one feature per row (genePred, psl and
  BED12 rows with their exons / blocks).
- Not read: signal tables (wig, wiggle, bedGraph: millions of 5 bp rows per
  sequence), and kinds the service does not serve (lfs, chain, netAlign, maf,
  expRatio …).

Rules of the service (genome.ucsc.edu/goldenPath/help/api.html): at most about one
request a second, at most 1,000,000 rows a request. So a sequence is asked for once
(then kept in the web cache), requests go one at a time at least a second apart, and
a sequence with more rows than ``MAX_ROWS`` is refused with a note.
"""

from __future__ import annotations

import gzip
import json
import threading
import time
import urllib.parse
from pathlib import Path

from . import genome_tracks as gt
from . import web_files as wf

API = "https://api.genome.ucsc.edu"
GET = f"{API}/getData/track"
MAX_ROWS = 300_000             # rows of one sequence; more: shown as a note instead
GAP_S = 1.0                    # the service asks for at most one request a second

# first word of a UCSC track type -> read through the data service
READABLE = {"bed", "genePred", "psl", "rmsk", "ctgPos", "narrowPeak", "broadPeak",
            "pgSnp", "gvf", "peptideMapping", "factorSource", "bedDetail",
            "bed5FloatScore", "bed6FloatScore", "bedRnaElements"}
TOO_DENSE = {"wig", "wiggle", "bedGraph", "wigMaf"}
NOTE = "Read from UCSC's database, one sequence at a time"
DENSE_NOTE = ("A signal kept in UCSC's database in rows a few bases long: too much "
              "to read through UCSC's data service. Open it on the UCSC site.")

_lock = threading.Lock()
_last = [0.0]


def readable(type_text: str) -> bool:
    return (type_text.split() or [""])[0] in READABLE


def api_url(db: str, track: str) -> str:
    q = urllib.parse.urlencode({"genome": db, "track": track})
    return f"{GET}?{q}"


def is_api_url(url) -> bool:
    try:
        return wf.as_url(str(url)).startswith(GET + "?")
    except Exception:  # noqa: BLE001
        return False


def parts(url: str) -> tuple[str, str]:
    q = urllib.parse.parse_qs(urllib.parse.urlsplit(wf.as_url(url)).query.replace(";", "&"))
    return (q.get("genome") or [""])[0], (q.get("track") or [""])[0]


def folder(url: str) -> Path:
    """Where the sequences of one table are kept: the web cache's track folder."""
    return wf.mirror_path(url).parent


def _cache_file(url: str, chrom: str) -> Path:
    safe = "".join(c if c.isalnum() or c in "._-" else "_" for c in chrom)
    return folder(url) / f"{safe}.json.gz"


def _get_json(url: str) -> dict:
    with _lock:
        wait = _last[0] + GAP_S - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        try:
            text = wf.fetch_text(url, limit=512 * 1024 ** 2)
        finally:
            _last[0] = time.monotonic()
    try:
        data = json.loads(text)
    except ValueError as exc:
        raise gt.TrackError("UCSC's data service sent something unreadable.") from exc
    if isinstance(data, dict) and data.get("error"):
        raise gt.TrackError(f"UCSC: {data['error']}")
    return data


def rows_of(data: dict, track: str) -> list[dict]:
    """The rows of a getData answer (a list under the track's name; split tables
    may give one list per table)."""
    if not isinstance(data, dict):
        return []
    got = data.get(track)
    if isinstance(got, list):
        return [r for r in got if isinstance(r, dict)]
    out = []
    for k, v in data.items():
        if isinstance(v, list) and v and isinstance(v[0], dict):
            out += v
        elif isinstance(v, dict) and k == track:
            for vv in v.values():
                if isinstance(vv, list):
                    out += [r for r in vv if isinstance(r, dict)]
    return out


def chrom_rows(url: str, chrom: str) -> list[dict]:
    """One sequence's rows, from the cache or the data service."""
    f = _cache_file(url, chrom)
    if f.is_file():
        try:
            with gzip.open(f, "rt", encoding="utf-8") as fh:
                return json.load(fh)
        except (OSError, ValueError):
            pass
    db, track = parts(url)
    q = urllib.parse.urlencode({"genome": db, "track": track, "chrom": chrom,
                                "maxItemsOutput": MAX_ROWS + 1})
    data = _get_json(f"{GET}?{q}")
    rows = rows_of(data, track)
    if len(rows) > MAX_ROWS:
        raise gt.TrackError(f"more than {MAX_ROWS:,} rows on {chrom}; too many to "
                            "read from UCSC's data service")
    f.parent.mkdir(parents=True, exist_ok=True)
    tmp = f.with_suffix(".part")
    with gzip.open(tmp, "wt", encoding="utf-8") as fh:
        json.dump(rows, fh)
    tmp.replace(f)
    return rows


def chrom_names(url: str) -> list[str]:
    db, _track = parts(url)
    f = folder(url) / "chromosomes.json"
    try:
        return json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        pass
    data = _get_json(f"{API}/list/chromosomes?" + urllib.parse.urlencode({"genome": db}))
    names = list((data.get("chromosomes") or {}).keys()) if isinstance(data, dict) else []
    if names:
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(names), encoding="utf-8")
    return names


# --------------------------------------------------------------------------- rows

def _ints(text) -> list[int]:
    if isinstance(text, list):
        return [int(x) for x in text]
    return [int(x) for x in str(text or "").split(",") if x.strip()]


def _first(row: dict, *keys):
    for k in keys:
        if k in row and row[k] not in (None, ""):
            return row[k]
    return None


_USED = {"bin", "chrom", "chromStart", "chromEnd", "name", "score", "strand",
         "thickStart", "thickEnd", "itemRgb", "reserved", "blockCount", "blockSizes",
         "chromStarts", "txStart", "txEnd", "cdsStart", "cdsEnd", "exonCount",
         "exonStarts", "exonEnds", "tName", "tStart", "tEnd", "tStarts", "qStarts",
         "genoName", "genoStart", "genoEnd", "name2", "exonFrames"}


def bed_cols(row: dict, chrom: str) -> tuple[list[str], dict]:
    """A data-service row as BED12 columns (strings) and the other columns (for the
    hover card). Handles bed, genePred, psl, rmsk and ctgPos rows."""
    start = _first(row, "chromStart", "txStart", "tStart", "genoStart", "start")
    end = _first(row, "chromEnd", "txEnd", "tEnd", "genoEnd", "end")
    if start is None or end is None:
        return [], {}
    start, end = int(start), int(end)
    name = _first(row, "name", "qName", "repName", "contig", "id") or ""
    strand = str(row.get("strand") or ".")
    if len(strand) == 2:                       # psl: query and target strand
        strand = "-" if strand.count("-") == 1 else "+"
    score = row.get("score", row.get("swScore", "0"))
    cols = [chrom, str(start), str(end), str(name), str(score if score is not None else 0),
            strand if strand in "+-" else "."]
    starts = sizes = None
    if "exonStarts" in row:                    # genePred
        s, e = _ints(row["exonStarts"]), _ints(row["exonEnds"])
        starts, sizes = [a - start for a in s], [b - a for a, b in zip(s, e)]
        ts, te = int(row.get("cdsStart", start)), int(row.get("cdsEnd", start))
    elif "tStarts" in row and "blockSizes" in row:   # psl
        s, z = _ints(row["tStarts"]), _ints(row["blockSizes"])
        if row.get("strand", "+")[-1:] == "-" and "tSize" in row:
            ts_ = int(row["tSize"])           # minus target: blocks from the end
            s = [ts_ - a - b for a, b in zip(s, z)][::-1]
            z = z[::-1]
        starts, sizes = [a - start for a in s], z
        ts, te = start, start
    elif "chromStarts" in row and "blockSizes" in row:  # bed12
        starts, sizes = _ints(row["chromStarts"]), _ints(row["blockSizes"])
        ts = int(row.get("thickStart", start))
        te = int(row.get("thickEnd", start))
    else:
        ts = int(row.get("thickStart", start)) if "thickStart" in row else None
        te = int(row.get("thickEnd", start)) if "thickEnd" in row else None
    if starts is not None and sizes and len(starts) == len(sizes):
        cols += [str(ts), str(te), "0", str(len(sizes)),
                 ",".join(map(str, sizes)) + ",", ",".join(map(str, starts)) + ","]
    elif ts is not None and te is not None:
        cols += [str(ts), str(te)]
    extra = {}
    for k, v in row.items():
        if k in _USED or v in (None, "", ".", "-1"):
            continue
        if isinstance(v, (list, dict)):
            continue
        extra[k] = str(v)
    if row.get("name2"):
        extra.setdefault("gene", str(row["name2"]))
    if row.get("strand") and len(str(row["strand"])) == 2:
        extra["strand"] = str(row["strand"])
    return cols, extra


def features(rows: list[dict], chrom: str, seen: dict) -> list:
    from .feature_rows import bed_row_features

    out = []
    genepred = bool(rows) and "exonStarts" in rows[0]
    if genepred:
        from .bigbed import genepred_features

        table = []
        for r in rows:
            cols, _extra = bed_cols(r, chrom)
            if len(cols) >= 12:
                table.append(cols + [str(r.get("name2") or "")])
        names = ["chrom", "chromStart", "chromEnd", "name", "score", "strand",
                 "thickStart", "thickEnd", "reserved", "blockCount", "blockSizes",
                 "chromStarts", "name2"]
        return genepred_features(table, names, seen)
    for r in rows:
        cols, extra = bed_cols(r, chrom)
        if cols:
            out += bed_row_features(cols, seen, source="UCSC", extra=extra or None)
    return out


# --------------------------------------------------------------------------- track

class _Web:
    """What a web track keeps in ``t.web``: here only its address."""

    def __init__(self, url: str) -> None:
        self.url = url


def _track_class():
    from .bigbed import _LazyAnnotation
    from .web_tracks import _WebLazyMixin

    class UcscApiTrack(_WebLazyMixin, _LazyAnnotation):
        """A UCSC database table, read one sequence at a time through the data
        service (on a worker: the window thread never waits)."""

        format = "annotation"

        def __init__(self, url: str, names) -> None:
            path = wf.mirror_path(url)
            gt.Track.__init__(self, path, parts(url)[1])
            self._web_init(_Web(url))
            self.url = url
            self._seen: dict = {}
            self._db_names: dict = {}
            self._setup(names)

        def _db_chrom(self, chrom: str) -> str:
            """UCSC's name for the genome's sequence (a local NCBI FASTA says
            NC_051336.1 where UCSC says chr1: ``genome_links`` aliases)."""
            if not gt._ALIASES.get(chrom):  # noqa: SLF001 - no other names known
                return chrom
            got = self._db_names.get(chrom)
            if got is None:
                try:
                    got = gt.match_chrom(chrom_names(self.url), chrom) or chrom
                except Exception:  # noqa: BLE001 - asked as it is
                    got = chrom
                self._db_names[chrom] = got
            return got

        def _local_ready(self, chrom: str) -> bool:
            if gt._ALIASES.get(chrom) and not (folder(self.url) / "chromosomes.json").is_file():  # noqa: SLF001
                return False
            return _cache_file(self.url, self._db_chrom(chrom)).is_file()

        def _features(self, chrom: str) -> list:
            return features(chrom_rows(self.url, self._db_chrom(chrom)), chrom, self._seen)

    return UcscApiTrack


_cls = []


def open_api_track(url: str, *, reference_names=(), settings=None):
    url = wf.as_url(url)
    db, track = parts(url)
    if not db or not track:
        raise gt.TrackError(f"Not a UCSC table address: {url}")
    names = list(reference_names or ())
    if not names:
        try:
            names = chrom_names(url)
        except wf.WebError as exc:
            raise gt.TrackError(str(exc)) from exc
    if not names:
        raise gt.TrackError(f"No sequences known for {db}.")
    # the cache file says where it came from (so the track's address is known)
    p = wf.mirror_path(url)
    p.parent.mkdir(parents=True, exist_ok=True)
    mp = wf.meta_path(p)
    if not mp.is_file():
        mp.write_text(json.dumps({"url": url, "api": True, "whole": True}), encoding="utf-8")
    if not _cls:
        _cls.append(_track_class())
    t = _cls[0](url, names)
    st = dict(settings or {})
    st.setdefault("url", url)
    t.settings.update(st)
    if st.get("label"):
        t.name = str(st["label"])
    return t
