"""Every genome UCSC offers, to search by name: its own browser genomes (hg38, mm39…,
from the UCSC API) and the GenArk assembly hubs (about 55,000 NCBI assemblies, from
``hubs/UCSC_GI.assemblyHubList.txt``).

Both lists are downloaded when first needed and kept in the web cache
(``<cache>/catalog/``); they are read again when older than a week, and an old copy
is used when the network is down. Nothing about a genome is fetched until it is
picked: a UCSC genome's tracks come from the API (``/list/tracks``), a GenArk
genome's from its hub (``track_hubs``).
"""

from __future__ import annotations

import json
import re
import time
from dataclasses import dataclass
from pathlib import Path

from . import track_hubs as th
from . import web_files as wf

API = "https://api.genome.ucsc.edu"
GENARK_LIST = f"{th.UCSC_DOWNLOAD}/hubs/UCSC_GI.assemblyHubList.txt"
UCSC_LIST = f"{API}/list/ucscGenomes"
MAX_AGE = 7 * 24 * 3600          # lists are read again after a week


@dataclass
class Entry:
    key: str                     # UCSC db (hg38) or GenArk accession (GCF_…)
    source: str                  # "ucsc" or "genark"
    name: str                    # common name ("Human")
    scientific: str = ""
    assembly: str = ""           # "GRCh38", "Dec. 2013 (GRCh38/hg38)"
    group: str = ""              # GenArk clade, or "UCSC"
    taxid: str = ""
    legacy: bool = False         # GenArk: replaced by a newer assembly
    rank: int = 0                # UCSC's own order (lower first)
    default_pos: str = ""        # UCSC: where its browser opens

    @property
    def address(self) -> str:
        """What the Open genome window reads for it."""
        return self.key

    def title(self) -> str:
        return f"{self.name} ({self.key})" if self.name else self.key

    def detail(self) -> str:
        bits = [self.scientific, self.assembly]
        if self.source == "ucsc":
            bits.append("UCSC browser genome")
        else:
            bits.append(f"GenArk, {self.group}" if self.group else "GenArk")
        if self.legacy:
            bits.append("older assembly")
        return ", ".join(b for b in bits if b)

    def words(self) -> str:
        return " ".join((self.key, self.name, self.scientific, self.assembly,
                         self.group, self.taxid)).lower()


def _dir() -> Path:
    d = wf.cache_root() / "catalog"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _cached(url: str, name: str, *, refresh: bool = False, cancel=None) -> Path:
    """``url`` downloaded to the catalog folder; reused for a week; the old copy
    when the server cannot be reached."""
    dest = _dir() / name
    fresh = dest.is_file() and time.time() - dest.stat().st_mtime < MAX_AGE
    if fresh and not refresh:
        return dest
    try:
        wf.download(url, dest, cancel=cancel)
    except wf.WebError:
        if dest.is_file():
            return dest
        raise
    return dest


def parse_genark(text: str) -> list[Entry]:
    out = []
    for line in text.splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) < 6:
            continue
        acc, asm, sci, common, taxid, clade = (x.strip() for x in f[:6])
        legacy = clade.endswith("(L)")
        out.append(Entry(acc, "genark", common or sci, sci, asm,
                         clade.replace("(L)", "").strip(), taxid, legacy))
    return out


def parse_ucsc(data: dict) -> list[Entry]:
    out = []
    genomes = data.get("ucscGenomes", data) if isinstance(data, dict) else {}
    for db, g in genomes.items():
        if not isinstance(g, dict) or not g.get("active", 1):
            continue
        out.append(Entry(db, "ucsc", g.get("organism") or g.get("genome") or db,
                         g.get("scientificName", ""), g.get("description", ""),
                         "UCSC", str(g.get("taxId", "") or ""),
                         rank=int(g.get("orderKey", 0) or 0),
                         default_pos=str(g.get("defaultPos", "") or "")))
    out.sort(key=lambda e: e.rank)
    return out


def load(*, refresh: bool = False, cancel=None) -> tuple[list[Entry], list[str]]:
    """(UCSC genomes then GenArk ones, notes on lists that could not be read)."""
    entries: list[Entry] = []
    notes: list[str] = []
    try:
        p = _cached(UCSC_LIST, "ucscGenomes.json", refresh=refresh, cancel=cancel)
        entries += parse_ucsc(json.loads(p.read_text(encoding="utf-8")))
    except (wf.WebError, OSError, ValueError) as exc:
        if str(exc) == "Cancelled.":
            raise
        notes.append(f"UCSC genomes: {exc}")
    try:
        p = _cached(GENARK_LIST, "UCSC_GI.assemblyHubList.txt", refresh=refresh,
                    cancel=cancel)
        entries += parse_genark(p.read_text(encoding="utf-8", errors="replace"))
    except (wf.WebError, OSError) as exc:
        if str(exc) == "Cancelled.":
            raise
        notes.append(f"GenArk genomes: {exc}")
    return entries, notes


_ACC = re.compile(r"^gc[af]_\d{9}(\.\d+)?$")


def search(entries: list[Entry], text: str, limit: int = 300,
           older: bool = False) -> list[Entry]:
    """Genomes matching every word of ``text`` (name, species, assembly, accession,
    db, clade, taxon id). Exact db / accession first, then the name itself, then
    names holding it as a word; UCSC genomes before RefSeq (GCF) before GenBank; older (replaced) assemblies last
    unless ``older``."""
    q = text.strip().lower()
    if not q:
        return []
    words = q.split()
    exact_acc = bool(_ACC.match(q))
    hits = []
    # a species with many assemblies is a well-studied one: listed first in a tie
    many: dict[str, int] = {}
    for e in entries:
        w = e.words()
        if not all(x in w for x in words):
            continue
        key = e.key.lower()
        base = e.name.lower().split(" (")[0]          # "human (T2T 2022)" -> human
        sci = e.scientific.lower()
        if key == q or key.split(".")[0] == q.split(".")[0] and exact_acc:
            score = 0
        elif base == q or sci == q:
            score = 1
        elif re.search(rf"\b{re.escape(q)}\b", base) or sci.startswith(q + " "):
            score = 2                                  # a whole word: "rice", not "Rice's"
        elif base.startswith(q) or sci.startswith(q):
            score = 3
        else:
            score = 4
        if e.legacy and not older and not exact_acc:
            score += 10                  # older assemblies after the current ones
        source = 0 if e.source == "ucsc" else 1 if key.startswith("gcf_") else 2
        microbe = e.group in ("viral", "bacteria", "archaea")
        many[sci] = many.get(sci, 0) + 1
        hits.append([score, microbe, source, e.rank, sci, len(e.name), e])
    for h in hits:
        h[4] = -many[h[4]]
    hits.sort(key=lambda h: h[:6])
    return [h[-1] for h in hits[:limit]]


# --------------------------------------------------------------------------- tracks


def _track_stanzas(data: dict, db: str) -> list[dict]:
    """The API's tracks of ``db`` as trackDb stanzas, one container per group."""
    tracks = data.get(db, {}) if isinstance(data, dict) else {}
    groups: dict[str, list[dict]] = {}
    for name, t in tracks.items():
        if not isinstance(t, dict):
            continue
        st = {"track": name, "shortLabel": t.get("shortLabel", name),
              "longLabel": t.get("longLabel", ""), "type": t.get("type", ""),
              "visibility": t.get("visibility", "hide")}
        for k in ("bigDataUrl", "bigDataIndex", "color"):
            if t.get(k):
                st[k] = str(t[k])
        groups.setdefault(str(t.get("group") or "other"), []).append(st)
    out = []
    for g, items in groups.items():
        out.append({"track": f"group_{g}", "shortLabel": GROUP_LABELS.get(g, g),
                    "superTrack": "on"})
        for st in items:
            st["parent"] = f"group_{g}"
            out.append(st)
    return out


GROUP_LABELS = {
    "map": "Mapping and sequencing", "genes": "Genes and gene predictions",
    "phenDis": "Phenotype and literature", "pub": "Literature", "rna": "mRNA and ESTs",
    "expression": "Expression", "regulation": "Regulation",
    "compGeno": "Comparative genomics", "varRep": "Variation and repeats",
    "rep": "Repeats", "x": "Experimental", "singleCell": "Single cell",
    "denisova": "Denisova", "neandertal": "Neandertal", "cancerGenomics": "Cancer",
    "covid": "COVID-19", "other": "Other",
}

NOT_A_FILE = ("Kept in UCSC's database, not as a file: open it on the UCSC "
              "site, or use the Table Browser to save it.")


def ucsc_tracks(db: str, *, cancel=None) -> th.HubGenome:
    """A UCSC browser genome with its tracks (from the API), as a hub genome for
    the track picker. Tracks without a file (database tables) are grey, except
    the ones UCSC also keeps as files (``ucsc_session.native_track_files``)."""
    from . import ucsc_session as us

    safe = re.sub(r"[^\w.-]", "_", db)
    p = _cached(f"{API}/list/tracks?genome={db};trackLeavesOnly=1",
                f"tracks_{safe}.json", cancel=cancel)
    data = json.loads(p.read_text(encoding="utf-8"))
    tracks = th._tracks_from(_track_stanzas(data, db), th.UCSC_DOWNLOAD + "/")  # noqa: SLF001
    g = th.HubGenome(name=db, label=db, tracks=tracks)
    for t in g.all_tracks():
        if t.is_container or t.url:
            continue
        for url, _label in us.native_track_files(db, t.name):
            if cancel is not None and cancel():
                raise wf.WebError("Cancelled.")
            try:
                if wf.probe(url).get("size"):
                    t.url = url
                    break
            except wf.WebError:
                continue
        low = t.url.lower()
        if low.endswith((".gtf.gz", ".gff.gz", ".gff3.gz")):
            t.kind, t.supported = "gff", True
            t.note = "Downloaded once, then read from this computer"
        elif t.url:
            t.type = "bigWig" if low.endswith(".bw") else "bigBed"
            th._classify(t)  # noqa: SLF001
            if not t.supported:
                t.url = ""
        if not t.url:
            t.note = NOT_A_FILE
    # what the UCSC browser shows first comes first
    for top in g.tracks:
        top.children.sort(key=lambda t: (not t.visible, not t.url, t.label.lower()))
    order = list(GROUP_LABELS)
    g.tracks.sort(key=lambda t: order.index(t.name[6:]) if t.name[6:] in order
                  else len(order))
    return g
