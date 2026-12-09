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
# the Vertebrate Genomes Project's assemblies (a GenArk hub; all are in GENARK_LIST)
VGP_LIST = f"{th.UCSC_DOWNLOAD}/hubs/VGP/genomes.txt"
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
    vgp: bool = False            # one of the Vertebrate Genomes Project's assemblies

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
        if self.vgp:
            bits.append("VGP")
        if self.legacy:
            bits.append("older assembly")
        return ", ".join(b for b in bits if b)

    def words(self) -> str:
        return " ".join((self.key, self.name, self.scientific, self.assembly,
                         self.group, self.taxid, "vgp" if self.vgp else "")).lower()


def _dir() -> Path:
    d = wf.cache_root() / "catalog"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _part(progress, lo: float, hi: float):
    """``progress`` for one step of several: its 0..1 mapped to lo..hi (-1 stays)."""
    if progress is None:
        return None
    return lambda f: progress(f if f < 0 else lo + (hi - lo) * f)


def _fraction(progress, lo: float = 0.0, hi: float = 1.0):
    """wf.download's (done, total) as ``progress(f)`` between lo and hi (-1 when the
    size is not known: a moving busy bar)."""
    if progress is None:
        return None

    def on(done: int, total: int) -> None:
        progress(lo + (hi - lo) * min(1.0, done / total) if total else -1.0)

    return on


def _cached(url: str, name: str, *, refresh: bool = False, cancel=None,
            progress=None) -> Path:
    """``url`` downloaded to the catalog folder; reused for a week; the old copy
    when the server cannot be reached. ``progress(fraction)`` while it downloads."""
    dest = _dir() / name
    fresh = dest.is_file() and time.time() - dest.stat().st_mtime < MAX_AGE
    if fresh and not refresh:
        return dest
    try:
        wf.download(url, dest, cancel=cancel, progress=_fraction(progress))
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


def parse_vgp(text: str) -> set[str]:
    """The accessions of the VGP hub's genomes.txt ("genome GCA_…" stanzas)."""
    return {ln.split()[1] for ln in text.splitlines()
            if ln.startswith("genome ") and len(ln.split()) > 1}


def mark_vgp(entries: list[Entry], accessions: set[str]) -> None:
    for e in entries:
        if e.source == "genark" and e.key in accessions:
            e.vgp = True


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


def load(*, refresh: bool = False, cancel=None,
         progress=None) -> tuple[list[Entry], list[str]]:
    """(UCSC genomes then GenArk ones, notes on lists that could not be read)."""
    entries: list[Entry] = []
    notes: list[str] = []
    try:
        p = _cached(UCSC_LIST, "ucscGenomes.json", refresh=refresh, cancel=cancel,
                    progress=_part(progress, 0.0, 0.1))
        entries += parse_ucsc(json.loads(p.read_text(encoding="utf-8")))
    except (wf.WebError, OSError, ValueError) as exc:
        if str(exc) == "Cancelled.":
            raise
        notes.append(f"UCSC genomes: {exc}")
    try:
        p = _cached(GENARK_LIST, "UCSC_GI.assemblyHubList.txt", refresh=refresh,
                    cancel=cancel, progress=_part(progress, 0.1, 0.9))
        entries += parse_genark(p.read_text(encoding="utf-8", errors="replace"))
    except (wf.WebError, OSError) as exc:
        if str(exc) == "Cancelled.":
            raise
        notes.append(f"GenArk genomes: {exc}")
    try:
        p = _cached(VGP_LIST, "VGP_genomes.txt", refresh=refresh, cancel=cancel,
                    progress=_part(progress, 0.9, 1.0))
        mark_vgp(entries, parse_vgp(p.read_text(encoding="utf-8", errors="replace")))
    except (wf.WebError, OSError) as exc:
        if str(exc) == "Cancelled.":
            raise
        notes.append(f"VGP genomes: {exc}")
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


def _is_track(v) -> bool:
    return isinstance(v, dict) and ("shortLabel" in v or "type" in v)


def _same_names_apart(items: list[dict]) -> None:
    """Siblings that share a short name ("Basic" eight times, the GENCODE versions)
    get their long name, so the rows can be told apart (qian 2026-12-09)."""
    seen: dict[str, int] = {}
    for st in items:
        seen[st["shortLabel"]] = seen.get(st["shortLabel"], 0) + 1
    longs: dict[str, int] = {}
    for st in items:
        if seen[st["shortLabel"]] > 1 and st["longLabel"]:
            longs[st["longLabel"]] = longs.get(st["longLabel"], 0) + 1
    for st in items:
        if seen[st["shortLabel"]] > 1:
            lab = st["longLabel"]
            if not lab or longs.get(lab, 0) > 1:
                lab = f"{st['shortLabel']} ({st['track']})"
            st["shortLabel"] = lab


def _track_stanzas(data: dict, db: str) -> list[dict]:
    """The API's tracks of ``db`` as trackDb stanzas, one container per group.
    The API nests a composite's or super track's tracks inside it (dict values
    beside its own settings); they keep their place under it, and its group."""
    tracks = data.get(db, {}) if isinstance(data, dict) else {}
    groups: dict[str, list[dict]] = {}
    rest: list[dict] = []

    def stanza(name: str, t: dict, parent: str) -> dict:
        st = {"track": name, "shortLabel": str(t.get("shortLabel", name)),
              "longLabel": str(t.get("longLabel", "")), "type": str(t.get("type", "")),
              "visibility": str(t.get("visibility", "hide"))}
        for k in ("bigDataUrl", "bigDataIndex", "color"):
            if t.get(k):
                st[k] = str(t[k])
        kids = [(k, v) for k, v in t.items() if _is_track(v)]
        if kids:
            st["compositeTrack"] = "on"
        if parent:
            off = str(t.get("parent", "")).split()[1:2] == ["off"]
            st["parent"] = parent + (" off" if off else "")
        mine = [stanza(k, v, name) for k, v in kids]
        _same_names_apart(mine)
        rest.extend(mine)
        return st

    for name, t in tracks.items():
        if not _is_track(t):
            continue
        groups.setdefault(str(t.get("group") or "other"), []).append(stanza(name, t, ""))
    for items in groups.values():
        _same_names_apart(items)
    out = []
    for g, items in groups.items():
        out.append({"track": f"group_{g}", "shortLabel": group_title(g),
                    "superTrack": "on"})
        for st in items:
            st["parent"] = f"group_{g}"
            out.append(st)
    return out + rest


def group_title(g: str) -> str:
    """A UCSC track group's name for people: ours, or the group's own tidied
    ("hprc" -> "HPRC", "myGroup" -> "My group")."""
    if g in GROUP_LABELS:
        return GROUP_LABELS[g]
    if g.isalpha() and g.islower() and len(g) <= 5:
        return g.upper()
    words = re.sub(r"(?<=[a-z])(?=[A-Z])", " ", g.replace("_", " ")).split()
    if not words:
        return "Other"
    text = " ".join(words)
    return text[:1].upper() + text[1:].lower() if not any(
        w.isupper() and len(w) > 1 for w in words) else text[:1].upper() + text[1:]


GROUP_LABELS = {
    "map": "Mapping and sequencing", "genes": "Genes and gene predictions",
    "phenDis": "Phenotype and literature", "pub": "Literature", "rna": "mRNA and ESTs",
    "expression": "Expression", "regulation": "Regulation",
    "compGeno": "Comparative genomics", "varRep": "Variation and repeats",
    "rep": "Repeats", "x": "Experimental", "singleCell": "Single cell",
    "denisova": "Denisova", "neandertal": "Neandertal", "cancerGenomics": "Cancer",
    "covid": "COVID-19", "other": "Other",
}

NOT_A_FILE = ("Kept in UCSC's database in a form this app cannot read{kind}: open "
              "it on the UCSC site, or use the Table Browser to save it.")
def showable(t: th.HubTrack) -> bool:
    """A track with a file this app reads, or a container holding one."""
    if t.children:
        return any(showable(c) for c in t.children)
    return bool(t.url and t.supported)


def ucsc_tracks(db: str, *, cancel=None, progress=None) -> th.HubGenome:
    """A UCSC browser genome with its tracks (from the API), as a hub genome for
    the track picker. Tracks without a file (database tables) are grey, except
    the ones UCSC also keeps as files (``ucsc_session.native_track_files``)."""
    from . import ucsc_api_tracks as ua
    from . import ucsc_session as us

    safe = re.sub(r"[^\w.-]", "_", db)
    # whole tree: with trackLeavesOnly the tracks in composites lost their group
    # (22,719 of hg38's landed in "Other") and their parent's name
    p = _cached(f"{API}/list/tracks?genome={db}",
                f"tracks_{safe}_tree.json", cancel=cancel, progress=_part(progress, 0.0, 0.7))
    data = json.loads(p.read_text(encoding="utf-8"))
    tracks = th._tracks_from(_track_stanzas(data, db), th.UCSC_DOWNLOAD + "/")  # noqa: SLF001
    g = th.HubGenome(name=db, label=db, tracks=tracks)
    todo = [t for t in g.all_tracks() if not t.is_container and not t.url]
    for k, t in enumerate(todo):
        if progress is not None and k % 20 == 0:
            progress(0.7 + 0.3 * k / max(1, len(todo)))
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
        if not t.url and ua.readable(t.type):
            # a table UCSC's data service serves (qian 2026-12-09)
            t.url, t.kind, t.supported, t.note = ua.api_url(db, t.name), "ucscapi", True, ua.NOTE
        elif not t.url:
            word = (t.type.split() or [""])[0]
            t.note = ua.DENSE_NOTE if word in ua.TOO_DENSE else NOT_A_FILE.format(
                kind=f" ({word})" if word else "")
    # what the UCSC browser shows first comes first
    for top in g.tracks:
        top.children.sort(key=lambda t: (not t.visible, not t.url, t.label.lower()))
    order = list(GROUP_LABELS)
    g.tracks.sort(key=lambda t: order.index(t.name[6:]) if t.name[6:] in order
                  else len(order))
    return g


# --------------------------------------------------------------------------- groups

GENARK_CLADES = ["primates", "mammals", "birds", "fish", "vertebrate", "invertebrate",
                 "plants", "fungi", "viral", "bacteria", "archaea"]
FAVOURITES = "favourites"
UCSC_GROUP = "ucsc"
VGP_GROUP = "vgp"
ALL = "all"


def group_label(group: str) -> str:
    if group == FAVOURITES:
        return "Favourites"
    if group == UCSC_GROUP:
        return "UCSC browser genomes"
    if group == VGP_GROUP:
        return "VGP (Vertebrate Genomes Project)"
    if group == ALL:
        return "All genomes"
    return f"GenArk {group}"


def groups(entries: list[Entry]) -> list[str]:
    """The groups to pick from: Favourites, UCSC's genomes, the GenArk clades (in
    UCSC's order, then any others), All."""
    found = {e.group for e in entries if e.source == "genark"}
    clades = [c for c in GENARK_CLADES if c in found] + sorted(found - set(GENARK_CLADES))
    out = [FAVOURITES]
    if any(e.source == "ucsc" for e in entries):
        out.append(UCSC_GROUP)
    if any(e.vgp for e in entries):
        out.append(VGP_GROUP)
    return out + clades + [ALL]


def in_group(entries: list[Entry], group: str, favourites=()) -> list[Entry]:
    """The genomes of one group, in listing order (UCSC's own order; GenArk by name,
    current assemblies before older ones)."""
    if group == FAVOURITES:
        fav = list(favourites)
        by_key = {e.key: e for e in entries}
        return [by_key[k] for k in fav if k in by_key]
    if group == UCSC_GROUP:
        return [e for e in entries if e.source == "ucsc"]
    if group == ALL:
        sel = list(entries)
    elif group == VGP_GROUP:
        sel = [e for e in entries if e.vgp]
    else:
        sel = [e for e in entries if e.source == "genark" and e.group == group]
    if group == ALL:
        return sel
    return sorted(sel, key=lambda e: (e.legacy, e.name.lower(), e.key))


# --------------------------------------------------------------------------- open genome


def genome_source(url: str) -> tuple[str, str] | None:
    """("ucsc", db) or ("genark", accession) for a genome address of UCSC's
    download server (or its fast copy); None for any other."""
    url = url or ""
    m = re.search(r"/goldenPath/([^/]+)/bigZips/", url)
    if m:
        return "ucsc", m.group(1)
    m = re.search(r"/hubs/(?:GC[AF]/\d{3}/\d{3}/\d{3}/)?(GC[AF]_\d{9}\.\d+)/", url)
    if m:
        return "genark", m.group(1)
    return None


def tracks_for(url: str, *, cancel=None,
               progress=None) -> tuple[th.Hub, th.HubGenome] | None:
    """Every track UCSC offers for the genome at ``url`` (a UCSC genome: from the API;
    a GenArk one: its hub), or None when the genome is not one of UCSC's."""
    src = genome_source(url)
    if src is None:
        return None
    kind, key = src
    if kind == "ucsc":
        g = ucsc_tracks(key, cancel=cancel, progress=progress)
        return th.Hub(url=API, name=key, label=key,
                      long_label=f"UCSC genome {key}: its tracks, by group",
                      genomes=[g]), g
    if progress is not None:
        progress(-1.0)               # a hub's small files: no size to count
    hub = th.read_hub(th.genark_hub(key))
    g = next((x for x in hub.genomes if x.name == key), hub.genomes[0])
    th.load_tracks(g)
    return hub, g
