"""Every genome UCSC offers, to search by name: its own browser genomes (hg38, mm39…,
from the UCSC API) and the GenArk assembly hubs (about 55,000 NCBI assemblies, from
``hubs/UCSC_GI.assemblyHubList.txt``), with GenArk's collections (VGP, CCGP, HPRC,
BRC, global human references; their ``genomes.txt``); and the genomes of the new
Ensembl (about 25,000 assemblies with Ensembl, RefSeq or community gene sets, from
``ftp.ebi.ac.uk/pub/ensemblorganisms/species.json``).

Sources change: lists are read again after a week (or with Refresh lists), an
Ensembl genome is kept at its dated gene set (``…/<provider>/<YYYY_MM>/``), so the
genes of a saved session stay the ones it was made with, and a GenArk or NCBI
accession names one version of an assembly (``GCA_….1``).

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
import urllib.parse
from dataclasses import dataclass
from pathlib import Path

from . import track_hubs as th
from . import web_files as wf

API = "https://api.genome.ucsc.edu"
GENARK_LIST = f"{th.UCSC_DOWNLOAD}/hubs/UCSC_GI.assemblyHubList.txt"
UCSC_LIST = f"{API}/list/ucscGenomes"
# the Vertebrate Genomes Project's assemblies (a GenArk hub; all are in GENARK_LIST)
VGP_LIST = f"{th.UCSC_DOWNLOAD}/hubs/VGP/genomes.txt"
# GenArk's collections, as JBrowse lists them (qian 2026-12-10): (group, label, hub)
COLLECTIONS = [
    ("vgp", "VGP (Vertebrate Genomes Project)", "VGP"),
    ("ccgp", "CCGP (California Conservation Genomics Project)", "CCGP"),
    ("hprc", "HPRC (Human Pangenome Reference Consortium)", "HPRC"),
    ("brc", "BRC (pathogens and vectors, with VEuPathDB)", "BRC"),
    ("global", "Global human reference genomes", "globalReference"),
]
ENSEMBL_FTP = "https://ftp.ebi.ac.uk/pub/ensemblorganisms"
ENSEMBL_LIST = f"{ENSEMBL_FTP}/species.json"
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
    sets: tuple = ()             # GenArk collections it is in ("vgp", "hprc"…)
    path: str = ""               # Ensembl: "GCA/000/146/045/2/community/2018_10"
    provider: str = ""           # Ensembl: who made the gene set ("ensembl", "refseq"…)

    @property
    def vgp(self) -> bool:
        return "vgp" in self.sets

    @vgp.setter
    def vgp(self, on: bool) -> None:
        self.sets = tuple(x for x in self.sets if x != "vgp") + (("vgp",) if on else ())

    def source_label(self) -> str:
        if self.source == "ucsc":
            return "UCSC"
        if self.source == "ensembl":
            return f"Ensembl, {self.provider}" if self.provider else "Ensembl"
        out = (f"UCSC GenArk, {self.group}".rstrip(", ") if self.source == "genark"
               else "UCSC hub")
        names = {k: lab.split(" (")[0] for k, lab, _h in COLLECTIONS}
        extra = [names.get(x, x) for x in self.sets]
        return out + (", " + ", ".join(extra) if extra else "")

    @property
    def genome_url(self) -> str:
        """Ensembl: the genome (bgzip FASTA with .fai and .gzi, read in pieces)."""
        return f"{ENSEMBL_FTP}/{self.path}/genome/unmasked.fa.bgz" if self.path else ""

    @property
    def genes_url(self) -> str:
        """Ensembl: the gene set (bgzip GFF3 with .csi, read one sequence at a time)."""
        return f"{ENSEMBL_FTP}/{self.path}/geneset/genes.gff3.bgz" if self.path else ""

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
        elif self.source == "ensembl":
            date = self.path.rsplit("/", 1)[-1].replace("_", "-") if self.path else ""
            bits.append(f"Ensembl, gene set by {self.provider}"
                        + (f" ({date})" if date else ""))
        elif self.source == "hub":
            bits.append("UCSC hub")
        else:
            bits.append(f"GenArk, {self.group}" if self.group else "GenArk")
        names = {k: lab.split(" (")[0] for k, lab, _h in COLLECTIONS}
        bits += [names.get(x, x) for x in self.sets]
        if self.legacy:
            bits.append("older assembly")
        return ", ".join(b for b in bits if b)

    def words(self) -> str:
        return " ".join((self.key, self.name, self.scientific, self.assembly,
                         self.group, self.taxid, " ".join(self.sets), self.source,
                         self.provider)).lower()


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


def parse_collection(text: str) -> dict[str, dict]:
    """A GenArk hub's genomes.txt: accession -> its stanza (description, taxId…)."""
    out: dict[str, dict] = {}
    cur: dict | None = None
    for ln in text.splitlines():
        ln = ln.strip()
        if not ln:
            cur = None
            continue
        k, _, v = ln.partition(" ")
        if k == "genome":
            cur = out.setdefault(v.strip(), {})
        elif cur is not None:
            cur[k] = v.strip()
    return out


def mark_collection(entries: list[Entry], group: str, stanzas: dict[str, dict],
                    hub_url: str = "") -> None:
    """Put ``group`` on the GenArk genomes of a collection; one missing from the
    GenArk list is added from its stanza (it opens by its accession all the same);
    a genome kept in the collection's own hub (Global human references) opens from
    that hub (``source`` "hub", ``path`` its hub.txt)."""
    seen = set()
    for e in entries:
        if e.source == "genark" and e.key in stanzas:
            if group not in e.sets:
                e.sets = e.sets + (group,)
            seen.add(e.key)
    for acc, st in stanzas.items():
        if acc in seen:
            continue
        desc = st.get("description", "")
        if not re.match(r"^GC[AF]_\d{9}\.\d+$", acc):
            if hub_url:
                sci = st.get("scientificName", "") or st.get("organism", "")
                entries.append(Entry(acc, "hub", desc or acc, sci, acc, "",
                                     st.get("taxId", ""), sets=(group,), path=hub_url))
            continue
        entries.append(Entry(acc, "genark", desc or acc, st.get("scientificName", ""),
                             st.get("organism", ""), "", st.get("taxId", ""),
                             sets=(group,)))


def parse_ensembl(data: dict) -> list[Entry]:
    """The new Ensembl's species.json: one entry per assembly and gene set (its
    newest date: gene sets are kept by date, so the path names one version)."""
    out = []
    species = data.get("species", {}) if isinstance(data, dict) else {}
    for _key, sp in species.items():
        if not isinstance(sp, dict):
            continue
        sci = str(sp.get("scientific_name") or _key.replace("_", " "))
        common = str(sp.get("common_name") or "")
        strain = str(sp.get("strain") or "")
        name = common or sci
        if strain and strain.lower() not in name.lower():
            name = f"{name} ({strain})"
        taxid = str(sp.get("taxid") or sp.get("species_taxonomy_id") or "")
        for acc, asm in (sp.get("assemblies") or {}).items():
            if not isinstance(asm, dict) or not re.match(r"^GC[AF]_\d{9}\.\d+$", acc):
                continue
            head, ver = acc[4:].split(".")
            base = f"{acc[:3]}/{head[:3]}/{head[3:6]}/{head[6:9]}/{ver}"
            for prov, dates in (asm.get("genebuild_providers") or {}).items():
                if not isinstance(dates, dict) or not dates:
                    continue
                date = max(dates)
                out.append(Entry(f"{acc} {prov} {date}", "ensembl", name, sci,
                                 str(asm.get("name") or ""), "ensembl", taxid,
                                 path=f"{base}/{prov}/{date}", provider=prov))
    return out


def _ensembl_compact(src: Path, dest: Path) -> None:
    """species.json (about 60 MB) cut to the rows the window shows (a few MB)."""
    rows = [[e.key, e.name, e.scientific, e.assembly, e.taxid, e.path, e.provider]
            for e in parse_ensembl(json.loads(src.read_text(encoding="utf-8")))]
    tmp = dest.with_name(dest.name + ".part")
    tmp.write_text(json.dumps(rows), encoding="utf-8")
    tmp.replace(dest)


def _ensembl_entries(p: Path) -> list[Entry]:
    return [Entry(k, "ensembl", n, sci, asm, "ensembl", tax, path=path, provider=prov)
            for k, n, sci, asm, tax, path, prov in json.loads(p.read_text(encoding="utf-8"))]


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
                    cancel=cancel, progress=_part(progress, 0.1, 0.6))
        entries += parse_genark(p.read_text(encoding="utf-8", errors="replace"))
    except (wf.WebError, OSError) as exc:
        if str(exc) == "Cancelled.":
            raise
        notes.append(f"GenArk genomes: {exc}")
    n = len(COLLECTIONS)
    for k, (group, label, hub) in enumerate(COLLECTIONS):
        try:
            p = _cached(f"{th.UCSC_DOWNLOAD}/hubs/{hub}/genomes.txt",
                        f"{hub}_genomes.txt", refresh=refresh, cancel=cancel,
                        progress=_part(progress, 0.6 + 0.1 * k / n,
                                       0.6 + 0.1 * (k + 1) / n))
            mark_collection(entries, group, parse_collection(
                p.read_text(encoding="utf-8", errors="replace")),
                hub_url=f"{th.UCSC_DOWNLOAD}/hubs/{hub}/hub.txt")
        except (wf.WebError, OSError) as exc:
            if str(exc) == "Cancelled.":
                raise
            notes.append(f"{label.split(' (')[0]} genomes: {exc}")
    try:
        entries += load_ensembl(refresh=refresh, cancel=cancel,
                                progress=_part(progress, 0.7, 1.0))
    except (wf.WebError, OSError, ValueError) as exc:
        if str(exc) == "Cancelled.":
            raise
        notes.append(f"Ensembl genomes: {exc}")
    return entries, notes


def lists_date() -> str:
    """When the oldest list kept was read ("2026-12-10"), "" before any."""
    names = ("ucscGenomes.json", "UCSC_GI.assemblyHubList.txt", "ensembl_genomes.json")
    times = [p.stat().st_mtime for p in (_dir() / n for n in names) if p.is_file()]
    return time.strftime("%Y-%m-%d", time.localtime(min(times))) if times else ""


def load_ensembl(*, refresh: bool = False, cancel=None, progress=None) -> list[Entry]:
    """The new Ensembl's genomes: species.json read again after a week, kept cut
    down to what the window shows."""
    small = _dir() / "ensembl_genomes.json"
    fresh = small.is_file() and time.time() - small.stat().st_mtime < MAX_AGE
    if not fresh or refresh:
        try:
            big = _cached(ENSEMBL_LIST, "ensembl_species.json", refresh=refresh,
                          cancel=cancel, progress=progress)
            _ensembl_compact(big, small)
            big.unlink(missing_ok=True)       # the cut copy is all that is needed
        except (wf.WebError, OSError, ValueError):
            if not small.is_file():
                raise                         # else: last week's list
    return _ensembl_entries(small)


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
        source = (0 if e.source == "ucsc" else 3 if e.source == "ensembl"
                  else 1 if key.startswith("gcf_") else 2)
        microbe = e.group in ("viral", "bacteria", "archaea") or e.provider == "prokka"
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


BIG_FILE_TYPES = {"bigWig": (".bw", ".bigwig"), "bigBed": (".bb", ".bigbed"),
                  "bigGenePred": (".bb",), "bigNarrowPeak": (".bb",), "bigPsl": (".bb",),
                  "bigMaf": (".bb",), "bigChain": (".bb",), "bigInteract": (".bb",),
                  "bigLolly": (".bb",), "bigDbSnp": (".bb",), "bigRmsk": (".bb",)}


def gbdb_keys(db: str, cancel=None) -> list[str]:
    """Every file under UCSC's /gbdb/<db>/bbi/ (from its listing on S3: one or two
    requests, hg38 has about 1,200 files), kept a week; [] when it cannot be read."""
    if not re.fullmatch(r"[\w.-]+", db):
        return []
    path = _dir() / f"gbdb_bbi_{db}.json"
    if path.is_file() and time.time() - path.stat().st_mtime < MAX_AGE:
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except ValueError:
            pass
    keys: list[str] = []
    token = ""
    try:
        for _page in range(20):
            if cancel is not None and cancel():
                raise wf.WebError("Cancelled.")
            url = f"{wf.UCSC_FAST}?list-type=2&prefix=gbdb/{db}/bbi/"
            if token:
                url += "&continuation-token=" + urllib.parse.quote(token, safe="")
            text = wf.fetch_text(url, limit=16 * 1024 ** 2)
            keys += re.findall(r"<Key>([^<]+)</Key>", text)
            m = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", text)
            if not m:
                break
            token = m.group(1)
    except wf.WebError as exc:
        if exc.kind == "cancelled" or str(exc) == "Cancelled.":
            raise
        return []                       # not kept: asked again next time
    try:
        tmp = path.with_name(path.name + ".part")
        tmp.write_text(json.dumps(keys), encoding="utf-8")
        tmp.replace(path)
    except OSError:
        pass
    return keys


def gbdb_file(db: str, name: str, type_: str, keys: list[str]) -> str:
    """The file of a built-in UCSC track that is a bigWig / bigBed kept under
    /gbdb/<db>/bbi/ but named only in UCSC's database (the API gives no bigDataUrl
    for it: mm39 GC Percent is gbdb/mm39/bbi/gc5BaseBw/gc5Base.bw, mm10's is
    gbdb/mm10/bbi/gc5Base.bw), picked from ``keys`` (``gbdb_keys``); "" if none."""
    word = (type_.split() or [""])[0]
    ends = BIG_FILE_TYPES.get(word)
    if not ends or not keys:
        return ""
    stems = [name] + ([name[:-2]] if name.endswith(("Bw", "Bb")) and len(name) > 3 else [])
    for stem in stems:
        base = f"gbdb/{db}/bbi/{stem}"
        hits = [k for k in keys if k.lower().endswith(ends) and (
            k.startswith(base + "/") or k.rsplit("/", 1)[-1].rsplit(".", 1)[0] == stem
            and k.count("/") == 3)]
        if hits:
            # the one named like the track first, then the shortest path
            hits.sort(key=lambda k: (stem.lower() not in k.rsplit("/", 1)[-1].lower(),
                                     k.count("/"), len(k)))
            return f"{th.UCSC_DOWNLOAD}/{hits[0]}"
    return ""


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
    keys = None             # UCSC's list of its /gbdb/<db>/bbi/ files, read when needed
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
        if not t.url and (t.type.split() or [""])[0] in BIG_FILE_TYPES:
            if cancel is not None and cancel():
                raise wf.WebError("Cancelled.")
            if keys is None:                         # GC Percent (qian 2026-12-11)
                keys = gbdb_keys(db, cancel=cancel)
            t.url = gbdb_file(db, t.name, t.type, keys)
        low = t.url.lower()
        if low.endswith((".gtf.gz", ".gff.gz", ".gff3.gz")):
            t.kind, t.supported = "gff", True
            t.note = "Downloaded once, then read from this computer"
        elif t.url:
            if not t.type.startswith("big"):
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
LEGACY_GROUP = "legacy"
ENSEMBL_GROUP = "ensembl"
ALL = "all"


def group_label(group: str) -> str:
    """The group's name with its source first (qian 2026-12-10: UCSC, Ensembl)."""
    if group == FAVOURITES:
        return "Favourites"
    if group == UCSC_GROUP:
        return "UCSC, browser genomes"
    if group == ALL:
        return "All genomes"
    if group == LEGACY_GROUP:
        return "UCSC GenArk, legacy (older NCBI assemblies)"
    if group == ENSEMBL_GROUP:
        return "Ensembl, genomes with gene sets"
    for k, label, _hub in COLLECTIONS:
        if k == group:
            return f"UCSC GenArk, {label}"
    return f"UCSC GenArk, {group}"


def groups(entries: list[Entry]) -> list[str]:
    """The groups to pick from, as JBrowse lists them: Favourites, UCSC's genomes,
    the GenArk clades (UCSC's order, then any others), GenArk's collections,
    Legacy, then Ensembl and All."""
    found = {e.group for e in entries if e.source == "genark" and e.group}
    clades = [c for c in GENARK_CLADES if c in found] + sorted(found - set(GENARK_CLADES))
    out = [FAVOURITES]
    if any(e.source == "ucsc" for e in entries):
        out.append(UCSC_GROUP)
    out += clades
    sets = {x for e in entries for x in e.sets}
    out += [k for k, _l, _h in COLLECTIONS if k in sets]
    if any(e.legacy for e in entries):
        out.append(LEGACY_GROUP)
    if any(e.source == "ensembl" for e in entries):
        out.append(ENSEMBL_GROUP)
    return out + [ALL]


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
        return list(entries)
    if group == LEGACY_GROUP:
        sel = [e for e in entries if e.legacy]
    elif group == ENSEMBL_GROUP:
        sel = [e for e in entries if e.source == "ensembl"]
    elif group in {k for k, _l, _h in COLLECTIONS}:
        sel = [e for e in entries if group in e.sets]
    else:
        sel = [e for e in entries if e.source == "genark" and e.group == group]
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


_ENSEMBL_GENOME = re.compile(
    r"^(?P<root>.+?)/(?P<asm>GC[AF]/\d{3}/\d{3}/\d{3}/\d+)/"
    r"(?P<prov>[^/]+)/(?P<date>\d{4}_\d{2})/genome/[^/]+$")


def ensembl_source(url: str) -> dict | None:
    """The parts of a new-Ensembl genome address (root, asm, prov, date), or None."""
    m = _ENSEMBL_GENOME.match(wf.as_url(url or ""))
    return m.groupdict() if m else None


def list_source(url: str) -> str:
    """Who keeps a list of tracks for the genome at ``url``: "UCSC", "Ensembl" or
    "" (none)."""
    if genome_source(url) is not None:
        return "UCSC"
    return "Ensembl" if ensembl_source(url) else ""


def _listing(url: str) -> list[str]:
    """The names in a server's folder page (``name/`` for folders)."""
    text = wf.fetch_text(url.rstrip("/") + "/", limit=4 * 1024 ** 2)
    out = []
    for h in re.findall(r'href="([^"]+)"', text):
        h = urllib.parse.unquote(h)
        if h.startswith(("?", "/", "#", "..", "http:", "https:")):
            continue
        out.append(h)
    return list(dict.fromkeys(out))


def ensembl_tracks(url: str, *, cancel=None, progress=None) -> th.HubGenome:
    """What the new Ensembl keeps for the assembly of the genome at ``url``: every
    gene set (each provider and date; the genome's own first) and the variant files,
    read from its folders (so a new gene set shows without an app update); kept a
    week."""
    src = ensembl_source(url)
    asm = src["asm"]
    cache = _dir() / ("ensembl_tracks_" + asm.replace("/", "_") + ".json")
    if cache.is_file() and time.time() - cache.stat().st_mtime < MAX_AGE:
        found = json.loads(cache.read_text(encoding="utf-8"))
    else:
        base = f"{src['root']}/{asm}"
        found = {"genes": [], "variants": []}
        provs = [p.rstrip("/") for p in _listing(base) if p.endswith("/")]
        for k, prov in enumerate(provs):
            if cancel is not None and cancel():
                raise wf.WebError("Cancelled.")
            if progress is not None:
                progress((k + 0.5) / max(1, len(provs)))
            for date in [d.rstrip("/") for d in _listing(f"{base}/{prov}")
                         if re.fullmatch(r"\d{4}_\d{2}/", d)]:
                sub = _listing(f"{base}/{prov}/{date}")
                if "geneset/" in sub:
                    names = _listing(f"{base}/{prov}/{date}/geneset")
                    if "genes.gff3.bgz" in names:
                        found["genes"].append([prov, date,
                                               f"{base}/{prov}/{date}/geneset/genes.gff3.bgz"])
                if "variation/" in sub:
                    for vd in [d.rstrip("/") for d in
                               _listing(f"{base}/{prov}/{date}/variation") if d.endswith("/")]:
                        folder = f"{base}/{prov}/{date}/variation/{vd}"
                        names = _listing(folder)
                        for n in names:
                            if n.endswith((".vcf.gz", ".vcf.bgz")) and (
                                    n + ".tbi" in names or n + ".csi" in names):
                                found["variants"].append([vd, n, f"{folder}/{n}"])
        tmp = cache.with_name(cache.name + ".part")
        tmp.write_text(json.dumps(found), encoding="utf-8")
        tmp.replace(cache)
    own = f"{src['prov']}/{src['date']}/"
    genes = sorted(found["genes"], key=lambda r: (own not in r[2], r[0], r[1]))
    tracks = []
    if genes:
        box = th.HubTrack("genes", label="Gene sets", is_container=True)
        for prov, date, u in genes:
            t = th.HubTrack(f"genes_{prov}_{date}", label=f"Genes ({prov}, "
                            f"{date.replace('_', '-')})", long_label=f"Gene set by {prov}, "
                            f"{date.replace('_', '-')}" + (" (this genome's own)"
                                                         if own in u else ""),
                            type="gff", url=u, kind="tabix", supported=True,
                            visible=own in u, parent="genes")
            box.children.append(t)
        tracks.append(box)
    seen = set()
    var = []
    for vd, n, u in sorted(found["variants"], key=lambda r: r[0], reverse=True):
        what = re.sub(r"\.vcf\.b?gz$", "", n)
        src_name = what.split("-", 1)[1] if "-" in what else ""
        if (src_name, n) in seen:
            continue                       # the newest file of each kind only
        seen.add((src_name, n))
        lab = f"Variants, {src_name} ({vd.replace('_', '-')})" if src_name else \
            f"Variants ({vd.replace('_', '-')})"
        var.append(th.HubTrack(f"var_{vd}_{what}", label=lab, long_label=lab, type="vcf",
                               url=u, kind="vcf", supported=True, visible=False,
                               parent="variants"))
    if var:
        box = th.HubTrack("variants", label="Variation", is_container=True, children=var)
        tracks.append(box)
    acc = "{}_{}{}{}.{}".format(*asm.split("/"))
    return th.HubGenome(name=acc, label=acc, tracks=tracks)


def tracks_for(url: str, *, cancel=None,
               progress=None) -> tuple[th.Hub, th.HubGenome] | None:
    """Every track the genome's source offers for the genome at ``url`` (a UCSC
    genome: from the API; a GenArk one: its hub; an Ensembl one: its folders), or
    None when its source keeps no list."""
    if ensembl_source(url):
        g = ensembl_tracks(url, cancel=cancel, progress=progress)
        return th.Hub(url=url, name=g.name, label=g.name,
                      long_label=f"Ensembl {g.name}: its gene sets and variants",
                      genomes=[g]), g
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
