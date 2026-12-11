"""A genome file on this computer linked to its assembly online (UCSC or GenArk),
so the Online tab and Tracks › Available tracks… offer UCSC's tracks for it too
(qian 2026-12-09: "when I download the same genome and load it then I can't
choose the online track").

- ``guess_key(path)``: the assembly from the file name: an NCBI accession
  (GCF_902167145.1_Zm-B73…_genomic.fna) or a UCSC name (hg38.fa.gz, rn7.2bit).
- ``linked_key`` / ``set_link``: a link the user chose (File › Link to an online
  genome…), kept per genome file.
- ``load_aliases(key)``: the assembly's chromAlias table (UCSC, RefSeq, GenBank,
  Ensembl names of each sequence), so chr1 tracks land on NC_051336.1 and back.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

from . import track_hubs as th
from . import web_files as wf

_ACC = re.compile(r"(GC[AF]_\d{9}\.\d+)")
SETTING = "web/genome_links"

# UCSC names known without the catalogue (it is read when cached)
_KNOWN_DBS = {"hg19", "hg38", "hs1", "mm10", "mm39", "rn6", "rn7", "danRer11",
              "danRer10", "dm6", "ce11", "sacCer3", "galGal6", "galGal7", "canFam6",
              "susScr11", "bosTau9", "panTro6", "rheMac10", "xenTro10", "felCat9"}


def key_url(key: str) -> str:
    """The genome address a key stands for (what the Online tab reads)."""
    m = _ACC.fullmatch(key or "")
    if m:
        hub = th.genark_hub(key)
        return hub.rsplit("/", 1)[0] + f"/{key}.2bit" if hub else ""
    return th.ucsc_genome_urls(key)[0] if key else ""


def alias_url(key: str) -> str:
    if _ACC.fullmatch(key or ""):
        hub = th.genark_hub(key)
        return hub.rsplit("/", 1)[0] + f"/{key}.chromAlias.txt" if hub else ""
    return f"{th.UCSC_DOWNLOAD}/goldenPath/{key}/bigZips/{key}.chromAlias.txt"


def _ucsc_dbs() -> set[str]:
    from . import genome_catalog as gc

    out = set(_KNOWN_DBS)
    try:
        data = json.loads((gc._dir() / "ucscGenomes.json").read_text(encoding="utf-8"))  # noqa: SLF001
        out |= {e.key for e in gc.parse_ucsc(data)}
    except (OSError, ValueError, AttributeError):
        pass
    return out


def guess_key(path) -> str:
    """The assembly a genome file's name gives ("" when it gives none)."""
    name = Path(str(path)).name
    m = _ACC.search(name)
    if m:
        return m.group(1)
    stem = name.split(".", 1)[0]
    return stem if stem in _ucsc_dbs() else ""


# --------------------------------------------------------------------------- links

def _store() -> dict:
    from PySide6.QtCore import QSettings

    try:
        got = json.loads(str(QSettings().value(SETTING, "{}") or "{}"))
        return got if isinstance(got, dict) else {}
    except (ValueError, TypeError):
        return {}


def _norm(path) -> str:
    try:
        return str(Path(str(path)).expanduser().resolve())
    except OSError:
        return str(path)


def linked_key(path) -> str:
    """The assembly the user linked this genome file to ("" for none; "-" for a
    file the user unlinked, so its name is not guessed again)."""
    return str(_store().get(_norm(path), ""))


def set_link(path, key: str) -> None:
    from PySide6.QtCore import QSettings

    links = _store()
    links[_norm(path)] = key
    QSettings().setValue(SETTING, json.dumps(links))


def key_for(path) -> str:
    """The linked assembly of a genome file, else the one its name gives."""
    k = linked_key(path)
    if k == "-":
        return ""
    return k or guess_key(path)


# --------------------------------------------------------------------------- aliases

def _alias_file(key: str) -> Path:
    from . import genome_catalog as gc

    safe = re.sub(r"[^\w.-]", "_", key)
    return gc._dir() / f"chromAlias_{safe}.txt"  # noqa: SLF001


def parse_aliases(text: str) -> list[list[str]]:
    groups = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        names = [n.strip() for n in line.split("\t") if n.strip()]
        if len(names) > 1:
            groups.append(names)
    return groups


def cached_aliases(key: str) -> list[list[str]] | None:
    try:
        return parse_aliases(_alias_file(key).read_text(encoding="utf-8", errors="replace"))
    except OSError:
        return None


def load_aliases(key: str, *, fetch: bool = True) -> int:
    """Teach the tracks the assembly's other names for each sequence (from the
    cache, else fetched when ``fetch``). Returns the number of sequences."""
    from . import genome_tracks as gt

    groups = cached_aliases(key)
    if groups is None and fetch:
        url = alias_url(key)
        if not url:
            return 0
        try:
            wf.download(url, _alias_file(key))
        except wf.WebError:
            return 0
        groups = cached_aliases(key)
    if not groups:
        return 0
    gt.add_aliases(groups)
    return len(groups)


def names_match(local_names, groups: list[list[str]]) -> tuple[int, int]:
    """(local sequences found in the assembly's names, local sequences)."""
    from . import genome_tracks as gt

    known = {n for g in groups for n in g}
    local = list(local_names)
    hit = sum(1 for n in local if n in known or gt.match_chrom(known, n) is not None)
    return hit, len(local)


# --------------------------------------------------------------------------- checking

def sizes_url(key: str) -> str:
    if _ACC.fullmatch(key or ""):
        hub = th.genark_hub(key)
        return hub.rsplit("/", 1)[0] + f"/{key}.chrom.sizes.txt" if hub else ""
    return f"{th.UCSC_DOWNLOAD}/goldenPath/{key}/bigZips/{key}.chrom.sizes"


def assembly_sizes(key: str) -> dict[str, int]:
    """The assembly's sequences and lengths (cached beside its names)."""
    from . import genome_catalog as gc

    safe = re.sub(r"[^\w.-]", "_", key)
    f = gc._dir() / f"chromSizes_{safe}.txt"  # noqa: SLF001
    if not f.is_file():
        wf.download(sizes_url(key), f)
    out = {}
    for line in f.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[1].isdigit():
            out[parts[0]] = int(parts[1])
    return out


def check(key: str, local: dict[str, int], *, limit: int = 5000) -> dict:
    """Does this genome file hold the assembly ``key``? Each local sequence is
    looked up under all its names (chromAlias) and its length compared:
    {"same": n, "other_length": [...], "unknown": [...], "total": n}."""
    sizes = assembly_sizes(key)
    groups = cached_aliases(key)
    if groups is None:
        load_aliases(key)
        groups = cached_aliases(key) or []
    by_name: dict[str, list] = {}
    for g in groups:
        for n in g:
            by_name.setdefault(n, []).append(g)
    same, other, unknown = 0, [], []
    items = list(local.items())[:limit]
    for name, length in items:
        cands = [name] + [n for g in by_name.get(name, ()) for n in g]
        hit = next((c for c in cands if c in sizes), None)
        if hit is None:
            unknown.append(name)
        elif int(sizes[hit]) == int(length):
            same += 1
        else:
            other.append(name)
    return {"same": same, "other_length": other, "unknown": unknown,
            "total": len(items), "assembly": len(sizes)}


def check_text(res: dict, title: str) -> tuple[str, bool]:
    """Plain words for a ``check`` result, and whether it looks right."""
    n, same = res["total"], res["same"]
    if n and same == n:
        return (f"All {n:,} sequences match {title} (same names and lengths).", True)
    bits = [f"{same:,} of {n:,} sequences match {title} by name and length."]
    if res["other_length"]:
        k = len(res["other_length"])
        bits.append(f"{k:,} {'has' if k == 1 else 'have'} the same name but another length "
                    f"(for example {res['other_length'][0]}).")
    if res["unknown"]:
        k = len(res["unknown"])
        bits.append(f"{k:,} {'is' if k == 1 else 'are'} not in that assembly "
                    f"(for example {res['unknown'][0]}).")
    return (" ".join(bits), n > 0 and same >= 0.9 * n)
