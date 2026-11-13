"""The small files a team keeps beside its shared copy: who is in the team, and what
each curator holds right now.

The gene work itself travels through the shared repository (``.gvcs``) with Sync. What
must be seen by everyone *at once* does not wait for a Sync and lives here, as plain
JSON in a folder next to the shared copy::

    ann.team.gvcs            the shared repository
    ann.team.gvcs.team/
        team.json            settings and the list of names (written by managers)
        people/Alice.json    Alice's computers and the blocks she holds (written by Alice)
        people/Bob.json      …

Every file has one writer, so two people never write the same file at the same moment,
and each write replaces the file in one step. That keeps the folder safe on a network
drive and on a synced folder (Dropbox and the like), where small files also arrive
within seconds.
"""

from __future__ import annotations

import datetime as _dt
import json
import os
import re
from pathlib import Path

SUFFIX = ".team"
MANAGER = "manager"
CURATOR = "curator"


def now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def file_name(name: str) -> str:
    """A person's name as a file name (the same cleaning as their branch name)."""
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name.strip()).strip("_") or "curator"


def _read(path: Path) -> dict:
    try:
        got = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return got if isinstance(got, dict) else {}


def _write(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(data, indent=1, sort_keys=True), encoding="utf-8")
    os.replace(tmp, path)


class TeamFolder:
    """The team's settings and each person's own file, beside a shared copy."""

    def __init__(self, shared: str | Path) -> None:
        self.shared = Path(shared)
        self.root = self.shared.with_name(self.shared.name + SUFFIX)

    def exists(self) -> bool:
        return (self.root / "team.json").is_file()

    def reachable(self) -> bool:
        return self.shared.parent.is_dir()

    # settings and names -----------------------------------------------------

    def settings(self) -> dict:
        """``{"block_genes": int, "members": {name: {"role", "added", "by"}}}``."""
        got = _read(self.root / "team.json")
        got.setdefault("members", {})
        return got

    def save_settings(self, data: dict) -> None:
        _write(self.root / "team.json", data)

    def members(self) -> dict[str, dict]:
        return dict(self.settings()["members"])

    def role(self, name: str) -> str:
        """"manager", "curator", or "" for a name that is not in the list."""
        return str(self.members().get(name, {}).get("role", ""))

    def managers(self) -> list[str]:
        return sorted(n for n, m in self.members().items() if m.get("role") == MANAGER)

    def is_manager(self, name: str) -> bool:
        """Managers, and anyone while the team has no list yet (teams made before
        there were roles) or no manager left."""
        members = self.members()
        if not members or not any(m.get("role") == MANAGER for m in members.values()):
            return True
        return members.get(name, {}).get("role") == MANAGER

    def add_member(self, name: str, role: str = CURATOR, by: str = "") -> None:
        data = self.settings()
        same = next((n for n in data["members"] if n.lower() == name.lower()), None)
        if same is not None and same != name:
            raise ValueError(f"The name \"{same}\" is in the team already.")
        entry = data["members"].setdefault(name, {"added": now(), "by": by})
        entry["role"] = role
        self.save_settings(data)

    def remove_member(self, name: str) -> None:
        data = self.settings()
        data["members"].pop(name, None)
        self.save_settings(data)

    def set_value(self, key: str, value) -> None:
        data = self.settings()
        data[key] = value
        self.save_settings(data)

    # each person's own file ---------------------------------------------------

    def _person_path(self, name: str) -> Path:
        return self.root / "people" / (file_name(name) + ".json")

    def person(self, name: str) -> dict:
        """``{"name", "computers": {id: {"host", "first", "last"}}, "blocks": {…}}``."""
        got = _read(self._person_path(name))
        got.setdefault("name", name)
        got.setdefault("computers", {})
        return got

    def save_person(self, name: str, data: dict) -> None:
        data["name"] = name
        _write(self._person_path(name), data)

    def everyone(self) -> dict[str, dict]:
        out = {}
        folder = self.root / "people"
        if folder.is_dir():
            for p in sorted(folder.glob("*.json")):
                got = _read(p)
                if got.get("name"):
                    got.setdefault("computers", {})
                    out[got["name"]] = got
        return out

    def seen(self, name: str, computer: str, host: str) -> list[dict]:
        """Note that ``name`` works from this computer now; the *other* computers
        that use the same name are returned (``[{"id", "host", "first", "last"}]``)."""
        data = self.person(name)
        stamp = now()
        mine = data["computers"].setdefault(computer, {"host": host, "first": stamp})
        mine["host"] = host
        mine["last"] = stamp
        self.save_person(name, data)
        return [dict(v, id=k) for k, v in sorted(data["computers"].items())
                if k != computer]

    def computers(self, name: str) -> list[dict]:
        return [dict(v, id=k) for k, v in sorted(self.person(name)["computers"].items())]

    # blocks: who works where ------------------------------------------------------
    #
    # The annotation the team started from is cut into blocks of ``block_genes`` genes
    # in genome order. A curator takes a block by writing it into their own file; no
    # one else writes that file, so nothing is ever overwritten. When two curators take
    # the same block before they see each other's file, the earlier one holds it.

    def block_size(self) -> int:
        try:
            return max(0, int(self.settings().get("block_genes") or 0))
        except (TypeError, ValueError):
            return 0

    def claims(self) -> dict[int, dict]:
        """``{block number: {"name", "taken", "done", "also": [names who lost it]}}``."""
        out: dict[int, dict] = {}
        for name, data in self.everyone().items():
            for key, info in (data.get("blocks") or {}).items():
                try:
                    k = int(key)
                except ValueError:
                    continue
                mine = {"name": name, "taken": str(info.get("taken", "")),
                        "done": str(info.get("done", "") or ""), "also": []}
                have = out.get(k)
                if have is None:
                    out[k] = mine
                elif (mine["taken"], name) < (have["taken"], have["name"]):
                    mine["also"] = have["also"] + [have["name"]]
                    out[k] = mine
                else:
                    have["also"].append(name)
        return out

    def take(self, name: str, block: int) -> bool:
        """Take a block. False when someone else holds it already."""
        held = self.claims().get(block)
        if held is not None and held["name"] != name:
            return False
        data = self.person(name)
        data.setdefault("blocks", {}).setdefault(str(block), {"taken": now(), "done": ""})
        self.save_person(name, data)
        return True

    def give_back(self, name: str, block: int) -> None:
        data = self.person(name)
        if (data.get("blocks") or {}).pop(str(block), None) is not None:
            self.save_person(name, data)

    def set_done(self, name: str, block: int, done: bool = True) -> None:
        data = self.person(name)
        info = (data.get("blocks") or {}).get(str(block))
        if info is not None:
            info["done"] = now() if done else ""
            self.save_person(name, data)


class Block:
    """``size`` genes next to each other in the starting annotation."""

    __slots__ = ("number", "genes", "spans")

    def __init__(self, number: int) -> None:
        self.number = number
        self.genes: list[str] = []
        self.spans: list[list] = []          # [seqid, start, end] (1-based, as in GFF3)

    def where(self) -> str:
        seqid, start, end = self.spans[0]
        more = f" (+{len(self.spans) - 1} more)" if len(self.spans) > 1 else ""
        return f"{seqid}:{start:,}-{end:,}{more}"


def _natural(s: str):
    return [int(p) if p.isdigit() else p.lower() for p in re.split(r"(\d+)", s)]


class Blocks:
    """The blocks of an annotation: ``places`` is ``{gene: (seqid, start, end, strand)}``
    of the version the team started from. Everyone computes the same blocks from it."""

    def __init__(self, places: dict[str, tuple], size: int) -> None:
        self.size = max(1, int(size))
        self.blocks: list[Block] = []
        self.of_gene: dict[str, int] = {}
        order = sorted(places, key=lambda g: (_natural(places[g][0]), places[g][1], g))
        for i, gene in enumerate(order):
            if i % self.size == 0:
                self.blocks.append(Block(len(self.blocks) + 1))
            b = self.blocks[-1]
            seqid, start, end = places[gene][:3]
            b.genes.append(gene)
            self.of_gene[gene] = b.number
            if b.spans and b.spans[-1][0] == seqid:
                b.spans[-1][2] = max(b.spans[-1][2], end)
            else:
                b.spans.append([seqid, start, end])
        self._by_seqid: dict[str, list[tuple[int, int, int]]] = {}
        for b in self.blocks:
            for seqid, start, end in b.spans:
                self._by_seqid.setdefault(seqid, []).append((start, end, b.number))
        for spans in self._by_seqid.values():
            spans.sort()

    def __len__(self) -> int:
        return len(self.blocks)

    def get(self, number: int) -> Block | None:
        return self.blocks[number - 1] if 1 <= number <= len(self.blocks) else None

    def at(self, seqid: str, pos: int) -> int:
        """The block at a place (the nearest one on the sequence); 0 when none."""
        spans = self._by_seqid.get(seqid)
        if not spans:
            return 0
        best = min(spans, key=lambda s: 0 if s[0] <= pos <= s[1]
                   else min(abs(pos - s[0]), abs(pos - s[1])))
        return best[2]

    def of(self, gene: str, place: tuple | None = None) -> int:
        """A gene's block: where it was at the start, else (a new gene) by its place."""
        k = self.of_gene.get(gene, 0)
        if not k and place and place[0]:
            k = self.at(place[0], (place[1] + place[2]) // 2)
        return k

    def order_for(self, name: str) -> list[int]:
        """The order in which ``name`` is offered free blocks: everyone starts at a
        different place of the genome and goes on from there, so two curators who take
        "the next block" at the same moment rarely meet."""
        n = len(self.blocks)
        if not n:
            return []
        import hashlib

        first = int(hashlib.sha1(name.lower().encode("utf-8")).hexdigest(), 16) % n
        return [(first + i) % n + 1 for i in range(n)]

    def next_free(self, name: str, claims: dict[int, dict]) -> int:
        return next((k for k in self.order_for(name) if k not in claims), 0)
