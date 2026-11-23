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
        comments/Alice.jsonl Alice's comments and replies, one per line (written by Alice)
        photos/Alice.png     Alice's photo, a small square picture (Alice or a manager)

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

    def remove_member(self, name: str, by: str = "") -> None:
        """Take a name off the list. Their work stays; the blocks they held are free
        again (kept as "removed", so a claim in their own file no longer counts). The
        Team page never offers it for oneself, so a team keeps its last manager."""
        data = self.settings()
        data["members"].pop(name, None)
        data.setdefault("removed", {})[name] = {"at": now(), "by": by}
        self.save_settings(data)

    def set_role(self, name: str, role: str, by: str = "") -> None:
        """Make someone a manager or a curator; the last manager cannot become a
        curator, so a team always has one."""
        data = self.settings()
        if name not in data["members"]:
            raise ValueError(f"\"{name}\" is not in the team.")
        managers = [n for n, m in data["members"].items() if m.get("role") == MANAGER]
        if role != MANAGER and managers == [name]:
            raise ValueError("The team's last manager stays a manager: make someone else "
                             "a manager first.")
        data["members"][name]["role"] = role
        data["members"][name]["role_by"] = by
        self.save_settings(data)

    def removed(self) -> set[str]:
        got = self.settings().get("removed") or {}
        members = self.members()
        return {n for n in got if n not in members}

    def utr_tolerance(self) -> int:
        """bp the transcript ends of the same model may differ in a merge (default 30;
        0: every difference is two versions)."""
        from genome_vcs.merge import UTR_TOLERANCE

        try:
            return max(0, min(100, int(self.settings().get("utr_tolerance", UTR_TOLERANCE))))
        except (TypeError, ValueError):
            return UTR_TOLERANCE

    def team_evidence(self) -> list[str]:
        """Evidence tracks (paths relative to the shared folder, or absolute) the
        managers ask everyone to load."""
        got = self.settings().get("evidence") or []
        return [str(x) for x in got if str(x).strip()]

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

    # photos ---------------------------------------------------------------------

    def _photo_path(self, name: str) -> Path:
        return self.root / "photos" / (file_name(name) + ".png")

    def photo(self, name: str) -> Path | None:
        p = self._photo_path(name)
        return p if p.is_file() else None

    def set_photo(self, name: str, png: bytes | None) -> None:
        """Save ``name``'s photo (PNG bytes, already small and square); None removes it."""
        path = self._photo_path(name)
        if png is None:
            path.unlink(missing_ok=True)
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
        tmp.write_bytes(png)
        os.replace(tmp, path)

    def photos(self) -> dict[str, Path]:
        """{file name of a person (lower case): their photo}."""
        d = self.root / "photos"
        if not d.is_dir():
            return {}
        return {p.stem.lower(): p for p in d.glob("*.png") if not p.name.startswith(".")}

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
        gone = self.removed()
        for name, data in self.everyone().items():
            if name in gone:
                continue
            for key, info in (data.get("blocks") or {}).items():
                try:
                    k = int(key)
                except ValueError:
                    continue
                if not info.get("taken"):
                    continue             # only a finish mark on a block a manager gave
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
        # a manager's word (team.json) holds over every claim made before it
        everyone = None
        for key, a in self.assigned().items():
            try:
                k = int(key)
            except ValueError:
                continue
            at, who = str(a.get("at", "")), str(a.get("name", ""))
            have = out.get(k)
            if have is not None and have["taken"] > at:
                continue                 # taken after the manager's word: it stands
            if not who or who in gone:
                out.pop(k, None)
                continue
            if everyone is None:
                everyone = self.everyone()
            data = everyone.get(who) or {}
            if str((data.get("released") or {}).get(key, "")) > at:
                out.pop(k, None)         # they gave it back after it was given to them
                continue
            own = (data.get("blocks") or {}).get(key) or {}
            out[k] = {"name": who, "taken": at, "done": str(own.get("done", "") or ""),
                      "also": [], "by": str(a.get("by", ""))}
        return out

    def assigned(self) -> dict[str, dict]:
        """The managers' word on blocks: ``{"12": {"name", "by", "at"}}``; name ""
        means the manager cleared the block."""
        got = self.settings().get("assigned") or {}
        return got if isinstance(got, dict) else {}

    def assign(self, block: int, name: str, by: str) -> None:
        """A manager gives a block to ``name`` ("" clears it: Not assigned)."""
        if not self.is_manager(by):
            raise ValueError("Only a manager gives blocks to others or clears them.")
        data = self.settings()
        got = dict(data.get("assigned") or {})
        got[str(block)] = {"name": name, "by": by, "at": now()}
        data["assigned"] = got
        self.save_settings(data)

    def take(self, name: str, block: int) -> bool:
        """Take a free block under your own name. False when someone holds it."""
        held = self.claims().get(block)
        if held is not None and held["name"] != name:
            return False
        if held is not None:
            return True                  # yours already
        data = self.person(name)
        data.setdefault("blocks", {})[str(block)] = {"taken": now(), "done": ""}
        (data.get("released") or {}).pop(str(block), None)
        self.save_person(name, data)
        return True

    def give_back(self, name: str, block: int) -> None:
        data = self.person(name)
        (data.get("blocks") or {}).pop(str(block), None)
        data.setdefault("released", {})[str(block)] = now()
        self.save_person(name, data)

    def set_done(self, name: str, block: int, done: bool = True) -> None:
        data = self.person(name)
        info = data.setdefault("blocks", {}).get(str(block))
        if info is None:
            # a block a manager gave: the finish mark goes into the curator's own file
            info = data["blocks"][str(block)] = {"taken": "", "done": ""}
        info["done"] = now() if done else ""
        self.save_person(name, data)


    # live numbers and what each person did lately (their own file) ---------------

    def save_progress(self, name: str, progress: dict) -> None:
        """``progress``: {"genes", "confirmed", "transcripts", "bp", "at", …} as counted
        on that person's computer, so everyone sees it without a Sync."""
        data = self.person(name)
        data["progress"] = dict(progress, at=now())
        self.save_person(name, data)

    EVENTS_KEPT = 60

    def add_event(self, name: str, text: str, where: str = "", kind: str = "",
                  blocks=()) -> None:
        """One line of what ``name`` did ("took block 15", "shared 12 genes …");
        ``blocks``: the blocks it touched (a change in someone's region shows amber)."""
        data = self.person(name)
        ev = list(data.get("events") or [])
        ev.append({"at": now(), "text": text, "where": where, "kind": kind,
                   "blocks": sorted({int(b) for b in blocks})})
        data["events"] = ev[-self.EVENTS_KEPT:]
        self.save_person(name, data)

    def activity(self, limit: int = 100) -> list[dict]:
        """Everyone's recent lines, newest first: {"name", "at", "text", "where"}."""
        out = []
        for name, data in self.everyone().items():
            for e in data.get("events") or []:
                if isinstance(e, dict) and e.get("text"):
                    out.append(dict(e, name=name))
        out.sort(key=lambda e: (e.get("at", ""), e["name"]), reverse=True)
        return out[:limit]

    # comments: each person appends to their own file ------------------------------

    def _comments_path(self, name: str) -> Path:
        return self.root / "comments" / (file_name(name) + ".jsonl")

    def add_comment(self, name: str, text: str, to: str = "", about: dict | None = None,
                    reply_to: str = "") -> dict:
        """A comment (or a reply, ``reply_to`` its thread's id) by ``name``. ``to``: a
        name, "Managers" or "Everyone". ``about``: {"kind": "gene" | "block" | "person",
        "id", "where"}."""
        import uuid

        entry = {"id": uuid.uuid4().hex[:12], "by": name, "at": now(), "text": text,
                 "to": to or "Everyone", "about": dict(about or {}), "reply_to": reply_to}
        self._append(name, entry)
        return entry

    def mark_done(self, name: str, thread: str, done: bool = True) -> None:
        self._append(name, {"done": thread, "by": name, "at": now(), "on": bool(done)})

    def _append(self, name: str, entry: dict) -> None:
        path = self._comments_path(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        old = path.read_text(encoding="utf-8") if path.is_file() else ""
        tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
        tmp.write_text(old + json.dumps(entry, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(tmp, path)

    def threads(self) -> list[dict]:
        """Every comment thread, newest activity first: the first comment's fields plus
        "replies" (oldest first), "done" (bool), "last" (time of the newest line)."""
        lines: list[dict] = []
        folder = self.root / "comments"
        if folder.is_dir():
            for p in sorted(folder.glob("*.jsonl")):
                try:
                    text = p.read_text(encoding="utf-8")
                except OSError:
                    continue
                for ln in text.splitlines():
                    try:
                        got = json.loads(ln)
                    except ValueError:
                        continue            # a half-arrived line: next time
                    if isinstance(got, dict):
                        lines.append(got)
        lines.sort(key=lambda e: (e.get("at", ""), e.get("id", "")))
        heads: dict[str, dict] = {}
        for e in lines:
            if "done" in e:
                continue
            if not e.get("reply_to"):
                heads[e["id"]] = dict(e, replies=[], done=False, last=e.get("at", ""))
        for e in lines:
            if "done" in e:
                h = heads.get(e["done"])
                if h is not None:
                    h["done"] = bool(e.get("on", True))
                    h["done_by"] = e.get("by", "")
                    h["last"] = max(h["last"], e.get("at", ""))
            elif e.get("reply_to") in heads:
                h = heads[e["reply_to"]]
                h["replies"].append(e)
                h["last"] = max(h["last"], e.get("at", ""))
        return sorted(heads.values(), key=lambda h: h["last"], reverse=True)

    # what changed in the folder ------------------------------------------------------

    def signature(self) -> dict[str, tuple[int, int]]:
        """{file: (mtime_ns, size)} of every team file and the shared copy: compared
        between two looks to see what arrived."""
        out: dict[str, tuple[int, int]] = {}
        paths = [self.shared, self.root / "team.json"]
        for sub in ("people", "comments", "photos"):
            d = self.root / sub
            if d.is_dir():
                paths += sorted(d.iterdir())
        for p in paths:
            if p.name.startswith("."):
                continue                     # a write in progress
            try:
                st = p.stat()
            except OSError:
                continue
            out[str(p)] = (st.st_mtime_ns, st.st_size)
        return out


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
