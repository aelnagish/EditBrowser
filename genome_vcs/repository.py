"""The repository: one SQLite file holding every version of one annotation.

Objects are immutable and named by their SHA-1, as in git: a *blob* is the text of one
unit (a gene with its transcripts and parts), a *commit* records its parents, author,
time, message and the units it changed against its first parent. A *branch* is a name
pointing at a commit. The *working file* is the GFF3 the curator edits; ``commit`` reads
it, ``switch``, ``merge`` and ``restore`` write it. Schema and rules: SPEC.md.
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import json
import sqlite3
import zlib
from collections import OrderedDict
from dataclasses import dataclass
from pathlib import Path

from genome_vcs import diff as df
from genome_vcs import merge as mg
from genome_vcs import serialization as ser

FORMAT = "1"
SUFFIX = ".gvcs"
SHARED = "shared/"               # branches as last seen in the shared copy
SNAPSHOT_EVERY = 100             # a full list of units every so many commits, for speed

SCHEMA = """
CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS config(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS blobs(hash TEXT PRIMARY KEY, body BLOB NOT NULL);
CREATE TABLE IF NOT EXISTS commits(
    id TEXT PRIMARY KEY, parent TEXT, parent2 TEXT, author TEXT NOT NULL,
    time TEXT NOT NULL, message TEXT NOT NULL, depth INTEGER NOT NULL);
CREATE TABLE IF NOT EXISTS changes(
    commit_id TEXT NOT NULL, unit TEXT NOT NULL, hash TEXT,
    PRIMARY KEY(commit_id, unit));
CREATE INDEX IF NOT EXISTS changes_unit ON changes(unit);
CREATE TABLE IF NOT EXISTS snapshots(
    commit_id TEXT NOT NULL, unit TEXT NOT NULL, hash TEXT NOT NULL,
    PRIMARY KEY(commit_id, unit));
CREATE TABLE IF NOT EXISTS refs(name TEXT PRIMARY KEY, commit_id TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS merge_state(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS conflicts(
    unit TEXT PRIMARY KEY, base TEXT, ours TEXT, theirs TEXT);
"""


class VCSError(RuntimeError):
    """A step that cannot be done; the message says why, for the curator."""


@dataclass(frozen=True)
class Commit:
    id: str
    parent: str | None
    parent2: str | None
    author: str
    time: str
    message: str
    depth: int

    @property
    def short(self) -> str:
        return self.id[:8]


@dataclass
class Conflict:
    unit: str
    base: str | None            # the unit's text in each version (None: not there)
    ours: str | None
    theirs: str | None

    @property
    def place(self) -> tuple[str, int, int, str]:
        return ser.unit_place(self.ours or self.theirs or self.base or "")


@dataclass
class MergeResult:
    branch: str
    kind: str                   # "up to date", "fast-forward", "merged", "conflicts"
    commit: str | None = None
    merged: int = 0             # units taken from the other side or merged
    conflicts: list[Conflict] | None = None
    warnings: list[str] | None = None


def _now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).replace(microsecond=0).isoformat()


def clean_name(name: str) -> str:
    keep = "".join(c if c.isalnum() or c in "-_." else "_" for c in name.strip())
    return keep.strip("._") or "curator"


class Repository:
    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self.db = sqlite3.connect(str(self.path), timeout=30, isolation_level=None)
        self.db.execute("PRAGMA journal_mode=DELETE")    # WAL breaks on network drives
        self.db.executescript(SCHEMA)
        self._blobs: OrderedDict[str, str] = OrderedDict()
        self._states: OrderedDict[str, dict[str, str]] = OrderedDict()

    # opening ---------------------------------------------------------------

    @staticmethod
    def path_for(working: Path) -> Path:
        working = Path(working)
        return working.with_name(working.name + SUFFIX)

    @classmethod
    def create(cls, path: Path, name: str = "") -> "Repository":
        path = Path(path)
        if path.exists():
            raise VCSError(f"{path} exists already.")
        path.parent.mkdir(parents=True, exist_ok=True)
        repo = cls(path)
        repo._set("meta", "format", FORMAT)
        repo._set("meta", "name", name or path.stem)
        repo._set("meta", "created", _now())
        return repo

    @classmethod
    def open(cls, path: Path) -> "Repository":
        path = Path(path)
        if not path.is_file():
            raise VCSError(f"There is no annotation repository at {path}.")
        repo = cls(path)
        fmt = repo._get("meta", "format")
        if fmt != FORMAT:
            repo.close()
            raise VCSError(f"{path} is not a genome_vcs repository (format {fmt}).")
        return repo

    @classmethod
    def find(cls, working: Path) -> "Repository | None":
        p = cls.path_for(working)
        return cls.open(p) if p.is_file() else None

    @classmethod
    def init(cls, working: Path, user: str, branch: str = "main",
             message: str = "Start curation") -> "Repository":
        """A repository for the annotation ``working``, next to it, with a first commit
        of the file as it is."""
        working = Path(working)
        repo = cls.create(cls.path_for(working), name=working.name)
        repo._set("meta", "file_name", working.name)
        repo.working = working
        repo.user = user
        repo._set("config", "head", branch)
        repo.commit(message)
        return repo

    def close(self) -> None:
        self.db.close()

    # settings --------------------------------------------------------------

    def _get(self, table: str, key: str, default: str = "") -> str:
        row = self.db.execute(f"SELECT value FROM {table} WHERE key=?", (key,)).fetchone()
        return row[0] if row and row[0] is not None else default

    def _set(self, table: str, key: str, value: str | None) -> None:
        if value is None:
            self.db.execute(f"DELETE FROM {table} WHERE key=?", (key,))
        else:
            self.db.execute(f"INSERT OR REPLACE INTO {table} VALUES (?, ?)", (key, value))

    @property
    def user(self) -> str:
        return self._get("config", "user")

    @user.setter
    def user(self, name: str) -> None:
        self._set("config", "user", name.strip())

    @property
    def head(self) -> str:
        return self._get("config", "head", "main")

    @property
    def remote(self) -> str:
        return self._get("config", "remote")

    @remote.setter
    def remote(self, path: str) -> None:
        self._set("config", "remote", str(path) if path else None)

    @property
    def working(self) -> Path:
        w = self._get("config", "working")
        if not w:
            return self.path.with_name(self._get("meta", "file_name", "annotation.gff3"))
        p = Path(w)
        return p if p.is_absolute() else self.path.parent / p

    @working.setter
    def working(self, path: Path) -> None:
        path = Path(path).resolve()
        try:
            text = str(path.relative_to(self.path.parent.resolve()))
        except ValueError:
            text = str(path)
        self._set("config", "working", text)

    # objects ---------------------------------------------------------------

    def put_blob(self, text: str) -> str:
        h = ser.digest(text)
        self.db.execute("INSERT OR IGNORE INTO blobs VALUES (?, ?)",
                        (h, zlib.compress(text.encode("utf-8"), 6)))
        return h

    def blob(self, h: str) -> str:
        got = self._blobs.get(h)
        if got is None:
            row = self.db.execute("SELECT body FROM blobs WHERE hash=?", (h,)).fetchone()
            if row is None:
                raise VCSError(f"The repository is missing data ({h[:8]}).")
            got = zlib.decompress(row[0]).decode("utf-8")
            self._blobs[h] = got
            if len(self._blobs) > 50_000:
                self._blobs.popitem(last=False)
        return got

    def get_commit(self, cid: str) -> Commit:
        row = self.db.execute("SELECT * FROM commits WHERE id=?", (cid,)).fetchone()
        if row is None:
            raise VCSError(f"No commit {cid[:8]}.")
        return Commit(*row)

    def _graph(self) -> dict[str, tuple[str | None, str | None, int]]:
        return {r[0]: (r[1], r[2], r[3]) for r in
                self.db.execute("SELECT id, parent, parent2, depth FROM commits")}

    def ref(self, name: str) -> str | None:
        row = self.db.execute("SELECT commit_id FROM refs WHERE name=?", (name,)).fetchone()
        return row[0] if row else None

    def _set_ref(self, name: str, cid: str) -> None:
        self.db.execute("INSERT OR REPLACE INTO refs VALUES (?, ?)", (name, cid))

    def resolve_ref(self, what: str) -> str:
        """A branch, a shared branch, or a commit id (or its first 6+ letters)."""
        for name in (what, SHARED + what):
            cid = self.ref(name)
            if cid:
                return cid
        if len(what) >= 6:
            rows = self.db.execute("SELECT id FROM commits WHERE id LIKE ?",
                                   (what + "%",)).fetchall()
            if len(rows) == 1:
                return rows[0][0]
        raise VCSError(f"No branch or commit called {what}.")

    def head_commit(self) -> str | None:
        return self.ref(self.head)

    def state(self, cid: str | None) -> dict[str, str]:
        """The units of a commit: unit -> blob hash."""
        if cid is None:
            return {}
        got = self._states.get(cid)
        if got is not None:
            self._states.move_to_end(cid)
            return dict(got)
        chain = []
        cur: str | None = cid
        base: dict[str, str] = {}
        while cur is not None:
            if cur in self._states:
                base = dict(self._states[cur])
                break
            snap = self.db.execute("SELECT unit, hash FROM snapshots WHERE commit_id=?",
                                   (cur,)).fetchall()
            if snap:
                base = dict(snap)
                break
            chain.append(cur)
            row = self.db.execute("SELECT parent FROM commits WHERE id=?", (cur,)).fetchone()
            if row is None:
                raise VCSError(f"The repository is missing commit {cur[:8]}.")
            cur = row[0]
        for c in reversed(chain):
            for unit, h in self.db.execute("SELECT unit, hash FROM changes WHERE commit_id=?",
                                           (c,)):
                if h is None:
                    base.pop(unit, None)
                else:
                    base[unit] = h
        self._states[cid] = dict(base)
        if len(self._states) > 8:
            self._states.popitem(last=False)
        return base

    # the working file ------------------------------------------------------

    def read_working(self) -> dict[str, str]:
        path = self.working
        if not path.is_file():
            raise VCSError(f"The annotation file {path} is missing.")
        units = ser.split_units(path.read_text(encoding="utf-8"))
        self.db.execute("BEGIN")
        try:
            out = {k: self.put_blob(v) for k, v in units.items()}
            self.db.execute("COMMIT")
        except Exception:
            self.db.execute("ROLLBACK")
            raise
        return out

    def write_working(self, state: dict[str, str]) -> None:
        import os

        text = ser.join_units({k: self.blob(h) for k, h in state.items()})
        path = self.working
        tmp = path.with_name(path.name + ".tmp")
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, path)

    def status(self) -> list[df.Change]:
        """What changed in the working file since the last commit."""
        return df.diff_states(self.state(self.head_commit()), self.read_working(), self.blob)

    def dirty(self) -> bool:
        return bool(self.status())

    # commits ---------------------------------------------------------------

    def commit(self, message: str = "", author: str | None = None, *,
               state: dict[str, str] | None = None, parent2: str | None = None) -> str | None:
        """Record the working file (or ``state``) as a new commit on the current branch.
        None when nothing changed (stamps and line order do not count)."""
        author = (author or self.user or "unknown").strip()
        parent = self.head_commit()
        state = self.read_working() if state is None else state
        before = self.state(parent)
        changes = {k: h for k, h in state.items() if before.get(k) != h}
        changes.update({k: None for k in before if k not in state})
        if parent2 is None and parent is not None:
            if not df.diff_states(before, state, self.blob):
                return None
        graph = self._graph()
        depth = 1 + max([graph[p][2] for p in (parent, parent2) if p in graph] or [0])
        when = _now()
        body = json.dumps([parent, parent2, author, when, message,
                           sorted(changes.items(), key=lambda kv: kv[0])])
        cid = hashlib.sha1(body.encode("utf-8")).hexdigest()
        self.db.execute("BEGIN")
        try:
            self.db.execute("INSERT INTO commits VALUES (?,?,?,?,?,?,?)",
                            (cid, parent, parent2, author, when, message or "(no message)",
                             depth))
            self.db.executemany("INSERT INTO changes VALUES (?,?,?)",
                                [(cid, k, h) for k, h in changes.items()])
            if depth % SNAPSHOT_EVERY == 0:
                self.db.executemany("INSERT INTO snapshots VALUES (?,?,?)",
                                    [(cid, k, h) for k, h in state.items()])
            self._set_ref(self.head, cid)
            self.db.execute("COMMIT")
        except Exception:
            self.db.execute("ROLLBACK")
            raise
        self._states[cid] = dict(state)
        return cid

    def log(self, ref: str | None = None, n: int = 200) -> list[Commit]:
        """The commits behind a branch, newest first."""
        cid = self.resolve_ref(ref) if ref else self.head_commit()
        seen = self.ancestors(cid) if cid else set()
        commits = [self.get_commit(c) for c in seen]
        commits.sort(key=lambda c: (c.time, c.depth), reverse=True)
        return commits[:n]

    def history(self, unit: str, ref: str | None = None) -> list[tuple[Commit, str | None]]:
        """The commits behind a branch that changed one gene, newest first, with the
        gene's text after each (None: deleted)."""
        cid = self.resolve_ref(ref) if ref else self.head_commit()
        mine = self.ancestors(cid) if cid else set()
        out = []
        for c, h in self.db.execute("SELECT commit_id, hash FROM changes WHERE unit=?",
                                    (unit,)).fetchall():
            if c in mine:
                out.append((self.get_commit(c), self.blob(h) if h else None))
        out.sort(key=lambda x: (x[0].time, x[0].depth), reverse=True)
        return out

    def diff(self, a: str | None, b: str | None = None) -> list[df.Change]:
        """Feature-level differences from ``a`` to ``b`` (branches or commits; None:
        the working file)."""
        sa = self.read_working() if a is None else self.state(self.resolve_ref(a))
        sb = self.read_working() if b is None else self.state(self.resolve_ref(b))
        return df.diff_states(sa, sb, self.blob)

    # branches --------------------------------------------------------------

    def branches(self, shared: bool = False) -> list[str]:
        rows = [r[0] for r in self.db.execute("SELECT name FROM refs ORDER BY name")]
        return [r for r in rows if r.startswith(SHARED) == shared]

    def create_branch(self, name: str, start: str | None = None) -> str:
        if self.ref(name):
            raise VCSError(f"The branch {name} exists already.")
        cid = self.resolve_ref(start) if start else self.head_commit()
        if cid is None:
            raise VCSError("There is nothing to branch from yet.")
        self._set_ref(name, cid)
        return name

    def switch(self, name: str) -> None:
        """Work on another branch: the working file becomes its version."""
        self._need_clean("switching branch")
        cid = self.ref(name) or self.ref(SHARED + name)
        if cid is None:
            raise VCSError(f"No branch {name}.")
        if not self.ref(name):
            self._set_ref(name, cid)          # a shared branch: a branch of one's own now
        self._set("config", "head", name)
        self.write_working(self.state(cid))

    def _need_clean(self, doing: str) -> None:
        if self.merging():
            raise VCSError(f"Finish the merge before {doing}.")
        if self.dirty():
            raise VCSError(f"Commit your changes before {doing}.")

    # merging ---------------------------------------------------------------

    def ancestors(self, cid: str, graph=None) -> set[str]:
        graph = graph or self._graph()
        seen, todo = set(), [cid]
        while todo:
            c = todo.pop()
            if c is None or c in seen or c not in graph:
                continue
            seen.add(c)
            todo += [graph[c][0], graph[c][1]]
        return seen

    def merge_base(self, a: str, b: str) -> str | None:
        graph = self._graph()
        common = self.ancestors(a, graph) & self.ancestors(b, graph)
        if not common:
            return None
        return max(common, key=lambda c: (graph[c][2], c))

    def merging(self) -> bool:
        return bool(self._get("merge_state", "theirs"))

    def merge(self, branch: str, author: str | None = None) -> MergeResult:
        """Merge another branch into this one, gene by gene. Without conflicts this makes
        the merge commit; with conflicts the working file keeps our version of those
        genes until ``resolve`` and ``finish_merge``."""
        self._need_clean("merging")
        theirs = self.resolve_ref(branch)
        ours = self.head_commit()
        if ours is None:
            self._set_ref(self.head, theirs)
            self.write_working(self.state(theirs))
            return MergeResult(branch, "fast-forward", theirs)
        graph = self._graph()
        if theirs in self.ancestors(ours, graph):
            return MergeResult(branch, "up to date", ours)
        if ours in self.ancestors(theirs, graph):
            n = len(self.diff(ours, theirs))
            self._set_ref(self.head, theirs)
            self.write_working(self.state(theirs))
            return MergeResult(branch, "fast-forward", theirs, merged=n)
        base = self.merge_base(ours, theirs)
        sm = mg.merge_states(self.state(base), self.state(ours), self.state(theirs), self.blob)
        for text in sm.new_blobs.values():
            self.put_blob(text)
        n = sum(1 for how in sm.auto.values() if how != "ours")
        if not sm.conflicts:
            cid = self.commit(f"Merge {branch}", author, state=sm.merged, parent2=theirs)
            self.write_working(sm.merged)
            return MergeResult(branch, "merged", cid, n, [], sm.warnings)
        self.db.execute("BEGIN")
        self._set("merge_state", "theirs", theirs)
        self._set("merge_state", "branch", branch)
        self._set("merge_state", "warnings", json.dumps(sm.warnings))
        self.db.executemany("INSERT OR REPLACE INTO conflicts VALUES (?,?,?,?)", sm.conflicts)
        self.db.execute("COMMIT")
        self.write_working(sm.merged)
        return MergeResult(branch, "conflicts", None, n, self.conflicts(), sm.warnings)

    def conflicts(self) -> list[Conflict]:
        out = []
        for unit, b, o, t in self.db.execute("SELECT * FROM conflicts ORDER BY unit"):
            out.append(Conflict(unit, *(self.blob(h) if h else None for h in (b, o, t))))
        return out

    def resolve(self, choices: dict[str, str]) -> int:
        """Settle conflicts: unit -> "ours", "theirs" or "base". The working file gets
        the chosen versions. Returns the number still open."""
        rows = {r[0]: r[1:] for r in self.db.execute("SELECT * FROM conflicts")}
        state = self.read_working()
        for unit, side in choices.items():
            if unit not in rows:
                continue
            h = rows[unit][("base", "ours", "theirs").index(side)]
            if h is None:
                state.pop(unit, None)
            else:
                state[unit] = h
            self.db.execute("DELETE FROM conflicts WHERE unit=?", (unit,))
        self.write_working(state)
        return self.db.execute("SELECT COUNT(*) FROM conflicts").fetchone()[0]

    def finish_merge(self, author: str | None = None) -> str:
        if not self.merging():
            raise VCSError("No merge is waiting.")
        left = self.db.execute("SELECT COUNT(*) FROM conflicts").fetchone()[0]
        if left:
            raise VCSError(f"{left} conflict(s) are not settled yet.")
        theirs = self._get("merge_state", "theirs")
        branch = self._get("merge_state", "branch")
        cid = self.commit(f"Merge {branch}", author, parent2=theirs)
        self.db.execute("DELETE FROM merge_state")
        return cid

    def abort_merge(self) -> None:
        self.db.execute("DELETE FROM merge_state")
        self.db.execute("DELETE FROM conflicts")
        self.write_working(self.state(self.head_commit()))

    # going back ------------------------------------------------------------

    def revert(self, commit: str, author: str | None = None) -> tuple[str | None, list[str]]:
        """Undo one commit with a new commit. Genes changed again since are left as they
        are and returned."""
        self._need_clean("reverting")
        cid = self.resolve_ref(commit)
        c = self.get_commit(cid)
        before, after = self.state(c.parent), self.state(cid)
        now = self.state(self.head_commit())
        skipped = []
        for unit in set(before) | set(after):
            if before.get(unit) == after.get(unit):
                continue
            if now.get(unit) != after.get(unit):
                skipped.append(unit)
                continue
            if unit in before:
                now[unit] = before[unit]
            else:
                now.pop(unit, None)
        new = self.commit(f"Revert {c.short}: {c.message}", author, state=now)
        if new:
            self.write_working(now)
        return new, sorted(skipped)

    def restore(self, commit: str, units: list[str] | None = None,
                author: str | None = None) -> str | None:
        """Bring back the version of a commit, of everything or of some genes, as a new
        commit."""
        self._need_clean("restoring")
        cid = self.resolve_ref(commit)
        old = self.state(cid)
        now = self.state(self.head_commit())
        if units is None:
            now = old
        else:
            for u in units:
                if u in old:
                    now[u] = old[u]
                else:
                    now.pop(u, None)
        what = "everything" if units is None else ", ".join(units[:5])
        new = self.commit(f"Restore {what} from {cid[:8]}", author, state=now)
        if new:
            self.write_working(now)
        return new

    # sharing ---------------------------------------------------------------

    def _copy_to(self, other: Path, cids: set[str]) -> None:
        """Copy commits (and the blobs they need) into the repository file ``other``."""
        self.db.execute("ATTACH DATABASE ? AS r", (str(other),))
        try:
            self.db.execute("BEGIN IMMEDIATE")
            have = {r[0] for r in self.db.execute("SELECT id FROM r.commits")}
            new = [c for c in cids if c not in have]
            self.db.execute("CREATE TEMP TABLE IF NOT EXISTS moving(id TEXT PRIMARY KEY)")
            self.db.execute("DELETE FROM moving")
            self.db.executemany("INSERT INTO moving VALUES (?)", [(c,) for c in new])
            self.db.execute("INSERT OR IGNORE INTO r.commits SELECT * FROM main.commits "
                            "WHERE id IN (SELECT id FROM moving)")
            self.db.execute("INSERT OR IGNORE INTO r.changes SELECT * FROM main.changes "
                            "WHERE commit_id IN (SELECT id FROM moving)")
            self.db.execute("INSERT OR IGNORE INTO r.snapshots SELECT * FROM main.snapshots "
                            "WHERE commit_id IN (SELECT id FROM moving)")
            self.db.execute("INSERT OR IGNORE INTO r.blobs SELECT * FROM main.blobs WHERE "
                            "hash IN (SELECT hash FROM main.changes WHERE commit_id IN "
                            "(SELECT id FROM moving) UNION SELECT hash FROM main.snapshots "
                            "WHERE commit_id IN (SELECT id FROM moving))")
            self.db.execute("COMMIT")
        except Exception:
            self.db.execute("ROLLBACK")
            raise
        finally:
            self.db.execute("DETACH DATABASE r")

    def push(self, remote: str | Path | None = None, branch: str | None = None) -> str:
        """Send a branch (the current one) to the shared copy. Refused when the shared
        copy has commits on that branch this copy has not merged."""
        remote = Path(remote or self.remote or "")
        if not str(remote) or str(remote) == ".":
            raise VCSError("There is no shared copy yet.")
        branch = branch or self.head
        cid = self.ref(branch)
        if cid is None:
            raise VCSError(f"The branch {branch} has no commits.")
        other = Repository.open(remote)
        try:
            there = other.ref(branch)
            if there and there != cid and there not in self.ancestors(cid):
                raise VCSError(f"The shared copy has newer work on {branch}: "
                               "get it first (merge it), then share again.")
            other.close()
            self._copy_to(remote, self.ancestors(cid))
            other = Repository.open(remote)
            other._set_ref(branch, cid)
        finally:
            other.close()
        self._set_ref(SHARED + branch, cid)
        return branch

    def fetch(self, remote: str | Path | None = None) -> list[str]:
        """Bring every branch of the shared copy here (as ``shared/<name>``)."""
        remote = Path(remote or self.remote or "")
        if not str(remote) or str(remote) == ".":
            raise VCSError("There is no shared copy yet.")
        other = Repository.open(remote)
        try:
            refs = dict(other.db.execute("SELECT name, commit_id FROM refs"))
            refs = {k: v for k, v in refs.items() if not k.startswith(SHARED)}
            need: set[str] = set()
            for cid in refs.values():
                need |= other.ancestors(cid)
            other._copy_to(self.path, need)
        finally:
            other.close()
        for name, cid in refs.items():
            self._set_ref(SHARED + name, cid)
        return sorted(refs)

    def make_shared(self, path: Path) -> Path:
        """A shared copy at ``path`` (a file in a shared folder) with this copy's
        branches; it becomes this copy's remote."""
        path = Path(path)
        shared = Repository.create(path, name=self._get("meta", "name"))
        shared._set("meta", "file_name", self._get("meta", "file_name"))
        shared._set("meta", "shared", "1")
        shared.close()
        self.remote = str(path)
        for b in self.branches():
            self.push(path, b)
        # teammates' branches as last fetched: a new shared copy made after the old
        # one was lost still carries everyone's work this copy has seen
        mine = set(self.branches())
        for name in self.branches(shared=True):
            branch, cid = name[len(SHARED):], self.ref(name)
            if branch in mine or not cid:
                continue
            self._copy_to(path, self.ancestors(cid))
            other = Repository.open(path)
            try:
                if not other.ref(branch):
                    other._set_ref(branch, cid)
            finally:
                other.close()
        return path

    @classmethod
    def clone(cls, remote: Path, folder: Path, user: str,
              branch: str | None = None) -> "Repository":
        """A copy of the shared repository in ``folder``, with the annotation file
        written there; the curator works on ``branch`` (default: main)."""
        remote, folder = Path(remote), Path(folder)
        src = cls.open(remote)
        name = src._get("meta", "file_name") or "annotation.gff3"
        working = folder / name
        target = cls.path_for(working)
        if target.exists() or working.exists():
            src.close()
            raise VCSError(f"{working} exists already: choose another folder.")
        folder.mkdir(parents=True, exist_ok=True)
        dst = sqlite3.connect(str(target))
        src.db.backup(dst)
        dst.close()
        src.close()
        repo = cls(target)
        for table in ("config", "merge_state", "conflicts", "refs"):
            repo.db.execute(f"DELETE FROM {table}")
        repo._set("meta", "shared", None)
        repo.remote = str(remote.resolve())
        repo.user = user
        repo.working = working
        repo.fetch()
        names = repo.branches(shared=True)
        pick = branch or ("main" if SHARED + "main" in names else
                          (names[0][len(SHARED):] if names else "main"))
        repo._set("config", "head", pick)
        cid = repo.ref(SHARED + pick)
        if cid:
            repo._set_ref(pick, cid)
        repo.write_working(repo.state(cid))
        return repo
