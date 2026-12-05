# genome_vcs: technical specification (v1)

A git-like version control engine for genome annotations. Its unit is the **gene**, not
the text line, so it can diff and merge what curators actually change. It is pure
Python + SQLite and does not depend on Qt or GenomeBrowser, so other tools (RepeatViewer)
can use it.

## Concepts

| git | genome_vcs |
|---|---|
| repository | one SQLite file, `<annotation>.gff3_history_db.sqlite` (before 2026-12-05 `<annotation>.gff3.gvcs`, renamed when met), next to the annotation |
| blob | one **unit**: a top-level feature (gene, TE, repeat) with every feature below it, as GFF3 lines |
| tree | the state of a commit: `{unit key → blob hash}` |
| commit | immutable, named by SHA-1: parents, author, time, message, units changed |
| branch | a name pointing at a commit (`main`, `curator/<name>`) |
| working tree | the GFF3 file the curator edits in GenomeBrowser |
| remote | a **shared copy**: one more SQLite file, `<team>_team_history_db.sqlite` (old: `<team>.team.gvcs`), in a folder everyone reaches |

Unit keys are the top feature's `ID` (or `seqid:type:start-end:strand` when it has none).
A feature belongs to its first `Parent`'s unit. `#header` holds the directives before
the first feature, and `#fasta` holds an embedded FASTA section.

## Schema

```sql
meta(key, value)        -- format=1, name, file_name, created          (copied)
config(key, value)      -- user, head, working, remote: this copy only (never copied)
blobs(hash PK, body)    -- zlib(GFF3 text of one unit)
commits(id PK, parent, parent2, author, time, message, depth)
changes(commit_id, unit, hash)     -- PK(commit_id, unit); delta against the first
                                   --   parent; hash NULL = unit deleted
snapshots(commit_id, unit, hash)   -- the full state every 100 commits (speed only)
refs(name PK, commit_id)           -- branches; shared/<name> = last seen in the shared copy
merge_state(key, value)            -- a merge waiting on conflicts: theirs, branch, warnings
conflicts(unit PK, base, ours, theirs)   -- blob hashes, NULL = absent
```

A commit's state is rebuilt from the nearest snapshot (or the root) by applying
`changes` along first parents. The commit id is the SHA-1 of
`[parent, parent2, author, time, message, sorted changes]`.

## Operations (v1)

* **init**: creates the repository for an annotation and makes the first commit.
* **commit**: splits the working file into units and stores the ones that changed. It
  does nothing when only the `last_curator` / `last_edited` stamps or the line order
  changed.
* **branch / switch**: creates a branch here, or works on another branch. The working
  file is rewritten. Uncommitted work blocks a switch.
* **diff**: compares two commits, or a commit and the working file, per gene: added,
  removed or changed. For a changed gene it lists:
  * transcripts added or removed;
  * exons moved, added or removed;
  * the CDS span and its number of parts;
  * the feature type and strand;
  * attributes.
* **merge**: a three-way merge against the merge base (the deepest common ancestor).
  Fast-forward when possible. Per unit:
  1. Changed on one side only: that side wins (edit, add or delete).
  2. Changed the same way on both sides, ignoring stamps and line order: that version.
  3. Changed differently, but on different transcripts, and the gene's own fields
     (apart from its span) not changed differently: merged transcript by transcript.
     The gene span is recomputed from the transcripts, and the newest stamp is kept.
  4. Otherwise a **conflict**. The working file keeps ours for that gene until it is
     resolved.

  The merge also gives warnings. New genes from the two sides that overlap on the same
  strand may be the same gene curated twice. A feature ID used in two genes is also
  flagged.
* **resolve**: per conflicting gene, keep ours, theirs or base. **finish_merge** makes
  the merge commit with two parents. **abort_merge** goes back to ours.
* **revert**: undoes one commit with a new commit. Genes changed again since then are
  left alone and reported.
* **restore**: brings back a commit's version of everything, or of chosen genes, as a
  new commit.
* **history / log**: the commits of a branch, or the commits that touched one gene.
* **push / fetch / clone / make_shared**: a shared copy is such a SQLite file. Objects are
  copied with SQLite `ATTACH`, and only missing commits and blobs are copied.
  * **push** refuses to overwrite newer work on the same branch: merge it first.
  * **fetch** records each shared branch as `shared/<name>`.
  * **clone** copies the file and clears `config`, then writes the working annotation.

## Rules that keep data safe

* Objects are never changed or deleted. Every step that writes the working file is
  either a commit or can be redone from one.
* Every multi-row write runs in one transaction. The working file is written to a
  `.tmp` file and then renamed.
* The journal mode is `DELETE`, not WAL, because WAL does not work on network drives.

## Not in v1

* Concurrent writers on one shared file, beyond SQLite locking.
* Real-time collaboration.
* A server.
* Several annotation files in one repository.
* Merging inside a transcript (exon by exon).

## Team curation (v2)

* **Piece-by-piece merge.** A gene both sides changed is merged by its pieces: the
  gene's own fields, each transcript, and inside a transcript its fields (name,
  status), each exon edge and each CDS edge. A piece only one side changed is taken
  from that side. The result must be a sound gene (parts in order, not overlapping, the
  CDS inside exons, one strand); spans are recomputed.
* **Two versions, never a stop.** `merge(branch, prefer=...)` does not stop at a
  conflict: the version `prefer` picks is shown (it is the gene's unit) and the other
  is kept in a unit `#two/<gene>` (whose is shown, whose is kept, the base hash, who
  asked a manager, then the kept lines). `two_versions()`, `settle(unit, "shown" |
  "kept")`, `ask_manager(unit, who)`. `merge.default_prefer(owner)`: the block
  holder's version, else the one that still has the gene, else the later one; the
  same answer on every computer, so two curators who merge each other at the same
  time end with identical states.
* **Approval.** A manager's word on a gene is a unit `#ok/<gene>`: state
  (`confirmed` / `returned`), by, at, note, and the sum of the gene version it is
  about. A later change of the gene makes it not current. `reviews()`,
  `review(units, state, by, note)`, `confirmed_state()` (confirmed genes as
  confirmed, all others as in the first commit).
* `#two/` and `#ok/` units are never written to the GFF3 file; `read_working` carries
  them over from the head commit.
* **Team folder** (`team_files.py`): next to the shared copy, `<shared>.team/` holds
  `team.json` (members and roles, `block_genes`) and one `people/<name>.json` per
  curator (their computers, the blocks they hold). Each file has one writer and is
  replaced in one step. Blocks are `block_genes` consecutive genes of the first
  commit; the earliest claim of a block holds it.
