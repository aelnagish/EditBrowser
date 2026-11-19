"""genome_vcs: version control made for genome annotations.

A git-like engine whose unit is the gene, not the line: immutable commits (annotation
snapshots), branches, feature-level diffs, a semantic three-way merge (gene, then
transcript), per-gene conflict resolution, history and revert, kept in one SQLite file.
It knows nothing about Qt or GenomeBrowser, so other programs (RepeatViewer) can use it.
See SPEC.md.
"""

from genome_vcs.repository import (Conflict, MergeResult, Repository, Review, TwoVersions,
                                   VCSError)
from genome_vcs.diff import Change

__all__ = ["Repository", "VCSError", "MergeResult", "Conflict", "Change", "TwoVersions", "Review"]
