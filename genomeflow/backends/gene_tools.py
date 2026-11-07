"""BLAT, used while curating gene models.

It works on a stretch of the reference and gives back coordinates on it. It is found
on the PATH. Nothing here uses Qt.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

from genomeflow.backends import gene_models as gm

TOOL_TIMEOUT = 600      # seconds


class ToolError(RuntimeError):
    """A tool that is missing or failed; the message is shown to the user."""


def find_tool(name: str) -> str | None:
    return shutil.which(name)


def _run(cmd: list[str], *, stdout=None) -> str:
    try:
        done = subprocess.run(cmd, stdout=stdout or subprocess.PIPE, stderr=subprocess.PIPE,
                              text=True, timeout=TOOL_TIMEOUT)
    except FileNotFoundError as exc:
        raise ToolError(f"{cmd[0]} was not found. Install it and put it on the PATH.") from exc
    except subprocess.TimeoutExpired as exc:
        raise ToolError(f"{Path(cmd[0]).name} took longer than {TOOL_TIMEOUT} s.") from exc
    if done.returncode:
        tail = (done.stderr or "").strip().splitlines()[-3:]
        raise ToolError(f"{Path(cmd[0]).name} failed:\n" + "\n".join(tail))
    return done.stdout or ""


def _fasta(path: Path, name: str, seq: str) -> None:
    body = "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60))
    path.write_text(f">{name}\n{body}\n", encoding="utf-8")


def parse_psl(text: str) -> list[tuple[int, str, list[tuple[int, int]]]]:
    """(matches, strand, exons) of each BLAT hit, the best first. Gaps too short to be
    introns are closed."""
    hits = []
    for ln in text.splitlines():
        c = ln.split("\t")
        if len(c) < 21 or not c[0].isdigit():
            continue
        sizes = [int(x) for x in c[18].strip(",").split(",")]
        starts = [int(x) for x in c[20].strip(",").split(",")]
        exons: list[list[int]] = []
        for s, n in zip(starts, sizes):
            if exons and s - exons[-1][1] < gm.gt.MIN_INTRON:
                exons[-1][1] = s + n
            else:
                exons.append([s, s + n])
        hits.append((int(c[0]), c[8][-1], [(s, e) for s, e in exons]))
    return sorted(hits, key=lambda h: -h[0])


def run_blat(query: str, target: str, offset: int,
             exe: str = "blat") -> tuple[str, list[tuple[int, int]]]:
    """The best spliced hit of ``query`` on ``target`` (the reference from ``offset``):
    (strand, exons on the reference)."""
    query = "".join(ln.strip() for ln in query.splitlines() if not ln.startswith(">"))
    if not query:
        raise ToolError("Paste a sequence first.")
    with tempfile.TemporaryDirectory() as tmp:
        t, q, out = Path(tmp) / "t.fa", Path(tmp) / "q.fa", Path(tmp) / "out.psl"
        _fasta(t, "target", target)
        _fasta(q, "query", query)
        _run([exe, str(t), str(q), str(out), "-noHead"])
        hits = parse_psl(out.read_text(encoding="utf-8"))
    if not hits:
        raise ToolError("BLAT found no match in this region.")
    _n, strand, exons = hits[0]
    return strand, [(s + offset, e + offset) for s, e in exons]
