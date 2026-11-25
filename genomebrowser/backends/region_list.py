"""A list of regions from a file: BED lines, or ``name:start-end`` lines.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

import re
from pathlib import Path

_LOCUS = re.compile(r"^\s*(\S+?):\s*([\d,]+)\s*(?:-|\.\.)\s*([\d,]+)(?:\s+(.*))?$")
_UNSAFE = re.compile(r"[^A-Za-z0-9_.\-]+")


def read_regions(path: Path) -> tuple[list[tuple[str, int, int, str]], list[str]]:
    """(regions, problems). A region is (sequence, start, end, name), 0-based, end
    not included. BED lines are tab or blank separated (chrom, start, end, name…);
    a line like ``chr1:1,001-2,000 my gene`` is read as written (1-based, both ends
    included). Lines that are neither are listed in ``problems``."""
    regions: list[tuple[str, int, int, str]] = []
    problems: list[str] = []
    for k, raw in enumerate(Path(path).read_text(encoding="utf-8", errors="replace")
                            .splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith(("#", "track", "browser")):
            continue
        m = _LOCUS.match(line)
        if m and "\t" not in line:
            a = int(m.group(2).replace(",", "")) - 1
            b = int(m.group(3).replace(",", ""))
            name = (m.group(4) or "").strip()
            chrom = m.group(1)
        else:
            f = line.split("\t") if "\t" in line else line.split()
            try:
                chrom, a, b = f[0], int(f[1]), int(f[2])
            except (IndexError, ValueError):
                problems.append(f"line {k}: {raw[:60]}")
                continue
            name = f[3].strip() if len(f) > 3 else ""
        if b <= a or a < 0:
            problems.append(f"line {k}: the end is not after the start")
            continue
        regions.append((chrom, a, b, name))
    return regions, problems


def file_stem(chrom: str, start: int, end: int, name: str = "") -> str:
    """A file name (no extension) for a region's figure, safe on every system."""
    base = f"{chrom}_{start + 1}-{end}"
    if name:
        base = f"{name}_{base}"
    return _UNSAFE.sub("_", base).strip("_")[:150] or "region"
