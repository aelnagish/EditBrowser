"""Curating annotations that are not gene models: repeats, satellites, transposable
elements, any GFF of plain features.

The gene editor, its history and the team work are built on genes that hold
transcripts that hold exons. A plain feature has none of these, so the editor
refused the file ("No gene models found"). Here the working copy of such a file is
written in the shape the editor reads, without changing what the features say:

    chr1  src  gene        101  900  .  +  .  ID=LTR_1.gene
    chr1  src  LTR         101  900  .  +  .  ID=LTR_1;Parent=LTR_1.gene;Name=Gypsy-7
    chr1  src  exon        101  900  .  +  .  Parent=LTR_1

The feature keeps its type, score, strand and attributes on the middle line; moving
its ends in the editor moves all three. ``unwrap_features`` gives back a file of
plain features (one line each, with the IDs they were given).

The original file is never changed. No Qt here. Developer: Abdullah Yusuf
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

MARK = "##editbrowser-plain-features 1"
OLD_MARKS = ("##genomebrowser-plain-features 1",)   # written before the rename
GENE_SUFFIX = ".gene"
_STRUCTURE = {"exon", "cds", "five_prime_utr", "three_prime_utr", "utr", "intron",
              "start_codon", "stop_codon"}
_SAFE_ID = re.compile(r"[^A-Za-z0-9_.:\-|]+")


def _open(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def _escape(value: str) -> str:
    return "".join(f"%{ord(c):02X}" if c in "%;=&,\t\n\r" else c for c in str(value))


def gff3_attributes(raw: str) -> tuple[list[tuple[str, str]], bool]:
    """Column 9 as (key, value) pairs, and whether it was GFF3 already.

    A GFF2 column (RepeatMasker's ``Target "Motif:AluY" 1 300``) is kept whole in
    ``Note`` and its motif becomes ``Name``."""
    raw = raw.strip()
    if "=" in raw:
        pairs = []
        for part in raw.split(";"):
            key, sep, value = part.strip().partition("=")
            if sep and key.strip():
                pairs.append((key.strip(), value.strip()))
        return pairs, True
    pairs = []
    m = re.search(r'Motif:([^"\s;]+)', raw) or re.search(r'"([^"]+)"', raw)
    if m:
        pairs.append(("Name", _escape(m.group(1))))
    if raw and raw != ".":
        pairs.append(("Note", _escape(raw)))
    return pairs, False


def wrap_features(source: Path, target: Path) -> int:
    """Write ``target``: every feature of ``source`` as a one-part model the gene
    editor can open. Returns how many features were written (0: none found, and no
    file is written). Features that already belong to a parent, and exons / CDS,
    are left out with their parents: this is for files of plain features."""
    out: list[str] = ["##gff-version 3", MARK]
    used: set[str] = set()
    serial: dict[str, int] = {}
    n = 0
    with _open(Path(source)) as fh:
        for line in fh:
            if not line.strip():
                continue
            if line.startswith("#"):
                if line.startswith("##sequence-region"):
                    out.append(line.rstrip("\n"))
                if line.startswith("##FASTA"):
                    break
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 8:
                continue
            c += ["."] * (9 - len(c))
            kind = c[2]
            if kind.lower() in _STRUCTURE:
                continue
            try:
                start, end = int(c[3]), int(c[4])
            except ValueError:
                continue
            if end < start:
                start, end = end, start
            pairs, _gff3 = gff3_attributes(c[8])
            if any(k == "Parent" for k, _v in pairs):
                continue
            ident = next((v for k, v in pairs if k == "ID"), "")
            ident = _SAFE_ID.sub("_", ident)
            if not ident or ident in used or (ident + GENE_SUFFIX) in used:
                stem = _SAFE_ID.sub("_", kind) or "feature"
                while True:
                    serial[stem] = serial.get(stem, 0) + 1
                    ident = f"{stem}_{serial[stem]}"
                    if ident not in used:
                        break
            used.add(ident)
            rest = [f"{k}={v}" for k, v in pairs if k != "ID"]
            strand = c[6] if c[6] in "+-." and len(c[6]) == 1 else "."
            span = f"{start}\t{end}"
            out.append(f"{c[0]}\t{c[1]}\tgene\t{span}\t.\t{strand}\t.\tID={ident}{GENE_SUFFIX}")
            out.append(f"{c[0]}\t{c[1]}\t{kind}\t{span}\t{c[5]}\t{strand}\t.\t"
                       + ";".join([f"ID={ident}", f"Parent={ident}{GENE_SUFFIX}"] + rest))
            out.append(f"{c[0]}\t{c[1]}\texon\t{span}\t.\t{strand}\t.\tParent={ident}")
            n += 1
    if n:
        Path(target).write_text("\n".join(out) + "\n", encoding="utf-8")
    return n


def is_wrapped(path: Path, lines: int = 50) -> bool:
    """True for a working copy made by ``wrap_features``."""
    try:
        with _open(Path(path)) as fh:
            for k, line in enumerate(fh):
                if line.startswith((MARK, *OLD_MARKS)):
                    return True
                if k >= lines or not line.startswith("#"):
                    return False
    except OSError:
        pass
    return False


def unwrap_features(source: Path, target: Path) -> int:
    """Plain features again: one line per feature (its type, ends, score, strand
    and attributes as curated), without the gene and exon lines around it. Returns
    how many were written."""
    out = ["##gff-version 3"]
    n = 0
    with _open(Path(source)) as fh:
        for line in fh:
            if not line.strip():
                continue
            if line.startswith("#"):
                if line.startswith("##sequence-region"):
                    out.append(line.rstrip("\n"))
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9:
                continue
            low = c[2].lower()
            if low in _STRUCTURE:
                continue
            pairs, _g = gff3_attributes(c[8])
            ident = next((v for k, v in pairs if k == "ID"), "")
            if low == "gene" and ident.endswith(GENE_SUFFIX):
                continue
            keep = [f"{k}={v}" for k, v in pairs
                    if not (k == "Parent" and v.endswith(GENE_SUFFIX))]
            out.append("\t".join(c[:8] + [";".join(keep) or "."]))
            n += 1
    Path(target).write_text("\n".join(out) + "\n", encoding="utf-8")
    return n
