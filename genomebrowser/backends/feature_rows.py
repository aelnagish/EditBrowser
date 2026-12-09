"""Rows of BED-like and GFF-like files turned into ``GffFeature`` objects, and
features written back as GFF3 text.

Shared by the readers that do not parse a whole text file at once (tabix-indexed
GFF3 / BED, bigBed / bigGenePred, GenBank), so their features fold into gene models
exactly like a GFF track's (``genome_tracks.fold_gene_models``), and so the Curate
tools can start a GFF3 working copy from them (``write_gff3``).

BED12 rows (blocks, thick part) become a transcript with exons and CDS parts; a
bigGenePred row also gets its gene (``name2``) as parent.
"""

from __future__ import annotations

import re
from pathlib import Path

from genomebrowser.backends.gff_features import GffFeature, _parse_attributes


def gff_line_feature(line: str) -> GffFeature | None:
    """One GFF3 / GTF line, or None for a comment or broken line."""
    line = line.rstrip("\r\n")
    if not line or line.startswith("#"):
        return None
    cols = line.split("\t")
    if len(cols) < 9:
        return None
    try:
        start, end = int(cols[3]), int(cols[4])
    except ValueError:
        return None
    return GffFeature(seqid=cols[0], source=cols[1], feature_type=cols[2], start=start,
                      end=end, strand=cols[6], score=cols[5], phase=cols[7],
                      attributes=_parse_attributes(cols[8]))


def _ints(text: str, n: int) -> list[int]:
    return [int(x) for x in text.strip().strip(",").split(",") if x.strip()][:n]


def bed_blocks(cols: list[str]) -> list[tuple[int, int]] | None:
    """Exons (0-based, end exclusive) of a BED12 row, or None when it has none."""
    if len(cols) < 12:
        return None
    try:
        start = int(cols[1])
        n = int(cols[9])
        sizes, offs = _ints(cols[10], n), _ints(cols[11], n)
    except ValueError:
        return None
    if n <= 0 or len(sizes) != n or len(offs) != n:
        return None
    return sorted((start + o, start + o + s) for s, o in zip(sizes, offs) if s > 0)


def _unique(name: str, seen: dict) -> str:
    k = seen.get(name, 0) + 1
    seen[name] = k
    return name if k == 1 else f"{name}_{k}"


def cds_phases(parts: list[tuple[int, int]], strand: str, first: int = 0) -> list[int]:
    """GFF3 phase of each CDS part (in the order given, by position)."""
    order = sorted(range(len(parts)), key=lambda i: parts[i][0],
                   reverse=(strand == "-"))
    out = [0] * len(parts)
    done = (3 - first) % 3
    for i in order:
        out[i] = (3 - done % 3) % 3
        s, e = parts[i]
        done += e - s
    return out


def bed_row_features(cols: list[str], seen: dict, *, source: str = "bed",
                     parent: str | None = None, extra: dict | None = None
                     ) -> list[GffFeature]:
    """GffFeatures of one BED row (BED3 to BED12+). A BED12 row (with blocks) is a
    transcript (mRNA when its thick part gives a CDS) with exon and CDS children;
    any other row is one interval, as a plain BED has always been read."""
    if len(cols) < 3:
        return []
    try:
        start0, end0 = int(cols[1]), int(cols[2])
    except ValueError:
        return []
    if end0 <= start0:
        return []
    chrom = cols[0]
    name = cols[3].strip() if len(cols) > 3 else ""
    score = cols[4].strip() if len(cols) > 4 and cols[4].strip() else "."
    strand = cols[5].strip() if len(cols) > 5 else "."
    if strand not in ("+", "-"):
        strand = "."
    thick = None
    if len(cols) > 7:
        try:
            ts, te = int(cols[6]), int(cols[7])
            if te > ts and (ts, te) != (start0, start0):
                thick = (max(ts, start0), min(te, end0))
        except ValueError:
            thick = None
    blocks = bed_blocks(cols)
    attrs = dict(extra or {})
    if name and name != ".":
        attrs.setdefault("Name", name)
    if blocks is None:                 # BED3 to BED9: one interval, as always
        if not name or name == ".":
            attrs.setdefault("Name", "")   # unnamed: no "gene" under it (qian 2026-12-09)
        return [GffFeature(chrom, source, "gene", start0 + 1, end0, strand, score, ".",
                           attrs)]
    uid = _unique(name if name and name != "." else f"{chrom}:{start0 + 1}", seen)
    attrs["ID"] = uid
    if parent:
        attrs["Parent"] = parent
    cds = []
    if thick is not None and thick[1] > thick[0]:
        cds = [(max(s, thick[0]), min(e, thick[1])) for s, e in blocks
               if min(e, thick[1]) > max(s, thick[0])]
    out = [GffFeature(chrom, source, "mRNA" if cds else "transcript", start0 + 1, end0,
                      strand, score, ".", attrs)]
    for s, e in blocks:
        out.append(GffFeature(chrom, source, "exon", s + 1, e, strand, ".", ".",
                              {"Parent": uid}))
    for (s, e), ph in zip(cds, cds_phases(cds, strand)):
        out.append(GffFeature(chrom, source, "CDS", s + 1, e, strand, ".", str(ph),
                              {"Parent": uid}))
    return out


# --------------------------------------------------------------------------- GFF3 out

_ESC = re.compile(r"[;=,&\t\n\r%]")


def _esc(value) -> str:
    return _ESC.sub(lambda m: "%{:02X}".format(ord(m.group(0))), str(value))


def _attr_text(attrs: dict) -> str:
    keys = [k for k in ("ID", "Name", "Parent") if k in attrs]
    keys += [k for k in attrs if k not in ("ID", "Name", "Parent")
             and not str(k).startswith("_")]
    parts = []
    for k in keys:
        v = attrs[k]
        if v is None or v == "":
            continue
        if k == "Parent":
            parts.append(f"Parent={','.join(_esc(x) for x in str(v).split(','))}")
        else:
            parts.append(f"{_esc(k)}={_esc(v)}")
    return ";".join(parts) or "."


def gff3_line(f: GffFeature) -> str:
    return "\t".join([f.seqid, f.source or ".", f.feature_type, str(f.start), str(f.end),
                      f.score or ".", f.strand if f.strand in "+-" else ".",
                      f.phase if f.phase in ("0", "1", "2") else ".",
                      _attr_text(f.attributes or {})]) + "\n"


def write_gff3(features, dst: Path, *, header: list[str] | None = None,
               lengths: dict[str, int] | None = None) -> Path:
    """Features as a GFF3 file (written under a temporary name, then renamed).
    Parents come before their children (as given), sequences in the order seen."""
    dst = Path(dst)
    tmp = dst.with_name(dst.name + ".part")
    with open(tmp, "w", encoding="utf-8") as out:
        out.write("##gff-version 3\n")
        for name, n in (lengths or {}).items():
            out.write(f"##sequence-region {name} 1 {n}\n")
        for h in header or []:
            out.write(f"# {h}\n")
        for f in features:
            out.write(gff3_line(f))
    tmp.replace(dst)
    return dst
