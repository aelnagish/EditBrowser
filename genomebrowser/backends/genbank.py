"""GenBank flat files (.gb, .gbk, .gbff, .genbank; gzipped too).

One GenBank file holds sequences and their annotation. Opened as a genome, its
sequences are written once to a FASTA beside it (``genome_fasta``; reused while the
GenBank file is unchanged) and its features are shown as a track. Added as a track
to a genome that is already open, it gives the annotation only.

Features become GFF3-style features, so they fold into gene models like a GFF
track and the Curate tools can start a GFF3 working copy from them
(``write_gff3_copy``):

- ``gene`` → gene (ID from /locus_tag, else /gene);
- ``mRNA`` and other RNAs → transcript under that gene, its exons from the join();
- ``CDS`` → CDS parts of the matching mRNA; with no mRNA (bacteria, many fungal
  submissions) an mRNA is made with the CDS parts as its exons;
- any other feature (repeat_region, mobile_element, misc_feature…) → one feature.
``source`` features are left out. Qualifiers become attributes (not /translation).

Sequence names: VERSION (accession.version) when given, else the LOCUS name, as
NCBI names the same sequences in its FASTA files.
"""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass, field
from pathlib import Path

from genomebrowser.backends.gff_features import GffFeature

GENBANK_SUFFIXES = (".gb", ".gbk", ".gbff", ".genbank", ".gb.gz", ".gbk.gz",
                    ".gbff.gz", ".genbank.gz")

RNA_TYPES = ("mrna", "ncrna", "trna", "rrna", "misc_rna", "precursor_rna", "lncrna",
             "lnc_rna", "tmrna", "snrna", "snorna", "transcript", "prim_transcript")
_SKIP_QUALIFIERS = {"translation"}


def is_genbank(path: Path) -> bool:
    return Path(path).name.lower().endswith(GENBANK_SUFFIXES)


def looks_like_genbank(path: Path) -> bool:
    """A GenBank file by its first line (LOCUS)."""
    try:
        opener = gzip.open if Path(path).name.lower().endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.strip():
                    return line.startswith("LOCUS")
    except (OSError, EOFError):
        return False
    return False


@dataclass
class GbFeature:
    key: str
    location: str
    qualifiers: dict = field(default_factory=dict)


@dataclass
class GbRecord:
    name: str
    length: int = 0
    definition: str = ""
    features: list = field(default_factory=list)
    sequence: str = ""


# --------------------------------------------------------------------------- reading


def _open(path: Path):
    if Path(path).name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def iter_records(path: Path, *, sequence: bool = True, progress=None, cancel=None):
    """GbRecord per LOCUS of the file. ``sequence=False`` skips the bases."""
    total = max(1, Path(path).stat().st_size)
    with _open(path) as fh:
        rec: GbRecord | None = None
        section = ""
        feat: GbFeature | None = None
        qual: str | None = None
        seq_parts: list[str] = []
        version = ""
        n = 0
        for line in fh:
            n += 1
            if n % 20000 == 0:
                if cancel is not None and cancel():
                    raise RuntimeError("Cancelled.")
                if progress is not None:
                    try:
                        progress(min(total, fh.buffer.tell() if hasattr(fh, "buffer")
                                     else 0), total)
                    except (OSError, ValueError, AttributeError):
                        pass
            if line.startswith("LOCUS"):
                words = line.split()
                rec = GbRecord(words[1] if len(words) > 1 else f"seq{n}")
                if len(words) > 2 and words[2].isdigit():
                    rec.length = int(words[2])
                section, feat, qual, seq_parts, version = "", None, None, [], ""
                continue
            if rec is None:
                continue
            if line.startswith("//"):
                if version:
                    rec.name = version
                if sequence:
                    rec.sequence = "".join(seq_parts)
                    if not rec.length:
                        rec.length = len(rec.sequence)
                yield rec
                rec = None
                continue
            if line[:1].strip():                       # a new top-level keyword
                key = line[:12].strip()
                section = key
                if key == "VERSION":
                    words = line[12:].split()
                    version = words[0] if words else ""
                elif key == "DEFINITION":
                    rec.definition = line[12:].strip()
                continue
            if section == "DEFINITION" and line.startswith("            "):
                rec.definition += " " + line.strip()
                continue
            if section == "FEATURES":
                key = line[5:21].strip()
                body = line[21:].rstrip("\n")
                if key and line[:5] == "     ":
                    feat = GbFeature(key, body.strip())
                    rec.features.append(feat)
                    qual = None
                    continue
                if feat is None:
                    continue
                text = body.strip()
                if text.startswith("/"):
                    name, eq, value = text[1:].partition("=")
                    qual = name
                    if name in _SKIP_QUALIFIERS:
                        continue
                    feat.qualifiers.setdefault(name, []).append(value.strip() if eq else "")
                elif qual is None:
                    feat.location += text              # a location over several lines
                elif qual not in _SKIP_QUALIFIERS and feat.qualifiers.get(qual):
                    vals = feat.qualifiers[qual]
                    vals[-1] = vals[-1] + " " + text
                continue
            if section == "ORIGIN" and sequence:
                seq_parts.append("".join(ch for ch in line if ch.isalpha()))


def _clean(values) -> str:
    """Qualifier values (quotes taken off), several joined by commas."""
    if not values:
        return ""
    if isinstance(values, str):
        values = [values]
    out = []
    for p in values:
        p = p.strip()
        if len(p) >= 2 and p[0] == '"' and p[-1] == '"':
            p = p[1:-1]
        elif p.startswith('"'):
            p = p[1:]
        out.append(p.replace('""', '"'))
    return ",".join(out)


# --------------------------------------------------------------------------- locations

_RANGE = re.compile(r"^<?(\d+)(?:\.\.>?(\d+)|\^(\d+))?$")


def parse_location(text: str) -> tuple[list[tuple[int, int]], str]:
    """(parts as 0-based [start, end) in transcription order, strand) of a GenBank
    location. Parts on other records (ACC:1..10) are left out."""
    text = re.sub(r"\s+", "", text)

    def walk(t: str, rev: bool) -> list[tuple[int, int, bool]]:
        if t.startswith("complement(") and t.endswith(")"):
            return [(s, e, not r) for s, e, r in reversed(walk(t[11:-1], rev))]
        for word in ("join(", "order("):
            if t.startswith(word) and t.endswith(")"):
                out = []
                for piece in _split_top(t[len(word):-1]):
                    out += walk(piece, rev)
                return out
        if ":" in t:
            return []
        m = _RANGE.match(t)
        if not m:
            return []
        a = int(m.group(1))
        b = int(m.group(2)) if m.group(2) else a
        if m.group(3):                                  # 12^13: between two bases
            b = a
        return [(min(a, b) - 1, max(a, b), rev)]

    parts = walk(text, False)
    if not parts:
        return [], "."
    strands = {r for _s, _e, r in parts}
    strand = "-" if strands == {True} else "+" if strands == {False} else "."
    return [(s, e) for s, e, _r in parts], strand


def _split_top(t: str) -> list[str]:
    out, depth, cur = [], 0, []
    for ch in t:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            out.append("".join(cur))
            cur = []
        else:
            cur.append(ch)
    if cur:
        out.append("".join(cur))
    return out


# --------------------------------------------------------------------------- features


def _attrs(f: GbFeature) -> dict:
    out = {}
    for k, v in f.qualifiers.items():
        if k in _SKIP_QUALIFIERS:
            continue
        out[k] = _clean(v) if any(v) else "true"
    return out


def _gene_key(f: GbFeature) -> str:
    q = f.qualifiers
    return _clean(q.get("locus_tag")) or _clean(q.get("gene")) or ""


def _inside(parts, exons) -> bool:
    return all(any(es <= s and e <= ee for es, ee in exons) for s, e in parts)


def record_features(rec: GbRecord, seen: dict | None = None) -> list[GffFeature]:
    """GFF3-style features (genes, transcripts, exons, CDS, others) of one record."""
    seen = {} if seen is None else seen
    seqid = rec.name
    genes: dict[str, dict] = {}
    others: list[GffFeature] = []
    order: list[str] = []

    def uid(base: str) -> str:
        k = seen.get(base, 0) + 1
        seen[base] = k
        return base if k == 1 else f"{base}_{k}"

    def gene_for(key: str, parts, strand, attrs, real: bool) -> dict:
        g = genes.get(key) if key else None
        if g is None:
            k = key or f"gene_{len(genes) + 1}"
            g = {"id": uid(k), "start": min(s for s, _e in parts),
                 "end": max(e for _s, e in parts), "strand": strand, "attrs": {},
                 "rnas": [], "cds": [], "real": real}
            if key:
                genes[key] = g
            else:
                genes[g["id"]] = g
            order.append(key or g["id"])
        if real:
            g["attrs"] = attrs
            g["real"] = True
        g["start"] = min(g["start"], min(s for s, _e in parts))
        g["end"] = max(g["end"], max(e for _s, e in parts))
        if g["strand"] not in "+-":
            g["strand"] = strand
        return g

    for f in rec.features:
        low = f.key.lower()
        if low == "source":
            continue
        parts, strand = parse_location(f.location)
        if not parts:
            continue
        attrs = _attrs(f)
        if low == "gene":
            gene_for(_gene_key(f), parts, strand, attrs, True)
        elif low in RNA_TYPES:
            g = gene_for(_gene_key(f), parts, strand, {}, False)
            g["rnas"].append((f.key, parts, strand, attrs))
        elif low == "cds":
            g = gene_for(_gene_key(f), parts, strand, {}, False)
            g["cds"].append((parts, strand, attrs))
        elif low in ("exon", "intron", "5'utr", "3'utr", "polya_site", "misc_difference"):
            continue
        else:
            name = (attrs.get("label") or attrs.get("standard_name")
                    or attrs.get("mobile_element_type") or attrs.get("rpt_family")
                    or attrs.get("gene") or attrs.get("locus_tag") or "")
            if name:
                attrs["Name"] = name
            others.append(GffFeature(seqid, "GenBank", f.key, min(s for s, _e in parts) + 1,
                                     max(e for _s, e in parts), strand, ".", ".", attrs))

    out: list[GffFeature] = []
    for key in order:
        g = genes[key]
        ga = dict(g["attrs"])
        gname = ga.get("gene") or ga.get("locus_tag") or key or g["id"]
        if not g["attrs"]:
            # no gene line: name it from its first RNA / CDS
            src = (g["rnas"][0][3] if g["rnas"] else g["cds"][0][2]) if (
                g["rnas"] or g["cds"]) else {}
            for k in ("gene", "locus_tag"):
                if src.get(k):
                    ga[k] = src[k]
            gname = ga.get("gene") or ga.get("locus_tag") or gname
        ga["ID"], ga["Name"] = g["id"], gname
        ga.setdefault("gbkey", "Gene")
        strand = g["strand"] if g["strand"] in "+-" else "."
        tx: list[dict] = []
        for k, (ftype, parts, st, a) in enumerate(g["rnas"], 1):
            tid = uid(a.get("transcript_id") or f"{g['id']}.t{k}")
            tx.append({"id": tid, "type": "mRNA" if ftype.lower() == "mrna" else ftype,
                       "parts": parts, "strand": st, "attrs": a, "cds": None})
        for parts, st, a in g["cds"]:
            host = next((t for t in tx if t["cds"] is None and t["type"] == "mRNA"
                         and _inside(parts, t["parts"])), None)
            if host is None:
                tid = uid(a.get("protein_id", "").split(".")[0] + "-mRNA"
                          if a.get("protein_id") else f"{g['id']}.t{len(tx) + 1}")
                host = {"id": tid, "type": "mRNA", "parts": parts, "strand": st,
                        "attrs": {}, "cds": None}
                tx.append(host)
            host["cds"] = (parts, a)
        if not tx and not g["real"]:
            continue
        gs = min([g["start"]] + [min(s for s, _e in t["parts"]) for t in tx])
        ge = max([g["end"]] + [max(e for _s, e in t["parts"]) for t in tx])
        out.append(GffFeature(seqid, "GenBank", "gene", gs + 1, ge, strand, ".", ".", ga))
        for t in tx:
            ta = {k: v for k, v in t["attrs"].items() if k not in ("gene", "locus_tag")}
            if t["cds"] is not None:
                for k in ("product", "protein_id", "note"):
                    if k in t["cds"][1] and k not in ta:
                        ta[k] = t["cds"][1][k]
            ta["ID"], ta["Parent"] = t["id"], g["id"]
            ta.setdefault("Name", t["id"])
            ps = t["parts"]
            out.append(GffFeature(seqid, "GenBank", t["type"], min(s for s, _e in ps) + 1,
                                  max(e for _s, e in ps), t["strand"], ".", ".", ta))
            for s, e in sorted(ps):
                out.append(GffFeature(seqid, "GenBank", "exon", s + 1, e, t["strand"], ".",
                                      ".", {"Parent": t["id"]}))
            if t["cds"] is not None:
                from genomebrowser.backends.feature_rows import cds_phases

                cparts, ca = t["cds"]
                try:
                    first = int(ca.get("codon_start", "1")) - 1
                except ValueError:
                    first = 0
                srt = sorted(cparts)
                for (s, e), ph in zip(srt, cds_phases(srt, t["strand"], first)):
                    out.append(GffFeature(seqid, "GenBank", "CDS", s + 1, e, t["strand"],
                                          ".", str(ph), {"Parent": t["id"]}))
    out += others
    return out


def parse_genbank(path: Path, progress=None, cancel=None) -> list[GffFeature]:
    """Every feature of the file (no sequences kept)."""
    seen: dict = {}
    out: list[GffFeature] = []
    for rec in iter_records(path, sequence=False, progress=progress, cancel=cancel):
        out += record_features(rec, seen)
    return out


def sequence_lengths(path: Path) -> dict[str, int]:
    return {r.name: r.length for r in iter_records(path, sequence=False)}


# --------------------------------------------------------------------------- copies


def fasta_copy_path(path: Path) -> Path:
    """genome.gbk → genome.gbk.fa (beside it)."""
    path = Path(path)
    name = path.name[:-3] if path.name.lower().endswith(".gz") else path.name
    return path.with_name(name + ".fa")


def _current(src: Path, dst: Path) -> bool:
    try:
        return dst.is_file() and dst.stat().st_mtime >= src.stat().st_mtime \
            and dst.stat().st_size > 0
    except OSError:
        return False


def genome_fasta(path: Path, progress=None, cancel=None) -> Path:
    """The FASTA of the GenBank file's sequences (written once beside it, or in the
    app's cache folder when that folder cannot be written)."""
    path = Path(path)
    dst = fasta_copy_path(path)
    if _current(path, dst):
        return dst
    try:
        return _write_fasta(path, dst, progress, cancel)
    except PermissionError:
        from genomebrowser.backends import parse_cache

        alt = parse_cache.cache_dir() / dst.name
        if _current(path, alt):
            return alt
        return _write_fasta(path, alt, progress, cancel)


def _write_fasta(path: Path, dst: Path, progress, cancel) -> Path:
    tmp = dst.with_name(dst.name + ".part")
    n = 0
    try:
        with open(tmp, "w", encoding="ascii", errors="replace") as out:
            for rec in iter_records(path, sequence=True, progress=progress, cancel=cancel):
                if not rec.sequence:
                    continue
                n += 1
                desc = f" {rec.definition}" if rec.definition else ""
                out.write(f">{rec.name}{desc}\n")
                s = rec.sequence
                for i in range(0, len(s), 60):
                    out.write(s[i:i + 60] + "\n")
    except BaseException:
        try:
            tmp.unlink()
        except OSError:
            pass
        raise
    if not n:
        try:
            tmp.unlink()
        except OSError:
            pass
        from genomebrowser.backends.genome_tracks import TrackError

        raise TrackError(f"{path.name} has no sequence (no ORIGIN section), so it cannot "
                         "be opened as a genome. Open a genome first and add it as a track.")
    tmp.replace(dst)
    return dst


def write_gff3_copy(path: Path, dst: Path) -> Path:
    from genomebrowser.backends.feature_rows import write_gff3

    seen: dict = {}
    feats: list = []
    lengths: dict[str, int] = {}
    for rec in iter_records(path, sequence=False):
        lengths[rec.name] = rec.length
        feats += record_features(rec, seen)
    return write_gff3(feats, dst, lengths=lengths,
                      header=[f"made by GenomeBrowser from {Path(path).name}"])


def has_gene_models(path: Path) -> bool:
    try:
        for rec in iter_records(path, sequence=False):
            if any(f.key.lower() in ("cds", "mrna") for f in rec.features):
                return True
    except (OSError, EOFError, RuntimeError):
        return False
    return False
