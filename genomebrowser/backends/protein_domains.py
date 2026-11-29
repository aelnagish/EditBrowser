"""Protein domains from InterProScan, on the gene models.

InterProScan's TSV gives, per protein, the domains it found in amino-acid positions
(and the MD5 of the protein it was given). Matched with the edit track's transcripts
(same ID, same protein), it becomes a GFF3 of the domains on the genome (through
each transcript's CDS), written beside the TSV (``<tsv>.domains.gff3``) and opened as
an ordinary track, so the domains show over the exons.

That file also keeps, per transcript, a note of its domains (``##domains`` lines:
accession, name, amino acids, the first amino acids and a short hash of the domain's
sequence). While the track is open, the checks tell after any edit whether each
domain is still in the protein, wherever it moved ("Protein domain Protein kinase
(PF00069) lost or changed"). Nothing is written into the gene models.

The proteins InterProScan reads come from Curation › Export proteins…: one FASTA record
per transcript with a CDS, named by transcript ID.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path

ANCHOR = 6             # first amino acids kept to find the domain again
# analyses shown when Pfam is absent from the file; the rest are left out (coils,
# disorder, families covering the whole protein)
FALLBACK_ANALYSES = ("SMART", "CDD", "ProSiteProfiles", "SUPERFAMILY", "Gene3D")
SIGNAL = "SignalPeptide"     # acc kept for a signal peptide (SignalP, Phobius)
SIGNAL_NAME = "Signal peptide"
SIGNAL_START = 5             # a signal peptide must still start this near the N end


def _is_signal(analysis: str, acc: str) -> bool:
    """A signal peptide row: SignalP (any flavour) or Phobius' SIGNAL_PEPTIDE."""
    return analysis.startswith("SignalP") or (analysis == "Phobius"
                                              and acc == "SIGNAL_PEPTIDE")


@dataclass
class Domain:
    acc: str               # PF00069
    name: str              # Pkinase (InterPro / analysis description, short)
    start: int             # amino acids, 1-based inclusive
    end: int
    analysis: str = ""
    md5: str = ""          # of the whole protein InterProScan read
    length: int = 0        # of that protein
    note: str = ""         # longer description

    @property
    def aa(self) -> int:
        return self.end - self.start + 1


def read_interproscan(path) -> dict[str, list[Domain]]:
    """protein ID -> domains, from an InterProScan TSV (gzip too). Pfam domains when
    the file has any, else those of FALLBACK_ANALYSES."""
    import gzip

    p = Path(path)
    opener = gzip.open if p.name.lower().endswith(".gz") else open
    rows: dict[str, list[Domain]] = {}
    with opener(p, "rt", errors="replace") as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("#"):
                continue
            c = ln.rstrip("\n").split("\t")
            if len(c) < 8:
                continue
            try:
                s, e = int(c[6]), int(c[7])
                length = int(c[2]) if c[2].isdigit() else 0
            except ValueError:
                continue
            name = c[4] or c[3]
            note = c[5] if len(c) > 5 and c[5] not in ("", "-") else ""
            if len(c) > 12 and c[12] not in ("", "-"):
                note = c[12] if not note else note
            rows.setdefault(c[0], []).append(
                Domain(c[4], (c[5] if c[5] not in ("", "-") else name)[:40] or name,
                       s, e, c[3], c[1].lower(), length, note))
    has_pfam = any(d.analysis == "Pfam" for ds in rows.values() for d in ds)
    keep = ("Pfam",) if has_pfam else FALLBACK_ANALYSES
    out: dict[str, list[Domain]] = {}
    for pid, ds in rows.items():
        got = sorted((d for d in ds if d.analysis in keep), key=lambda d: (d.start, d.end))
        # one signal peptide per protein (SignalP and Phobius may both find it)
        sig = next((d for d in ds if _is_signal(d.analysis, d.acc)), None)
        if sig is not None:
            got.insert(0, Domain(SIGNAL, SIGNAL_NAME, sig.start, sig.end, sig.analysis,
                                 sig.md5, sig.length, "Secreted: a signal peptide"))
        if got:
            out[pid] = got
    return out


def protein_md5(protein: str) -> str:
    return hashlib.md5(protein.rstrip("*").upper().encode()).hexdigest()


def _short_hash(seq: str) -> str:
    return hashlib.md5(seq.upper().encode()).hexdigest()[:8]


def _slug(text: str) -> str:
    return "_".join(str(text).split()).replace("|", "/")


def encode(domains: list[Domain], protein: str) -> str:
    """The GFF3 note: "PF00069 Pkinase 40-290 MKLVEQ 1a2b3c4d|…" (unescaped)."""
    parts = []
    for d in domains:
        seq = protein[d.start - 1:d.end]
        if len(seq) != d.aa:
            continue
        parts.append(f"{_slug(d.acc)} {_slug(d.name)} {d.start}-{d.end} "
                     f"{seq[:ANCHOR]} {_short_hash(seq)}")
    return "|".join(parts)


@dataclass
class Kept:
    acc: str
    name: str
    start: int
    end: int
    anchor: str
    digest: str

    @property
    def aa(self) -> int:
        return self.end - self.start + 1


def decode(value: str) -> list[Kept]:
    out = []
    for part in str(value or "").split("|"):
        f = part.split()
        if len(f) != 5:
            continue
        try:
            s, e = (int(x) for x in f[2].split("-"))
        except ValueError:
            continue
        out.append(Kept(f[0], f[1], s, e, f[3], f[4]))
    return out


DOMAINS_SUFFIX = ".domains.gff3"


def is_domain_track(track) -> bool:
    """An InterProScan domain track, or a BUSCO track (``busco``): both carry notes."""
    from genomebrowser.backends.busco import BUSCO_SUFFIX

    return getattr(track, "format", "") == "annotation" and \
        str(getattr(track, "path", "")).endswith((DOMAINS_SUFFIX, BUSCO_SUFFIX))


def read_notes(path) -> dict[str, str]:
    """transcript ID -> domain note, from a domain GFF3's ##domains lines."""
    out: dict[str, str] = {}
    try:
        with open(path, errors="replace") as fh:
            for ln in fh:
                if ln.startswith("##domains\t"):
                    f = ln.rstrip("\n").split("\t")
                    if len(f) >= 3:
                        out[f[1]] = f[2]
                elif ln.startswith("##busco-lineage\t"):      # a BUSCO track
                    from genomebrowser.backends import busco

                    out[busco.LINEAGE_KEY] = busco.current_lineage = \
                        ln.rstrip("\n").split("\t", 1)[1]
                elif not ln.startswith("#"):
                    break                  # the notes come first
    except OSError:
        return {}
    return out


def notes(tracks) -> dict[str, str] | None:
    """The domain notes of the open domain tracks (None when there is none)."""
    got = [x for x in (tracks or ()) if is_domain_track(x)]
    if not got:
        return None
    if len(got) == 1:                  # the usual case: no merging on every paint
        x = got[0]
        n = x.__dict__.get("_domain_notes")
        if n is None:
            n = x.__dict__["_domain_notes"] = read_notes(x.path)
        return n
    out: dict[str, str] = {}
    for x in got:                      # domains and BUSCO: one note per transcript
        n = x.__dict__.get("_domain_notes")
        if n is None:
            n = x.__dict__["_domain_notes"] = read_notes(x.path)
        for k, v in n.items():
            out[k] = v if k not in out or k.startswith("##") else out[k] + "|" + v
    return out


def find(protein: str, k: Kept) -> int | None:
    """Where the domain is in the protein now (1-based start), or None."""
    i = protein.find(k.anchor)
    while i >= 0:
        seq = protein[i:i + k.aa]
        if len(seq) == k.aa and _short_hash(seq) == k.digest:
            return i + 1
        i = protein.find(k.anchor, i + 1)
    return None


DOMAIN_LOST = "Protein domain"


def check(t, fetch, table: dict[str, str] | None) -> list:
    """✕ for each domain noted for the transcript that its protein no longer has."""
    from genomebrowser.backends.gene_models import Issue

    value = (table or {}).get(t.id, "")
    if fetch is None or not t.cds:
        return []
    out = []
    from genomebrowser.backends import busco

    if busco.has_busco(value):         # BUSCO notes (a BUSCO track is open)
        out.extend(busco.check(t, fetch, table))
    kept = decode(value)
    if not kept:
        return out
    protein = t.protein(fetch)
    for k in kept:
        at = find(protein, k)
        if k.acc == SIGNAL:
            if at is None or at > SIGNAL_START:
                out.append(Issue("Signal peptide lost: no longer at the start of the "
                                 "protein", None))
        elif at is None:
            out.append(Issue(f"{DOMAIN_LOST} {k.name.replace('_', ' ')} ({k.acc}) "
                             "lost or changed", None))
    return out


def domain_parts(t, start_aa: int, end_aa: int) -> list[tuple[int, int]]:
    """Amino acids [start, end] of the transcript's protein as parts on the genome."""
    from genomebrowser.backends.gene_models import _cds_only, spliced_to_genome

    a = t.cds_phase + (start_aa - 1) * 3
    b = t.cds_phase + end_aa * 3
    return spliced_to_genome(_cds_only(t), a, b)


@dataclass
class Loaded:
    """What loading InterProScan results did."""
    notes: dict            # transcript ID -> domain note
    lines: list[str]       # GFF3 of the domains on the genome (notes first)
    matched: int           # transcripts with domains whose protein matched
    changed: int           # in the file, but the protein differs now (skipped)
    missing: int           # protein IDs in the file with no transcript


def load(doc, table: dict[str, list[Domain]], fetch, fetch_of=None) -> Loaded:
    """Match the file's proteins with the edit track's transcripts (by ID, then
    name) and work out the notes and the domain GFF3. ``fetch_of(t, g)``: the bases
    for a gene on any sequence (else ``fetch``, the shown one)."""
    from genomebrowser.backends.gene_models import escape

    by_name: dict[str, tuple] = {}
    by_id: dict[str, tuple] = {}
    for g in doc.genes.values():
        if g is None:
            continue
        for t in g.transcripts:
            by_id[t.id] = (g, t)
            by_name.setdefault(t.name, (g, t))
    notes: dict[str, str] = {}
    lines = ["##gff-version 3"]
    matched = changed = missing = 0
    k = 0
    for pid, ds in table.items():
        got = by_id.get(pid) or by_name.get(pid)
        if got is None:
            missing += 1
            continue
        g, t = got
        if not t.cds:
            changed += 1
            continue
        f = fetch_of(t, g) if fetch_of is not None else fetch
        if f is None:
            changed += 1
            continue
        protein = t.protein(f)
        if ds[0].md5 and ds[0].md5 != protein_md5(protein):
            changed += 1
            continue
        value = encode(ds, protein)
        if not value:
            continue
        notes[t.id] = value
        matched += 1
        for d in ds:
            parts = domain_parts(t, d.start, d.end)
            if not parts:
                continue
            k += 1
            ident = f"dom{k}"
            attrs = (f"ID={ident};Name={escape(d.name)};Dbxref={escape(d.acc)};"
                     f"protein={escape(t.id)};aa={d.start}-{d.end}")
            if d.note:
                attrs += f";Note={escape(d.note)}"
            lines.append("\t".join([g.seqid, d.analysis or "InterProScan",
                                    "protein_domain", str(parts[0][0] + 1),
                                    str(parts[-1][1]), ".", t.strand, ".", attrs]))
            for s, e in parts:
                lines.append("\t".join([g.seqid, d.analysis or "InterProScan", "exon",
                                        str(s + 1), str(e), ".", t.strand, ".",
                                        f"Parent={ident}"]))
    head = ["##gff-version 3"] + [f"##domains\t{tid}\t{v}" for tid, v in notes.items()]
    return Loaded(notes, head + lines[1:], matched, changed, missing)


def proteins_fasta(doc, fetch, fetch_of=None) -> tuple[str, int]:
    """Every transcript with a CDS as a protein FASTA record named by its ID (stops
    inside left as *, the last one dropped), for InterProScan. ``fetch_of(t, g)``:
    the bases for a gene on any sequence (else ``fetch``)."""
    out = []
    n = 0
    for g in doc.genes.values():
        if g is None:
            continue
        for t in g.transcripts:
            if not t.cds:
                continue
            f = fetch_of(t, g) if fetch_of is not None else fetch
            if f is None:
                continue
            p = t.protein(f).rstrip("*")
            if not p:
                continue
            out.append(f">{t.id}")
            out.extend(p[i:i + 60] for i in range(0, len(p), 60))
            n += 1
    return "\n".join(out) + ("\n" if out else ""), n
