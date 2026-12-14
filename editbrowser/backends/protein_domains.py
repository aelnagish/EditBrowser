"""Notes kept beside the gene models, per transcript, and the checks they drive.

A BUSCO track (``<annotation>.busco.gff3``, see ``busco``) starts with ``##domains``
note lines (transcript ID, then its BUSCO entries); while it is open, the checks tell
after any edit whether each transcript's protein still matches. Nothing is written
into the gene models.

Also the protein FASTA of Curation › Export proteins… (one record per transcript
with a CDS, named by transcript ID), the input for BUSCO and other protein tools.

(InterProScan domains were shown here until 2026-12-14, when qian had them removed;
an old ``<tsv>.domains.gff3`` now opens as a plain annotation track.)
"""

from __future__ import annotations


# the output of the InterProScan domains (removed 2026-12-14): still left out of
# the gene-track lists
DOMAINS_SUFFIX = ".domains.gff3"


def is_domain_track(track) -> bool:
    """A BUSCO track (``busco``): it carries notes for the checks."""
    from editbrowser.backends.busco import BUSCO_SUFFIX

    return getattr(track, "format", "") == "annotation" and \
        str(getattr(track, "path", "")).endswith(BUSCO_SUFFIX)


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
                    from editbrowser.backends import busco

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


def check(t, fetch, table: dict[str, str] | None) -> list:
    """✕ for the transcript from the BUSCO notes of an open BUSCO track."""
    value = (table or {}).get(t.id, "")
    if fetch is None or not t.cds:
        return []
    from editbrowser.backends import busco

    if busco.has_busco(value):
        return list(busco.check(t, fetch, table))
    return []


def domain_parts(t, start_aa: int, end_aa: int) -> list[tuple[int, int]]:
    """Amino acids [start, end] of the transcript's protein as parts on the genome."""
    from editbrowser.backends.gene_models import _cds_only, spliced_to_genome

    a = t.cds_phase + (start_aa - 1) * 3
    b = t.cds_phase + end_aa * 3
    return spliced_to_genome(_cds_only(t), a, b)


def proteins_fasta(doc, fetch, fetch_of=None) -> tuple[str, int]:
    """Every transcript with a CDS as a protein FASTA record named by its ID (stops
    inside left as *, the last one dropped), for BUSCO or other protein tools. ``fetch_of(t, g)``:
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
