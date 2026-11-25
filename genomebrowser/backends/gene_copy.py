"""Copy a gene from another annotation track into the edit track.

Only one track is edited; the others (BRAKER, Helixer, Liftoff, an older release) are
evidence. A gene (or one of its transcripts) of such a track can be copied into the
edit track as a new gene, as an isoform of the gene there, or in place of that gene.
The copy is "Not reviewed" and says where it came from (``copied_from``)."""

from __future__ import annotations

import copy
from pathlib import Path

from genomebrowser.backends import gene_models as gm

COPIED_FROM = "copied_from"


def _source_doc(track) -> gm.GeneDocument:
    """The other track's genes, read once (no journal: nothing is written)."""
    key = (str(track.path), Path(track.path).stat().st_mtime_ns)
    got = track.__dict__.get("_copy_doc")
    if got is None or got[0] != key:
        got = (key, gm.GeneDocument(Path(track.path), journal=False))
        track._copy_doc = got
    return got[1]


def source_gene(track, item) -> tuple[gm.Gene, gm.Transcript | None] | None:
    """The gene (and the transcript, when the item is one) behind an item of a
    read-only annotation track; None when it is not a gene model."""
    if not gm.has_gene_models(Path(track.path)):
        return None
    info = getattr(item, "info", None) or {}
    doc = _source_doc(track)
    for key in (info.get("ID"), info.get("transcript_id"), info.get("Parent"),
                info.get("gene_id"), getattr(item, "name", None)):
        if not key:
            continue
        key = str(key).split(",")[0]
        if key in doc.tx_gene:
            g, tr = doc.find(key)
            return g, tr
        if key in doc.genes:
            return doc.genes[key], None
    return None


def overlapping(doc: gm.GeneDocument, seqid: str, gene: gm.Gene) -> list[gm.Gene]:
    """Genes of the edit track on the same strand that overlap ``gene``."""
    out = []
    for g in doc.genes_on(seqid):
        if g.strand == gene.strand and g.start < gene.end and g.end > gene.start:
            out.append(g)
    return out


def _tag(tr: gm.Transcript, where: str) -> gm.Transcript:
    tr = copy.deepcopy(tr)
    tr.attrs.pop(gm.TAG_KEY, None)
    for k in ("approved_by", "approved_at", "approved_with", gm.EDITED_BY):
        tr.attrs.pop(k, None)
    tr.attrs[COPIED_FROM] = gm.escape(where)
    return tr


def warning(doc: gm.GeneDocument, gene: gm.Gene, tr, mode: str, other: str = "") -> str:
    """What to say before copying ("" when nothing)."""
    parts = [tr] if tr is not None else gene.transcripts
    same = []
    for g in doc.genes_on(gene.seqid):
        for x in g.transcripts:
            for p in parts:
                if x.strand == p.strand and x.exons == p.exons and x.cds == p.cds:
                    same.append(x.name)
    if same:
        return f"The edit track has this model already ({same[0]})."
    for g in doc.genes_on(gene.seqid):
        if g.strand != gene.strand and g.start < gene.end and g.end > gene.start:
            return f"It overlaps {g.name} on the other strand."
    return ""


def copy_into(doc: gm.GeneDocument, gene: gm.Gene, tr, mode: str, other: str,
              source_name: str, seqid: str | None = None) -> list[str]:
    """Copy into ``doc``; returns the new transcripts' IDs. ``mode``: "new",
    "isoform" (of ``other``) or "replace" (``other``)."""
    parts = [tr] if tr is not None else list(gene.transcripts)
    where = f"{source_name}:{tr.id if tr is not None else gene.id}"
    seqid = seqid or gene.seqid
    if mode == "isoform":
        g0 = doc.genes[other]
        tids = []
        k = len(g0.transcripts) + 1
        for p in parts:
            while f"{other}.{k}" in doc.tx_gene or f"{other}.{k}" in tids:
                k += 1
            tids.append(f"{other}.{k}")
        new = [_tag(p, where) for p in parts]
        for x, tid in zip(new, tids):
            x.id = tid
            x.attrs.pop("Name", None)

        def change(work) -> None:
            work[other].transcripts.extend(new)

        doc._edit(f"Copy from {source_name}", [other], change)
        return tids
    if mode == "replace":
        new = [_tag(p, where) for p in parts]
        tids = [f"{other}.{k}" for k in range(1, len(new) + 1)]
        for x, tid in zip(new, tids):
            x.id = tid
        old = doc.genes[other]
        g = gm.Gene(other, old.seqid, old.kind, dict(old.attrs), transcripts=new)
        g.attrs[COPIED_FROM] = gm.escape(where)

        def change(work) -> None:
            work[other] = g

        doc._edit(f"Replace with {source_name}", [other], change)
        return tids
    # a new gene: IDs from the source when free, else with a number
    used = lambda x: x in doc.genes or x in doc.tx_gene   # noqa: E731

    def fresh(base: str, taken: set) -> str:
        ident, k = base, 2
        while used(ident) or ident in taken:
            ident, k = f"{base}.{k}", k + 1
        taken.add(ident)
        return ident

    taken: set[str] = set()
    gid = fresh(gene.id, taken)
    new = [_tag(p, where) for p in parts]
    for x in new:
        x.id = fresh(x.id, taken)
    g = gm.Gene(gid, seqid, gene.kind,
                {k: v for k, v in gene.attrs.items()
                 if k not in ("last_curator", "last_edited", "ID", "Parent")},
                transcripts=new)
    g.attrs[COPIED_FROM] = gm.escape(where)

    def add(work) -> None:
        work[gid] = g

    doc._edit(f"Copy gene from {source_name}", [], add)
    return [x.id for x in new]
