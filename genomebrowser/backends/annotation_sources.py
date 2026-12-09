"""Annotation files that are not GFF3 / GTF text but hold gene models: GenBank and
bigBed / bigGenePred. The Curate tools edit a GFF3 working copy; for these files
that copy is written from their features (``write_gff3_copy``) the first time a
gene is edited, like a GTF is turned into GFF3 today."""

from __future__ import annotations

from pathlib import Path


def is_converted_source(path: Path) -> bool:
    """GenBank or bigBed: read through its own reader, curated as GFF3."""
    from genomebrowser.backends.bigbed import BIGBED_SUFFIXES
    from genomebrowser.backends.genbank import GENBANK_SUFFIXES

    return Path(path).name.lower().endswith(GENBANK_SUFFIXES + BIGBED_SUFFIXES)


def has_gene_models(path: Path) -> bool:
    from genomebrowser.backends import bigbed, genbank

    if genbank.is_genbank(path):
        return genbank.has_gene_models(path)
    return bigbed.has_gene_models(path)


def write_gff3_copy(path: Path, dst: Path) -> Path:
    from genomebrowser.backends import bigbed, genbank

    if genbank.is_genbank(path):
        return genbank.write_gff3_copy(path, dst)
    return bigbed.write_gff3_copy(path, dst)
