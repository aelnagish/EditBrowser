"""A big annotation is parsed once; later opens of the unchanged file read the cache."""

from __future__ import annotations

import os

import pytest

from genomebrowser.backends import gene_models as gm
from genomebrowser.backends import genome_tracks as gt
from genomebrowser.backends import parse_cache

GFF = """##gff-version 3
chr1\t.\tregion\t1\t1000\t.\t+\t.\tID=chr1
chr1\t.\tgene\t5\t36\t.\t+\t.\tID=g1;Name=GeneA
chr1\t.\tmRNA\t5\t36\t.\t+\t.\tID=t1;Parent=g1;Name=A.1;Note=kept%3Bhere
chr1\t.\texon\t5\t13\t.\t+\t.\tID=e1;Parent=t1
chr1\t.\texon\t26\t36\t.\t+\t.\tID=e2;Parent=t1
chr1\t.\tCDS\t5\t13\t.\t+\t0\tID=c1;Parent=t1
chr1\t.\tCDS\t26\t34\t.\t+\t0\tID=c1;Parent=t1
chr1\t.\tpolyA_site\t36\t36\t.\t+\t.\tParent=t1
chr1\t.\trepeat_region\t40\t50\t.\t+\t.\tID=r1
chr2\t.\tgene\t52\t58\t.\t-\t.\tID=g2
chr2\t.\tmRNA\t52\t58\t.\t-\t.\tID=t2;Parent=g2
chr2\t.\texon\t52\t58\t.\t-\t.\tID=e3;Parent=t2
"""


@pytest.fixture
def cached(tmp_path, monkeypatch):
    monkeypatch.delenv("GENOMEFLOW_CACHE_DIR", raising=False)
    monkeypatch.setenv("GENOMEBROWSER_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(parse_cache, "MIN_BYTES", 0)
    p = tmp_path / "a.gff3"
    p.write_text(GFF)
    return p


def _statuses(open_it):
    seen: list[str] = []
    got = open_it(lambda status, frac: seen.append(status))
    return got, seen


def _items(track):
    return {c: [(it.start, it.end, it.name, it.kind, it.blocks, it.thick, it.info)
                for it in ix.items] for c, ix in track._chroms.items()}


def test_annotation_track_reads_the_cache_until_the_file_changes(cached):
    first, seen = _statuses(lambda pr: gt.AnnotationTrack(cached, progress=pr))
    assert "Reading…" in seen
    parse_cache.wait()
    again, seen = _statuses(lambda pr: gt.AnnotationTrack(cached, progress=pr))
    assert "Reading…" not in seen
    assert _items(again) == _items(first)
    # a changed file is parsed again
    cached.write_text(GFF.replace("\t40\t50\t", "\t40\t60\t"))
    os.utime(cached, ns=(1, 1))
    changed, seen = _statuses(lambda pr: gt.AnnotationTrack(cached, progress=pr))
    assert "Reading…" in seen
    parse_cache.wait()
    assert any(it.end == 60 for it in changed._chroms["chr1"].items)
    # one entry per file: the old version was replaced
    assert len(list(parse_cache.cache_dir().glob("*.gfcache"))) == 1


def test_gene_document_from_cache_matches_a_fresh_parse(cached):
    fresh = gm.GeneDocument(cached, journal=False)
    gm.GeneDocument(cached, journal=False, cache=True)          # writes the cache
    parse_cache.wait()
    seen: list[str] = []
    again = gm.GeneDocument(cached, journal=False, cache=True,
                            progress=lambda s, f: seen.append(s))
    assert "Reading saved index…" in seen and "Building gene models…" not in seen
    assert again.text() == fresh.text() == cached.read_text()
    assert again.tx_gene == fresh.tx_gene
    assert [g.raw for g in again.genes.values()] == [g.raw for g in fresh.genes.values()]
    again.set_exon_edge("t1", 0, "end", 15)
    assert "chr1\t.\texon\t5\t15" in again.text()


def test_edit_track_reports_progress_and_can_be_cancelled(cached):
    seen: list[tuple[str, float]] = []
    gm.GeneEditTrack(cached, progress=lambda s, f: seen.append((s, f)))
    fracs = [f for _s, f in seen]
    assert fracs == sorted(fracs) and fracs[-1] < 1.0
    assert {"Reading…", "Indexing…"} <= {s for s, _f in seen}
    with pytest.raises(gt.TrackError, match="Cancelled"):
        gm.GeneEditTrack(cached, cancel=lambda: True)


def test_a_broken_cache_entry_is_parsed_again(cached):
    gt.AnnotationTrack(cached)
    parse_cache.wait()
    for entry in parse_cache.cache_dir().glob("*.gfcache"):
        entry.write_bytes(b"not a pickle")
    track = gt.AnnotationTrack(cached)
    assert "chr1" in track._chroms
