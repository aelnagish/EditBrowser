# genomebrowser_rs: GenomeBrowser's compiled helpers

GenomeBrowser is Python and Qt. Everything that touches the reads of a BAM file is done here
in Rust, as a Python extension module (`genomebrowser_rs`), so deep BAMs are always fast.
The window, every menu and every setting are the same Python code as before; only the
number work underneath is Rust.

It is required. GenomeBrowser does not start without it, and there is no slower Python copy
of these functions to fall back on. `./GenomeBrowser.py` switches to the project's `.venv`
when the Python it is started with lacks the module, and builds it there on the first
run.

## Build

```bash
rust/build.sh                    # needs Rust (https://rustup.rs); installs into GenomeBrowser's .venv
rust/build.sh /path/to/python    # installs for another Python
```

## What it does

| Part | Done in Rust |
| --- | --- |
| Reading a BAM tile (`IndexedBamTrack._decode_tile`) | own BAM reader: blocks inflated on all cores, reads scanned and sampled without holding Python, so the window keeps drawing |
| Density probe (`_probe_job`) | same reader |
| Coverage bigWig and junctions (`build_bam_coverage`) | one pass per shard |
| Rows of reads (`pack_rows`, `_pack_right`, `_pack_left`) | heaps |
| Mismatches of a tile's reads (`prime_mismatches`) | straight from the packed bases |
| Blocks and depth of a tile (`ChromIndex.block_arrays`), filter and sort of a tile | arrays |

The reads come back as `genomebrowser_rs.Record` objects with the names pysam uses
(`flag`, `cigartuples`, `get_tag`, `query_sequence`, ...), wrapped in the same
`BamItem` as before, so drawing, popups, colouring, grouping, pairs and the gene
editor's evidence code are unchanged.

A BAM needs a `.bai` or `.csi` index. A read error is shown as an error; it is never
read again more slowly with pysam. SAM and CRAM files are converted once to a sorted,
indexed BAM (`<name>.sorted.bam`) and read here like any BAM. "View as pairs" row packing is still Python.

## Same results

`tests/test_rust_helpers.py` compares the helpers with pysam and with plain reference
code on a BAM with every kind of CIGAR and tag: reads, sampling, rows, mismatches, depth
and the coverage scan must be identical.

One known difference from pysam, where pysam is wrong: an unsigned 32-bit tag above
2^31 is shown with its real value (pysam's `get_tags()` shows it negative).

## Timing

`rust/bench/make_deep.py <dir> 1 13700` writes a 13,700x test BAM;
`rust/bench/stages.py <bam>` times each stage and `rust/bench/deep_bench.py <dir>`
(six copies `d1.bam` .. `d6.bam`) times jumps and scrolling in the real window.
(`rust/bench/equiv.py` compared the helpers with the old Python path, which is gone.)
