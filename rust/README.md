# genomeflow_rs: GenomeFlow's compiled helpers

GenomeFlow is Python and Qt. The parts where Python itself was the limit on deep BAMs
are also written in Rust here, as a Python extension module (`genomeflow_rs`). The
window, every menu and every setting are the same Python code as before; only the
number work underneath changes.

It is optional. Without it GenomeFlow runs exactly as before, on the Python code that
is still there for every one of these functions. `GENOMEFLOW_RUST=0` switches the
helpers off without uninstalling them.

## Build

```bash
rust/build.sh        # needs Rust (https://rustup.rs); installs into GenomeFlow's .venv
```

## What it does

| Part | Python before | With the helpers |
| --- | --- | --- |
| Reading a BAM tile (`IndexedBamTrack._decode_tile`) | pysam, one Python step per read, holding Python the whole time | own BAM reader: blocks inflated on all cores, reads scanned and sampled without holding Python, so the window keeps drawing |
| Density probe (`_probe_job`) | pysam | same reader |
| Coverage and junction cache (`build_bam_coverage`) | pysam, per read | one pass in Rust per shard |
| Rows of reads (`pack_rows`, `_pack_right`, `_pack_left`) | Python heaps | Rust heaps |
| Mismatches of a tile's reads (`prime_mismatches`) | numpy over joined strings | straight from the packed bases |
| Blocks and depth of a tile (`ChromIndex.block_arrays`), filter and sort of a tile | Python loop over reads | arrays |

The reads come back as `genomeflow_rs.Record` objects with the names pysam uses
(`flag`, `cigartuples`, `get_tag`, `query_sequence`, ...), wrapped in the same
`BamItem` as before, so drawing, popups, colouring, grouping, pairs and the gene
editor's evidence code are unchanged.

CRAM files, BAMs whose index is not a `.bai` / `.csi`, and any file the reader fails
on are read with pysam as before.

## Same results

Every function gives the same result as the Python one it stands in for:

* `tests/test_rust_helpers.py` compares them on a BAM with every kind of CIGAR and tag
  (skipped when the helpers are not built).
* `rust/bench/equiv.py <bam>` runs the whole BAM pipeline twice (helpers off and on) on
  a real file and compares reads, sampling, rows, mismatches, depth and the coverage
  cache.

One known difference from pysam, where pysam is wrong: an unsigned 32-bit tag above
2^31 is shown with its real value (pysam's `get_tags()` shows it negative).

## Timing

`rust/bench/make_deep.py <dir> 1 13700` writes a 13,700x test BAM;
`rust/bench/stages.py <bam>` times each stage and `rust/bench/deep_bench.py <dir>`
(six copies `d1.bam` .. `d6.bam`) times jumps and scrolling in the real window.
