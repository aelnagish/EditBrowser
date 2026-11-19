# GenomeBrowser

GenomeBrowser is a desktop genome browser and gene-model editor for very large data: a
reference genome, its annotation, and many deep BAM files at once. It opens a reference
FASTA, adds annotation, alignment, coverage, variant and repeat tracks, lets you move
around quickly even through BAM files with thousands of reads over every base, and lets
one curator or a whole team fix gene models by hand.

GenomeBrowser is written in Python with Qt (PySide6). Everything that touches the reads of a
BAM file runs in compiled Rust, so it stays fast on very deep data.

- [Where GenomeBrowser comes from](#where-genomebrowser-comes-from)
- [Install](#install)
- [Run](#run)
- [What you can open](#what-you-can-open)
- [Moving around](#moving-around)
- [Tabs and split view](#tabs-and-split-view)
- [Deep BAM files and the Rust helpers](#deep-bam-files-and-the-rust-helpers)
- [Edit gene models](#edit-gene-models)
- [Curate as a team](#curate-as-a-team)
- [Files GenomeBrowser writes](#files-genomebrowser-writes)
- [Settings and environment variables](#settings-and-environment-variables)
- [Coming from GenomeFlow](#coming-from-genomeflow)
- [Project layout](#project-layout)
- [Test](#test)
- [Credits](#credits)

## Where GenomeBrowser comes from

GenomeBrowser is derived from the **rvmap module of
[RepeatViewer](https://github.com/qjiangzhao/RepeatViewer)**, a desktop toolkit for
repeat and transposable element (TE) analysis by the same author.

### The rvmap module in RepeatViewer

RepeatViewer's *Map to Reference* tool (**Tools → Mapping**) places reads, contigs or
repeat copies on a reference with minimap2 or HISAT2 and shows where they differ, in the
spirit of Geneious' *Map to Reference*. It is built from three parts:

| RepeatViewer part | What it does |
| --- | --- |
| `repeatviewer/backends/map_reference.py` | Runs the mapper, parses PAF and SAM in pure Python, builds the consensus, the variants and the lift-over of every reference feature (intact, changed, partial, lost, not covered) |
| the `.rvmap` file (`repeatviewer-map` format) | A JSON snapshot of one mapping run: reference, placed sequences, coverage, consensus, variants and feature states |
| `repeatviewer/widgets/contig_view.py` | The **contig view** that draws an `.rvmap`: the reference with its annotations on top, then the consensus, coverage and reference bases, then every placed sequence with its differences marked, and four tables (Sequences, Features, Variants, Not used) |

Around the contig view RepeatViewer also has a read-only genome browser for SAM, BAM,
CRAM, GFF, GTF and BED, with indexed BAM files read window by window in background
threads.

### How the rvmap viewer became GenomeBrowser

The contig view turned out to be a good genome browser in its own right, and it was
growing faster than the rest of RepeatViewer. On 6 November 2026 it was split out of
RepeatViewer into its own program, first called LocusViewer and renamed GenomeFlow the
same day. On 19 November 2026 it was renamed again, to **GenomeBrowser**, the name of
its GitHub repository and of the RepeatViewer tool it grew out of.

The line of descent is still visible in the code:

- `genomebrowser/widgets/contig_view.py` is the descendant of RepeatViewer's contig view. Its
  `ContigView` still starts as "a Map to Reference result (`.rvmap`)", and the genome
  browser is that view grown up: a whole genome instead of one reference, any number of
  tracks instead of one mapping.
- `genomebrowser/backends/rvmap.py` still reads RepeatViewer's `.rvmap` format (format tag
  `repeatviewer-map`, version 1) unchanged; the mapping itself always runs in
  RepeatViewer.
- `genomebrowser/backends/genome_tracks.py` is the track backend. RepeatViewer now vendors an
  older copy of it for its own light genome browser
  (`repeatviewer/backends/light_browser/genome_tracks.py`), so the flow of code now goes
  both ways.
- Browser sessions keep RepeatViewer's `.rvgb` extension, so a session saved by either
  program opens in the other.
- The TE classes, colours and their order in the RepeatMasker legend
  (`genomebrowser/backends/te_classes.py`) are copied from RepeatViewer
  (`repeatviewer/backends/blast_genome_plot.py`), so a TE has the same colour in both.
- `genome_vcs`, the version control engine for gene models, knows nothing about Qt or
  GenomeBrowser, so RepeatViewer can use it too.

### What GenomeBrowser added

Everything after the split was written for GenomeBrowser:

- a whole-genome browser with a navigator rail (Browse, Bookmarks, Display, Find, Curate),
  tabs, split view and linked navigation;
- a BAM reader, read layout, coverage scan and read painting in Rust, tuned on BAM files
  of about 13,700x depth with six or more tracks on screen;
- coverage as bigWig files and RNA-seq splice junctions as BED, built once and kept
  beside the BAM;
- mismatches, insertions, deletions and splices drawn on reads at any zoom;
- RepeatMasker `.out` tracks coloured by TE class;
- a full gene-model editor with checks, evidence from reads, suggested fixes, undo,
  history and a crash journal;
- team curation on `genome_vcs`, with names, blocks of genes, two versions of a gene
  when curators disagree, and manager approval.

What GenomeBrowser does **not** do is map reads. Use RepeatViewer's Mapping tool (or any
mapper) to make the BAM, then open it here.

## Install

GenomeBrowser needs Python 3.10 or newer, PySide6 6.6 or newer, numpy, pysam, and its compiled
Rust helpers (`genomebrowser_rs`, built from `rust/` with Rust from https://rustup.rs).

### The simple way

```bash
git clone https://github.com/qjiangzhao/genomebrowser.git
cd genomebrowser
./GenomeBrowser.py
```

On the first run `GenomeBrowser.py` makes a `.venv` in this folder, installs the libraries
into it and builds the Rust helpers there (a few minutes, once). After that it starts in
a second or two. Install Rust first if you do not have it:

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

### With conda

Use an environment of its own, not conda `base`:

```bash
conda create -y -n genomebrowser python=3.12
conda activate genomebrowser
pip install -e ".[dev]"
rust/build.sh "$(which python)"
python GenomeBrowser.py
```

> **Apple silicon Macs.** Build the Rust helpers for a native (arm64) Python. An Intel
> conda Python running under Rosetta works but is much slower; `GenomeBrowser.py` then hands
> over to the native `.venv` by itself.
>
> **macOS: conda `base` crash.** Started from a conda `base` with Python 3.14 and
> PySide6 6.11, the app quit at once with `zsh: trace trap` and no other message (it
> mutes Qt's own messages). The Python 3.12 environment above runs normally. To see Qt's
> messages when a start-up goes wrong:
>
> ```bash
> GENOMEBROWSER_PLAIN=1 GENOMEBROWSER_QUIET_QT=0 python -X faulthandler GenomeBrowser.py
> ```

## Run

From this folder, in any terminal (if the current Python lacks the libraries or the Rust
helpers, GenomeBrowser starts with the `.venv` here instead):

```bash
./GenomeBrowser.py                  # the genome used last, or asks for a FASTA
./GenomeBrowser.py genome.fa        # a reference FASTA (.fa, .fasta, .fna, gzipped too)
./GenomeBrowser.py genome.rvgb      # a saved browser session
```

Or double-click `GenomeBrowser.command` in Finder. On macOS GenomeBrowser starts through a small
app bundle it keeps in `.app/GenomeBrowser.app`, so it comes to the front at once and pinch
zoom and menus work without a first click.

A session (`<reference>_browser.rvgb`) sits next to the FASTA and keeps the tracks, the
place in view and the bookmarks. Sessions made by RepeatViewer or by GenomeFlow open
unchanged.

## What you can open

| Kind | Files | Notes |
| --- | --- | --- |
| Reference | FASTA (`.fa`, `.fasta`, `.fna`, `.gz`) | Indexed once (`.fai`) |
| Annotation | GFF3, GTF, BED | Big files are parsed once and cached |
| Gene models to edit | GFF3, GTF | Edited in a working copy, see below |
| Alignments | BAM (sorted, `.bai` or `.csi`) | Read in Rust. SAM and CRAM are converted once to `<name>.sorted.bam` (GenomeBrowser asks first) |
| Coverage | bigWig (`.bw`, `.bigwig`), bedGraph | Linear or log scale |
| Variants | VCF | One row per sample |
| Repeats | RepeatMasker `.out` / `.out.gz` | Coloured by TE class, as in RepeatViewer |
| Other alignments | PAF, BLAST tabular | Contigs or proteins against the genome |

## Moving around

- Drag or scroll to move, pinch or Ctrl/Cmd + scroll to zoom, type a place
  (`chr1:1,000-2,000`) or a gene name into the navigation bar.
- The rail on the right has **Browse** (genome, tracks, sessions), **Bookmarks**,
  **Display** (read layout, colours, marks on reads, how many reads to show), **Find**
  and **Curate** (gene editor, team). Click the tab in front to fold the rail.
- Hover anything for details; right-click a track or a read for its options.
- **Export image** saves the view as PNG (at twice screen resolution), PDF or SVG.

## Tabs and split view

Every genome opens as a tab of the same window (`Csat_v2 | Ccart_v1`), each with its own
session: tracks, place and bookmarks. The tabs, and how they were split, come back next
time.

- **Sessions** (Browse rail): click a recent session to open it in place of the genome in
  front; middle-click opens it in a new tab; right-click offers *Open*, *Open in new
  tab* and *Open to split window*.
- **Split view**: View > Split into two sides (Ctrl+\\), or right-click a tab > Move to a
  new side. The × on a tab of either side closes it and joins the two sides again.
  View > Link navigation of the two sides makes zooming or scrolling one side take the
  other to the same place, e.g. two assemblies side by side.
- **Memory**: a tab hidden for 10 minutes is unloaded (its title turns grey) and loads
  again from its session when shown. View > Unload hidden tabs frees them at once.

## Deep BAM files and the Rust helpers

Reading BAM files is done in Rust (`rust/`, Python module `genomebrowser_rs`): reading and
sampling the reads (BGZF inflated in parallel), laying them out in rows, finding
mismatches, building the coverage bigWig and painting the read bars. So even BAM files
of more than 10,000x depth scroll smoothly. GenomeBrowser does not start without the helpers;
there is no slower Python copy.

What to expect:

- **Coverage first.** "Show coverage" builds `<bam stem>_rv.bw` beside the BAM once (and
  `<bam stem>_rv.junctions.bed` for RNA-seq), so coverage shows at every zoom.
- **Reads where they fit.** Reads are drawn up to a width and a read count you set in
  Display (*Reads up to*, *Max reads*); wider than that, the track says so and shows
  coverage only.
- **Marks on reads.** Mismatches, insertions and gaps (deletions and splices) show at any
  zoom, with sizes set in Display > Marks on reads.

Build or rebuild the helpers by hand:

```bash
rust/build.sh                    # into this folder's .venv (needs https://rustup.rs)
rust/build.sh /path/to/python    # into another Python
```

Run it again after changing `rust/src`; `GenomeBrowser.py` also rebuilds them when the Python
side needs a newer version. More in [rust/README.md](rust/README.md).

## Edit gene models

Adding a GFF3 or GTF asks whether to also open it for editing (or right-click the track:
**Edit gene models**). A working copy (`<name>.curated.gff3`) opens as a new track under
the original, which stays as it is to compare with: forward genes are amber, reverse genes
blue. The **Gene editor** in the Curate rail shows the selected transcript, its checks,
evidence, exons and history, and a list of every transcript with its status.

### How to curate a gene

1. Load the evidence next to the annotation: RNA-seq BAM, long reads, protein or other
   gene predictions (GFF3 / BED / PAF).
2. Click the transcript. The panel lists what looks wrong (splice sites that are not
   GT-AG / GC-AG / AT-AC, a CDS that is not a whole number of codons, no ATG, no stop, a
   stop inside), and how well it agrees with the evidence: introns seen in reads, exon
   edges shared with the other tracks.
3. Fix the structure. **Suggested fixes** come from the reads: an intron no read shows,
   moved to where the reads splice, or an isoform for a well supported intron no
   transcript uses. Double-click one to apply it. Otherwise:
   - **Alt + drag** (Option on a Mac, or Cmd / Ctrl) an exon edge. It snaps to evidence
     edges nearby (hold Shift as well for a free drag).
   - Right-click a read or feature on another track: new gene, add as isoform, or have the
     selected exon take its 5′ end, 3′ end or both ends.
   - Right-click the transcript: Exon (add, delete, split, merge), CDS (predict the
     longest ORF, start / end here, remove), Transcript, Change annotation type, Copy
     sequence.
4. Check the protein (Copy sequence > Protein) against a database when in doubt.
5. Record it: **Information editor** (Alt+E) for name, symbol, description, status,
   comments, cross-references and GO terms. Then **Approve and next** (Alt+A).

Undo goes back step by step; the gene's **History** reverts it to any earlier version.

| Keys | |
| --- | --- |
| Cmd/Ctrl+Z, Alt+Z, Shift+Cmd/Ctrl+Z | Undo, redo |
| Cmd/Ctrl+S | Save the curated GFF3 |
| [ ] and { } | Previous / next exon edge, previous / next transcript |
| Alt+J, Alt+Shift+J, Alt+K | Next gene, previous gene, next gene to look at |
| Alt+A, Alt+E | Approve and next, Information editor |
| Alt+G, Alt+N, Alt+C | New gene, new transcript, copy transcript |
| Alt+R, Del | Rename, delete transcript |
| Alt+X, Alt+D, Alt+I, Alt+P | Add exon, delete exon, split exon, predict CDS |

The curated file is saved when the window closes or the track is removed. Genes you did
not touch are written back line for line. Every edit is also added to
`<name>.curated.gff3.journal`, so unsaved edits come back after a crash and undo reaches
past a save or a restart. Features GenomeBrowser writes carry `GenomeBrowser` in the GFF3 source
column (files written by GenomeFlow say `GenomeFlow`; both read the same).

## Curate as a team

GenomeBrowser keeps every version of a curated annotation with **genome_vcs**, a version
control engine made for gene models (no git, no server, no account; see
`genome_vcs/SPEC.md`). Its history lives in `<file>.gvcs` beside the annotation, and the
team shares one more copy in a folder everyone reaches (a network drive, Dropbox, even a
USB stick).

- Trust-based: no passwords. Each curator works under a name a manager gives out; a
  manager is a curator who can also give out names and confirm genes.
- Curators take blocks of genes themselves (the manager sets the block size, e.g. 300
  genes). Anyone may change any gene; a change in someone else's block asks for a short
  note.
- **Sync** shares your work and gets everyone else's, gene by gene. When two curators
  changed a gene differently, both versions are kept ("Two versions") until the two of
  them settle it; a manager has the last word.
- History models on the track show who changed what, and any version can be restored.

## Files GenomeBrowser writes

All beside the data, never inside the GenomeBrowser folder:

| File | Made by |
| --- | --- |
| `<reference>_browser.rvgb` | the browser session (tracks, place, bookmarks) |
| `<reference>.fai` | indexing the reference |
| `<name>.sorted.bam`, `.bai` | converting a SAM or CRAM (asked first) |
| `<bam stem>_rv.bw` | Show coverage on a BAM |
| `<bam stem>_rv.junctions.bed` | Show coverage on an RNA-seq BAM |
| `<name>.curated.gff3`, `.journal` | Edit gene models |
| `<file>.gvcs`, `<shared>.team/` | version history and team curation |
| `<bam stem>_<chrom>_<start>-<end>_insertions.fa` | Extract insertion sequences |

Parsed annotation caches go to the user cache folder (`~/Library/Caches/GenomeBrowser` on
macOS, `~/.cache/genomebrowser` on Linux, `%LOCALAPPDATA%\GenomeBrowser\Cache` on Windows).

## Settings and environment variables

Window layout, recent sessions, Display choices and team names are kept in the Qt
settings of the app (on macOS `~/Library/Preferences/com.tetrimmer.GenomeBrowser.plist`).

| Variable | Default | Effect |
| --- | --- | --- |
| `GENOMEBROWSER_PLAIN=1` | off | macOS: start in the terminal instead of through the app bundle |
| `GENOMEBROWSER_QUIET_QT=0` | 1 | Show Qt's own messages |
| `GENOMEBROWSER_READ_WORKERS` | 5 | Threads that decode reads (3 is a good choice on most Macs) |
| `GENOMEBROWSER_CACHE_DIR` | user cache folder | Where parsed annotations are cached |
| `GENOMEBROWSER_GPU_RECTS=1` | off | Experimental GPU drawing of read rectangles |

The old `GENOMEFLOW_…` names still work.

## Coming from GenomeFlow

GenomeBrowser was called GenomeFlow until November 2026. Nothing you made with it needs to be
converted:

- **Settings**: the first time GenomeBrowser starts, it copies your GenomeFlow settings (recent
  sessions, open tabs, Display choices, team name) into its own. GenomeFlow's settings
  are left in place.
- **Sessions** (`.rvgb`), curated GFF3 files, journals, `.gvcs` histories, team folders,
  coverage bigWigs and junction BED files all open as before.
- **Environment variables**: `GENOMEFLOW_…` names are still read when the `GENOMEBROWSER_…` one
  is not set.
- **Rust helpers**: the module is now `genomebrowser_rs`. `GenomeBrowser.py` builds it into the
  `.venv` on the first start after the rename (Rust must be installed). The old
  `genomeflow_rs` can be removed with `.venv/bin/pip uninstall genomeflow_rs`.
- **Code**: the Python package is now `genomebrowser` (`from genomebrowser.widgets import …`). The
  launcher is `GenomeBrowser.py`, the console command `genomebrowser`.

## Project layout

```
GenomeBrowser.py            launcher: picks a working Python, builds the Rust helpers, starts the app
GenomeBrowser.command       double-click launcher for macOS Finder
genomebrowser/
  app.py               QApplication, window manager, opening files
  cli.py               command line (`genomebrowser [genome.fa | session.rvgb]`)
  backends/            files and data, no drawing
    genome_tracks.py   every track type, BAM reading through genomebrowser_rs, sessions
    gene_models.py     GFF3/GTF gene models, edits, checks, journal
    gff_features.py    annotation parsing and feature colours
    bigwig_io.py       bigWig reader and writer
    rvmap.py           RepeatViewer .rvmap reader
    te_classes.py      TE classes and colours shared with RepeatViewer
    samtools_cli.py    SAM/CRAM to sorted BAM
    parse_cache.py     cache of parsed annotation files
  widgets/             the window
    genome_browser_window.py  tabs, split view, menus
    contig_view.py     the browser view (from RepeatViewer's contig view)
    genome_tracks_view.py     drawing the tracks
    genome_navigator.py       the right-hand rail
    gene_editor.py, gene_review.py, team_ui.py   curation
  ui/                  theme, platform helpers, GPU drawing
genome_vcs/            version control for gene models (no Qt; see SPEC.md)
rust/                  genomebrowser_rs: BAM reading, coverage, row packing, painting
tests/                 pytest suite
```

## Test

```bash
.venv/bin/pip install -e ".[dev]"
.venv/bin/pytest
```

The GUI tests need a display or Qt's offscreen platform
(`QT_QPA_PLATFORM=offscreen pytest`); on a headless Linux server Qt also needs the system
EGL/OpenGL libraries (e.g. `libegl1`).

## Credits

GenomeBrowser is written by Jiangzhao Qian. It grew out of the rvmap (Map to Reference) module
and contig view of [RepeatViewer](https://github.com/qjiangzhao/RepeatViewer), by the same
author, and keeps its file formats and TE colours so the two programs work together.
