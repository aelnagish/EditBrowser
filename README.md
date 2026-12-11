# EditBrowser

EditBrowser is a desktop genome browser and gene-model editor for very large data: a
reference genome, its annotation, and many deep BAM files at once. It opens a reference
FASTA, adds annotation, alignment, coverage, variant and repeat tracks, lets you move
around quickly even through BAM files with thousands of reads over every base, and lets
one curator or a whole team fix gene models by hand.

EditBrowser is written in Python with Qt (PySide6). Everything that touches the reads of a
BAM file runs in compiled Rust, so it stays fast on very deep data.

- [Where EditBrowser comes from](#where-editbrowser-comes-from)
- [Install](#install)
- [Run](#run)
- [What you can open](#what-you-can-open)
- [Moving around](#moving-around)
- [Tabs and split view](#tabs-and-split-view)
- [Deep BAM files and the Rust helpers](#deep-bam-files-and-the-rust-helpers)
- [Edit gene models](#edit-gene-models)
- [Curate as a team](#curate-as-a-team)
- [Files EditBrowser writes](#files-editbrowser-writes)
- [Settings and environment variables](#settings-and-environment-variables)
- [Coming from GenomeBrowser or GenomeFlow](#coming-from-genomebrowser-or-genomeflow)
- [Project layout](#project-layout)
- [Test](#test)
- [Credits](#credits)

## Where EditBrowser comes from

EditBrowser is derived from the **rvmap module of
[RepeatViewer](https://github.com/qjiangzhao/RepeatViewer)**, a desktop toolkit for
repeat and transposable element (TE) analysis. 

**rvmap module** was developed by [Abdullah EI-nagish](https://github.com/aelnagish)

### The rvmap module in RepeatViewer

RepeatViewer's *Map to Reference* tool (**Tools → Mapping**) places reads, contigs or
repeat copies on a reference with minimap2 or HISAT2 and shows where they differ, It is built from three parts:

| RepeatViewer part | What it does |
| --- | --- |
| `repeatviewer/backends/map_reference.py` | Runs the mapper, parses PAF and SAM in pure Python, builds the consensus, the variants and the lift-over of every reference feature (intact, changed, partial, lost, not covered) |
| the `.rvmap` file (`repeatviewer-map` format) | A JSON snapshot of one mapping run: reference, placed sequences, coverage, consensus, variants and feature states |
| `repeatviewer/widgets/contig_view.py` | The **contig view** that draws an `.rvmap`: the reference with its annotations on top, then the consensus, coverage and reference bases, then every placed sequence with its differences marked, and four tables (Sequences, Features, Variants, Not used) |

Around the contig view RepeatViewer also has a read-only genome browser for SAM, BAM,
CRAM, GFF, GTF and BED, with indexed BAM files read window by window in background
threads.

### How the rvmap viewer became EditBrowser

The contig view turned out to be a good genome browser in its own right, and it was
growing faster than the rest of RepeatViewer. On 6 November 2026 it was split out of
RepeatViewer into its own program.

### What EditBrowser added

Everything after the split was written for EditBrowser:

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

What EditBrowser does **not** do is map reads. Use RepeatViewer's Mapping tool (or any
mapper) to make the BAM, then open it here.

## Install

EditBrowser needs Python 3.10 or newer, PySide6 6.6 or newer, numpy, pysam, and its compiled
Rust helpers (`editbrowser_rs`, built from `rust/` with Rust from https://rustup.rs).

### The simple way

```bash
git clone https://github.com/qjiangzhao/editbrowser.git
cd editbrowser
./EditBrowser.py
```

On the first run `EditBrowser.py` makes a `.venv` in this folder, installs the libraries
into it and builds the Rust helpers there (a few minutes, once). After that it starts in
a second or two. Install Rust first if you do not have it:

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
```

### With conda

Use an environment of its own, not conda `base`:

```bash
conda create -y -n editbrowser python=3.12
conda activate editbrowser
pip install -e ".[dev]"
rust/build.sh "$(which python)"
python EditBrowser.py
```

> **Apple silicon Macs.** Build the Rust helpers for a native (arm64) Python. An Intel
> conda Python running under Rosetta works but is much slower; `EditBrowser.py` then hands
> over to the native `.venv` by itself.
>
> **macOS: conda `base` crash.** Started from a conda `base` with Python 3.14 and
> PySide6 6.11, the app quit at once with `zsh: trace trap` and no other message (it
> mutes Qt's own messages). The Python 3.12 environment above runs normally. To see Qt's
> messages when a start-up goes wrong:
>
> ```bash
> EDITBROWSER_PLAIN=1 EDITBROWSER_QUIET_QT=0 python -X faulthandler EditBrowser.py
> ```

## Run

From this folder, in any terminal (if the current Python lacks the libraries or the Rust
helpers, EditBrowser starts with the `.venv` here instead):

```bash
./EditBrowser.py                  # the genome used last, or asks for a FASTA
./EditBrowser.py genome.fa        # a reference FASTA (.fa, .fasta, .fna, gzipped too)
./EditBrowser.py genome.rvgb      # a saved browser session
```

Or double-click `EditBrowser.command` in Finder. On macOS EditBrowser starts through a small
app bundle it keeps in `.app/EditBrowser.app`, so it comes to the front at once and pinch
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
| Alignments | BAM (sorted, `.bai` or `.csi`) | Read in Rust. SAM and CRAM are converted once to `<name>.sorted.bam` (EditBrowser asks first) |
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

Reading BAM files is done in Rust (`rust/`, Python module `editbrowser_rs`): reading and
sampling the reads (BGZF inflated in parallel), laying them out in rows, finding
mismatches, building the coverage bigWig and painting the read bars. So even BAM files
of more than 10,000x depth scroll smoothly. EditBrowser does not start without the helpers;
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

Run it again after changing `rust/src`; `EditBrowser.py` also rebuilds them when the Python
side needs a newer version. More in [rust/README.md](rust/README.md).

## Edit gene models

Adding a GFF3 or GTF asks whether to also open it for editing (or right-click the track:
**Edit gene models**). A working copy (`<name>.gb_curated.gff3`; older copies `<name>.curated.gff3`) opens as a new track under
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
a table in `<name>.gb_curated.gff3_history_db.sqlite`, so unsaved edits come back after a crash and undo reaches
past a save or a restart. Features EditBrowser writes carry `EditBrowser` in the GFF3 source
column (files written before the renames say `GenomeBrowser` or `GenomeFlow`; all read the same).

## Curate as a team

EditBrowser keeps every version of a curated annotation with **genome_vcs**, a version
control engine made for gene models (no git, no server, no account; see
`genome_vcs/SPEC.md`). Its history lives in `<file>_history_db.sqlite` (formerly `<file>.gvcs`, renamed when opened) beside the annotation, and the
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

## Files EditBrowser writes

All beside the data, never inside the EditBrowser folder:

| File | Made by |
| --- | --- |
| `<reference>_browser.rvgb` | the browser session (tracks, place, bookmarks) |
| `<reference>.fai` | indexing the reference |
| `<name>.sorted.bam`, `.bai` | converting a SAM or CRAM (asked first) |
| `<bam stem>_rv.bw` | Show coverage on a BAM |
| `<bam stem>_rv.junctions.bed` | Show coverage on an RNA-seq BAM |
| `<name>.gb_curated.gff3` (old: `.curated.gff3`) | Edit gene models |
| `<file>_history_db.sqlite`, `<team>_team_history_db.sqlite` (old: `.gvcs`, `.team.gvcs`) | version history and team curation |
| `<bam stem>_<chrom>_<start>-<end>_insertions.fa` | Extract insertion sequences |

Parsed annotation caches go to the user cache folder (`~/Library/Caches/EditBrowser` on
macOS, `~/.cache/editbrowser` on Linux, `%LOCALAPPDATA%\EditBrowser\Cache` on Windows).

## Settings and environment variables

Window layout, recent sessions, Display choices and team names are kept in the Qt
settings of the app (on macOS `~/Library/Preferences/com.tetrimmer.EditBrowser.plist`).

| Variable | Default | Effect |
| --- | --- | --- |
| `EDITBROWSER_PLAIN=1` | off | macOS: start in the terminal instead of through the app bundle |
| `EDITBROWSER_QUIET_QT=0` | 1 | Show Qt's own messages |
| `EDITBROWSER_READ_WORKERS` | 5 | Threads that decode reads (3 is a good choice on most Macs) |
| `EDITBROWSER_CACHE_DIR` | user cache folder | Where parsed annotations are cached |
| `EDITBROWSER_GPU_RECTS=1` | off | Experimental GPU drawing of read rectangles |

The old `GENOMEBROWSER_…` and `GENOMEFLOW_…` names still work.

## Coming from GenomeBrowser or GenomeFlow

EditBrowser was called GenomeBrowser until December 2026, and GenomeFlow before November
2026. Nothing you made with them needs to be converted:

- **Settings**: the first time EditBrowser starts, it copies your GenomeBrowser settings
  (or, without those, your GenomeFlow settings: recent sessions, open tabs, Display
  choices, team name) into its own. The old settings are left in place.
- **Folders**: `Documents/GenomeBrowser/Online sessions`, `Documents/GenomeBrowser teams`
  and the GenomeBrowser web cache keep being used until an EditBrowser one exists.
- **Sessions** (`.rvgb`), curated GFF3 files, journals, `_history_db.sqlite` histories, team folders,
  coverage bigWigs and junction BED files all open as before.
- **Environment variables**: `GENOMEBROWSER_…` and `GENOMEFLOW_…` names are still read when
  the `EDITBROWSER_…` one is not set.
- **Rust helpers**: the module is now `editbrowser_rs`. `EditBrowser.py` builds it into the
  `.venv` on the first start after the rename (Rust must be installed). The old modules
  can be removed with `.venv/bin/pip uninstall genomebrowser genomebrowser_rs genomeflow_rs`.
- **Code**: the Python package is now `editbrowser` (`from editbrowser.widgets import …`). The
  launcher is `EditBrowser.py`, the console command `editbrowser`.

## Project layout

```
EditBrowser.py            launcher: picks a working Python, builds the Rust helpers, starts the app
EditBrowser.command       double-click launcher for macOS Finder
editbrowser/
  app.py               QApplication, window manager, opening files
  cli.py               command line (`editbrowser [genome.fa | session.rvgb]`)
  backends/            files and data, no drawing
    genome_tracks.py   every track type, BAM reading through editbrowser_rs, sessions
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
rust/                  editbrowser_rs: BAM reading, coverage, row packing, painting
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

EditBrowser is written by Jiangzhao Qian and [Abdullah EI-nagish](https://github.com/aelnagish). It grew out of the rvmap (Map to Reference) module
and contig view of [RepeatViewer](https://github.com/qjiangzhao/RepeatViewer).
