# GenomeFlow

A desktop genome browser. Open a reference FASTA, add annotation, alignment and coverage
tracks, and move around with the navigator and bookmarks. GenomeFlow began
as the Genome Browser of [RepeatViewer](https://github.com/qjiangzhao/RepeatViewer).

This is a fork of [qjiangzhao/genomebrowser](https://github.com/qjiangzhao/genomebrowser).

## Install

GenomeFlow needs Python ≥ 3.10, PySide6 ≥ 6.6, numpy, pysam and its compiled Rust
helpers (`genomeflow_rs`, built from `rust/`; Rust from https://rustup.rs). Install it in
its own environment, not in conda `base`:

```bash
git clone https://github.com/aelnagish/GenomeFlow.git
cd GenomeFlow
conda create -y -n genomeflow python=3.12
conda activate genomeflow
pip install -e ".[dev]"
rust/build.sh "$(which python)"
python GenomeFlow.py
```

Without conda, just run `./GenomeFlow.py`: it makes a `.venv` here and builds the Rust
helpers into it on the first run.

> **macOS: conda `base` crash.** Started from a conda `base` with Python 3.14 and
> PySide6 6.11, GenomeFlow quit at once with `zsh: trace trap` and no other message
> (it mutes Qt's own messages). The Python 3.12 environment above runs normally. To see
> Qt's messages when debugging a start-up problem:
>
> ```bash
> GENOMEFLOW_PLAIN=1 GENOMEFLOW_QUIET_QT=0 python -X faulthandler GenomeFlow.py
> ```
>
> `GENOMEFLOW_PLAIN=1` starts it in the terminal instead of through the macOS app
> bundle, so errors print there.

## Run

From this folder, with the environment active (or in any terminal: if this Python lacks
the libraries or the Rust helpers, GenomeFlow starts with the `.venv` here instead,
setting it up on the first run):

```bash
./GenomeFlow.py                # the genome used last, or asks for a FASTA
./GenomeFlow.py genome.fa      # a reference FASTA
./GenomeFlow.py genome.rvgb    # a saved browser session
./GenomeFlow.py result.rvmap   # a Map to Reference result from RepeatViewer
```

Or double-click `GenomeFlow.command` in Finder.

A session (`<reference>_browser.rvgb`) sits next to the FASTA and keeps the tracks and the
place. Session and `.rvmap` files made by RepeatViewer open unchanged.

## Tabs and split view

Every genome opens as a tab of the same window (`Csat_v2 | Ccart_v1`), each with its own
session: tracks, place and bookmarks. The tabs, and how they were split, come back next time.

- **Sessions** (navigator rail): click a recent session to open it in place of the genome
  in front; middle-click opens it in a new tab; right-click offers *Open*, *Open in new
  tab* and *Open to the side*.
- **Split view**: View > Split into two sides (Ctrl+\\), or right-click a tab > Move to a
  new side. The side whose tab title is bold is the one the menus act on; click into a side to
  use it. View > Link navigation of the two sides makes zooming or scrolling one side take
  the other to the same place (same sequence name), e.g. two assemblies, or CroSat arrays
  next to methylation calls.
- **Memory**: a tab hidden for 10 minutes is unloaded (its title turns grey) and loads
  again from its session when shown. Tabs still loading or computing coverage are kept.
  View > Unload hidden tabs now frees them at once; right-click a tab > Unload from memory
  for one. Switch it off in View.

## Deep BAM files: the compiled helpers

Reading BAM files is done in Rust (`rust/`, module `genomeflow_rs`), so even very deep
files (thousands of reads over every base) stay fast and the window stays responsive:
reading and sampling the reads, laying them out in rows, finding mismatches and building
the coverage bigWig. GenomeFlow does not start without them; there is no slower Python
copy. SAM and CRAM files are converted once (GenomeFlow asks first) to a sorted,
indexed BAM beside them, `<name>.sorted.bam`, and read the same way. A BAM of the same
name already in the folder (`<name>.sorted.bam` or `<name>.bam`) is opened instead.

```bash
rust/build.sh                    # into this folder's .venv (needs https://rustup.rs)
rust/build.sh /path/to/python    # into another Python
```

Run it again after changing `rust/src`. More in [rust/README.md](rust/README.md).

## Edit gene models

Adding a GFF3 or GTF asks whether to also open it for editing (or right-click the track:
**Edit gene models**). A working copy (`<name>.curated.gff3`) opens as a new track under
the original, which stays as it is to compare with: forward genes are amber, reverse genes
blue. A panel beside the view has two tabs: **Selected** (the transcript, its checks,
evidence, exons and history) and **Annotations** (every transcript, filtered by name or
status, with how many are approved).

### How to curate a gene

1. Load the evidence next to the annotation: RNA-seq BAM, long reads, protein or other
   gene predictions (GFF3 / BED / PAF).
2. Click the transcript. The panel lists what looks wrong (splice sites that are not
   GT-AG / GC-AG / AT-AC, a CDS that is not a whole number of codons, no ATG, no stop, a
   stop inside), and how well it agrees with the evidence: introns seen in reads, exon
   edges shared with the other tracks (green bars on the selected transcript).
3. Fix the structure. **Suggested fixes** come from the reads: an intron no read shows,
   moved to where the reads splice, or an isoform for a well supported intron no
   transcript uses. Double-click one to apply it. Otherwise:
   - **Alt + drag** (Option on a Mac, or Cmd / Ctrl) an exon edge. It snaps to evidence
     edges nearby (hold Shift as well for a free drag); the position and splice bases show.
   - Right-click a read or feature on another track: new gene, add as isoform, or have the
     selected exon take its 5′ end, 3′ end or both ends.
   - Right-click the transcript: Exon (add, delete, **Split exon** at the best GT…AG near
     the click, merge), CDS (predict the longest ORF, start / end here, remove), Transcript,
     Change annotation type (coding, pseudogene, ncRNA, tRNA…), Copy sequence.
4. Check the protein (Copy sequence > Protein) against a database when in doubt.
5. Record it: **Information editor** (Alt+E) for name, symbol, description, status,
   comments (with standard ones), cross-references and GO terms. Then **Approve and next**
   (Alt+A) moves on to the next transcript.

Undo goes back step by step; the gene's **History** reverts it to any earlier version.
**Next gene to look at** (Alt+K) jumps to the next gene that a check flags.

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

More in the **Genes** menu: **Paste GFF3 / GTF**;
**Export this region**; **Split for a team** and **Merge team parts** (overlapping genes
stay in one part; a place changed in two parts goes to `<merged>.conflict`).

The curated file is saved when the window closes or the track is removed. Genes you did
not touch are written back line for line. Every edit is also added to
`<name>.curated.gff3.journal` with the time and the genes before and after it: unsaved
edits come back after a crash, and undo reaches past a save or a restart.

## Curate as a team

GenomeFlow keeps every version of a curated annotation with **genome_vcs**, a version
control engine made for gene models (no git, no server, no account; see
`genome_vcs/SPEC.md`). Its history lives in `<file>.gvcs` beside the annotation. The team
shares one more `.gvcs` file, the *shared copy*, in a folder everyone reaches (a network
drive, Dropbox, even a USB stick). The **Team** menu (also in the sidebar's Team section):

1. **Start a team project** (the first curator, once): your name, then a folder for the
   shared copy. You work on your own branch, `curator/<name>`.
2. **Join a team** (everyone else, once): pick the shared copy (`*.team.gvcs`) and a
   folder for your copy; the annotation opens for editing on your own branch.
3. Edit genes, then **Save as commit** and **Share my work**.
4. **Get others' work**: pick a colleague's branch; it is merged gene by gene, and
   transcript by transcript when you both edited different transcripts of one gene. A
   gene you both changed differently is a conflict: **Resolve conflicts** shows what each
   of you changed and lets you keep yours, theirs, or the version before both.
5. **What did I change?**, **History** (undo a commit, restore an older version) and
   **History of this gene**.

## Test

In the environment from **Install**:

```bash
pytest
```

With a plain venv: `.venv/bin/pip install -e ".[dev]"` then `.venv/bin/pytest`. The GUI
tests need a display or Qt's offscreen platform (`QT_QPA_PLATFORM=offscreen pytest`); on a
headless Linux server Qt also needs the system EGL/OpenGL libraries (e.g. `libegl1`).
