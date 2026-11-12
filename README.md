# GenomeFlow

A desktop genome browser. Open a reference FASTA, add annotation, alignment and coverage
tracks, and move around with the navigator, bookmarks and sashimi plots. GenomeFlow began
as the Genome Browser of [RepeatViewer](https://github.com/qjiangzhao/RepeatViewer).

## Run

From this folder, in any terminal (the first run sets everything up):

```bash
./GenomeFlow.py                # the genome used last, or asks for a FASTA
./GenomeFlow.py genome.fa      # a reference FASTA
./GenomeFlow.py genome.rvgb    # a saved browser session
./GenomeFlow.py result.rvmap   # a Map to Reference result from RepeatViewer
```

Or double-click `GenomeFlow.command` in Finder.

A session (`<reference>_browser.rvgb`) sits next to the FASTA and keeps the tracks and the
place. Session and `.rvmap` files made by RepeatViewer open unchanged.

## Deep BAM files: the compiled helpers

Reading very deep BAM files (thousands of reads over every base) is limited by Python
itself. `rust/` holds the same work written in Rust, as an optional module the Python
code uses when it is there. The window and every function stay the same, and the reads,
rows and coverage are identical; they just arrive several times sooner and the window
stays responsive meanwhile.

```bash
rust/build.sh        # once; needs Rust (https://rustup.rs)
```

Without it (or with `GENOMEFLOW_RUST=0`) GenomeFlow runs on Python alone, as before.
More in [rust/README.md](rust/README.md).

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
     Change annotation type (coding, pseudogene, ncRNA, tRNA…), Get sequence.
4. Check the protein (Get sequence > Protein) against a database when in doubt.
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

```bash
.venv/bin/pip install -e ".[dev]"
.venv/bin/pytest
```
