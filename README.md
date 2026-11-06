# LocusViewer

A desktop genome browser. Open a reference FASTA, add annotation, alignment and coverage
tracks, and move around with the navigator, bookmarks and sashimi plots. LocusViewer began
as the Genome Browser of [RepeatViewer](https://github.com/qjiangzhao/RepeatViewer).

## Install

```bash
python3 -m venv .venv
.venv/bin/pip install -e ".[dev]"
```

## Run

```bash
.venv/bin/locusviewer                # the genome used last, or asks for a FASTA
.venv/bin/locusviewer genome.fa      # a reference FASTA
.venv/bin/locusviewer genome.rvgb    # a saved browser session
.venv/bin/locusviewer result.rvmap   # a Map to Reference result from RepeatViewer
```

A session (`<reference>_browser.rvgb`) sits next to the FASTA and keeps the tracks and the
place. Session and `.rvmap` files made by RepeatViewer open unchanged.

## Test

```bash
.venv/bin/pytest
```
