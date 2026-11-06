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

## Test

```bash
.venv/bin/pip install -e ".[dev]"
.venv/bin/pytest
```
