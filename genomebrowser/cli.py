"""Command line: ``genomebrowser [genome.fa | session.rvgb]``."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from genomebrowser import __version__


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="genomebrowser", description=__doc__)
    parser.add_argument("file", nargs="?", type=Path,
                        help="reference FASTA or browser session (.rvgb)")
    parser.add_argument("--version", action="version", version=f"GenomeBrowser {__version__}")
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)

    from genomebrowser.backends.genome_tracks import RUST_MISSING, rust_active

    if not rust_active():                # reads are drawn only through Rust
        print(RUST_MISSING, file=sys.stderr)
        return 1

    from genomebrowser.app import run_app

    return run_app(args.file)
