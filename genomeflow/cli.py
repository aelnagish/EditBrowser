"""Command line: ``genomeflow [genome.fa | session.rvgb | result.rvmap]``."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from genomeflow import __version__


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="genomeflow", description=__doc__)
    parser.add_argument("file", nargs="?", type=Path,
                        help="reference FASTA, browser session (.rvgb) or mapping result (.rvmap)")
    parser.add_argument("--version", action="version", version=f"GenomeFlow {__version__}")
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)

    from genomeflow.app import run_app

    return run_app(args.file)
