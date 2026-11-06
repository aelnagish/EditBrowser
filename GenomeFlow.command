#!/bin/bash
# Double-click in Finder, or run from a terminal. Extra arguments are files to open.
cd "$(dirname "$0")" || exit 1
if [ ! -x .venv/bin/python ]; then
    echo "Setting up GenomeFlow (first run only)…"
    python3 -m venv .venv && .venv/bin/pip install -q -e . || exit 1
fi
exec .venv/bin/python -m genomeflow "$@"
