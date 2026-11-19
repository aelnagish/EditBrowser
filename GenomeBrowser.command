#!/bin/bash
# Double-click in Finder.
exec "$(dirname "$0")/GenomeBrowser.py" "$@"
