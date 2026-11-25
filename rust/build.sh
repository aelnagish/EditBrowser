#!/bin/bash
# Build GenomeBrowser's compiled helpers (genomebrowser_rs) into GenomeBrowser's own .venv.
# Needs the Rust toolchain (https://rustup.rs). Run again after changing rust/src.
#   rust/build.sh            build and install into ../.venv
#   rust/build.sh /path/to/python   install for another Python
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
py="${1:-$here/../.venv/bin/python}"
if [ ! -x "$py" ]; then
  echo "No Python at $py. Start GenomeBrowser once (it makes .venv), or pass a Python." >&2
  exit 1
fi
if ! command -v cargo >/dev/null 2>&1; then
  if [ -x "$HOME/.cargo/bin/cargo" ]; then
    export PATH="$HOME/.cargo/bin:$PATH"
  else
    echo "Rust is not installed. Get it from https://rustup.rs and run this again." >&2
    exit 1
  fi
fi
"$py" -m pip install -q --upgrade "maturin>=1.5,<2"
"$py" -m pip install --force-reinstall --no-deps "$here"
"$py" -c "import genomebrowser_rs as r; print('genomebrowser_rs', r.__version__, 'installed for', __import__('sys').executable)"
