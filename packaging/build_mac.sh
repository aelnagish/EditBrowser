#!/bin/bash
# Pack EditBrowser for macOS: dist/EditBrowser.app and dist/EditBrowser-<version>-macOS-<arch>.dmg
#   packaging/build_mac.sh                 use EditBrowser's own .venv
#   packaging/build_mac.sh /path/to/python use another Python (with editbrowser_rs built)
# The app is built for the Mac it is built on (Apple silicon -> arm64). It is not
# signed: the first time, right-click EditBrowser.app > Open (only for a copy
# downloaded from the internet; a copy built here opens normally).
set -euo pipefail
cd "$(dirname "$0")/.."
py="${1:-.venv/bin/python}"
if [ ! -x "$py" ]; then
  echo "No Python at $py. Start EditBrowser once with ./EditBrowser.py (it makes .venv)," \
       "or pass a Python." >&2
  exit 1
fi
if ! "$py" -c "import editbrowser_rs" 2>/dev/null; then
  echo "The Rust helpers are not built for $py: run rust/build.sh $py first." >&2
  exit 1
fi
echo "== Installing the packer (PyInstaller) and the optional parts"
"$py" -m pip install -q --upgrade "pyinstaller>=6.10"
"$py" -m pip install -q pyhmmer || echo "note: pyhmmer not installed (BUSCO search left out)"
"$py" -m pip install -q pyBigWig || echo "note: pyBigWig not installed (bigWigs written without it)"

echo "== Packing"
rm -rf dist/EditBrowser dist/EditBrowser.app build/pyinstaller
"$py" -m PyInstaller --noconfirm --clean --distpath dist --workpath build/pyinstaller \
  packaging/editbrowser.spec

echo "== Checking the packed app"
QT_QPA_PLATFORM=offscreen dist/EditBrowser.app/Contents/MacOS/EditBrowser --check

ver=$("$py" -c "import editbrowser; print(editbrowser.__version__)")
arch=$(uname -m)
dmg="dist/EditBrowser-$ver-macOS-$arch.dmg"
echo "== Making $dmg"
stage=build/dmg
rm -rf "$stage" "$dmg"
mkdir -p "$stage"
cp -R dist/EditBrowser.app "$stage/"
ln -s /Applications "$stage/Applications"
hdiutil create -quiet -volname "EditBrowser $ver" -srcfolder "$stage" -ov -format UDZO "$dmg"
rm -rf "$stage"
du -sh dist/EditBrowser.app "$dmg"
echo "Done. Open $dmg and drag EditBrowser to Applications."
