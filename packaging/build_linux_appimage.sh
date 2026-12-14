#!/bin/bash
# Pack EditBrowser for Linux as one AppImage: dist/EditBrowser-<version>-x86_64.AppImage
#   packaging/build_linux_appimage.sh [python]   (python with editbrowser_rs built)
set -euo pipefail
cd "$(dirname "$0")/.."
py="${1:-.venv/bin/python}"
"$py" -c "import editbrowser_rs" || { echo "Build the Rust helpers first (rust/build.sh)." >&2; exit 1; }
"$py" -m pip install -q --upgrade "pyinstaller>=6.10"
rm -rf dist/EditBrowser build/pyinstaller build/AppDir
"$py" -m PyInstaller --noconfirm --clean --distpath dist --workpath build/pyinstaller \
  packaging/editbrowser.spec
QT_QPA_PLATFORM=offscreen dist/EditBrowser/EditBrowser --check

ver=$("$py" -c "import editbrowser; print(editbrowser.__version__)")
app=build/AppDir
mkdir -p "$app/usr/bin"
cp -R dist/EditBrowser/. "$app/usr/bin/"
cp editbrowser/assets/app_icon/editbrowser_256.png "$app/editbrowser.png"
cat > "$app/editbrowser.desktop" <<DESKTOP
[Desktop Entry]
Type=Application
Name=EditBrowser
Comment=Genome browser and gene model editor
Exec=EditBrowser %f
Icon=editbrowser
Categories=Science;Biology;
Terminal=false
DESKTOP
cat > "$app/AppRun" <<'APPRUN'
#!/bin/sh
here="$(dirname "$(readlink -f "$0")")"
exec "$here/usr/bin/EditBrowser" "$@"
APPRUN
chmod -R a+rX "$app"
chmod a+rx "$app/AppRun"
tool=build/appimagetool-x86_64.AppImage
if [ ! -x "$tool" ]; then
  curl -fsSL -o "$tool" \
    https://github.com/AppImage/appimagetool/releases/download/continuous/appimagetool-x86_64.AppImage
  chmod +x "$tool"
fi
out="dist/EditBrowser-$ver-x86_64.AppImage"
ARCH=x86_64 APPIMAGE_EXTRACT_AND_RUN=1 "$tool" "$app" "$out"
# the newest glibc any packed library asks for: 2.34 or older runs on Rocky / RHEL 9
need=$(find "$app" -name "*.so*" -type f -exec objdump -T {} + 2>/dev/null \
       | grep -o 'GLIBC_[0-9.]*' | sort -uV | tail -1)
echo "Newest glibc needed: $need"
du -sh "$out"
echo "Done: $out"
