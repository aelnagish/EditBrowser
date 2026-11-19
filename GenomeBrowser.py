#!/usr/bin/env python3
"""Launch GenomeBrowser: ``./GenomeBrowser.py [genome.fa | session.rvgb]``.

Works from any shell. When this Python lacks the app's libraries or its compiled Rust
helpers (``genomebrowser_rs``, which GenomeBrowser cannot run without), the project's own
``.venv`` takes over; the first run creates it and builds the helpers there."""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
_HANDED_OVER = "GENOMEBROWSER_LAUNCHED"
_BUNDLED = "GENOMEBROWSER_BUNDLED"           # set inside the app bundle: do not start it again
_LIBS = "import numpy, PySide6.QtWidgets"
_RUST_API = 2                            # rust/src/lib.rs "API": built again when older
_PROBE = _LIBS + f", genomebrowser_rs; assert genomebrowser_rs.API >= {_RUST_API}"
_RUST_HELP = ("GenomeBrowser needs its Rust helpers and could not build them. Install Rust "
              "from https://rustup.rs, then run rust/build.sh in "
              f"{ROOT} and start GenomeBrowser again.")


def _works(command: list[str], probe: str = _PROBE) -> bool:
    return subprocess.run([*command, "-c", probe], capture_output=True).returncode == 0


def _build_rust(command: list[str]) -> None:
    """Build and install genomebrowser_rs into the .venv (once; needs Rust)."""
    build = ROOT / "rust" / "build.sh"
    if os.name == "nt" or not build.exists():
        raise SystemExit(_RUST_HELP)
    print("Building GenomeBrowser's Rust helpers (first run or after an update, a few "
          "minutes)…", flush=True)
    # [arch -arm64] bash build.sh <python>: the build runs as the venv's Python does
    if subprocess.call([*command[:-1], "/bin/bash", str(build), command[-1]]) \
            or not _works(command):
        raise SystemExit(_RUST_HELP)


def _venv_command() -> list[str]:
    python = ROOT / ".venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    if not python.exists():
        print("Setting up GenomeBrowser (first run only, this takes a minute)…", flush=True)
        subprocess.check_call([sys.executable, "-m", "venv", str(ROOT / ".venv")])
        subprocess.check_call([str(python), "-m", "pip", "install", "-q", "-e", str(ROOT)])
    # an Intel Python on an Apple silicon Mac would start the venv's Python as Intel too
    for command in ([str(python)], ["/usr/bin/arch", "-arm64", str(python)]):
        if _works(command, _LIBS):
            if not _works(command):
                _build_rust(command)
            return command
    raise SystemExit(f"GenomeBrowser's environment does not work. Delete {ROOT / '.venv'} "
                     "and start again.")


def _mac_bundle(python: str) -> Path:
    """A small GenomeBrowser.app (kept in .app/, made once) that runs this script with
    ``python``. Started through it, macOS treats GenomeBrowser as a real app: it comes to
    the front at once, so pinch zoom and menus work without a first click."""
    app = ROOT / ".app" / "GenomeBrowser.app"
    exe = app / "Contents" / "MacOS" / "GenomeBrowser"
    script = (f'#!/bin/sh\nexport {_BUNDLED}=1\n'
              f'exec "{python}" "{Path(__file__).resolve()}" "$@"\n')
    if not exe.exists() or exe.read_text() != script:
        exe.parent.mkdir(parents=True, exist_ok=True)
        (app / "Contents" / "Info.plist").write_text(
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" '
            '"http://www.apple.com/DTDs/PropertyList-1.0.dtd">\n'
            '<plist version="1.0"><dict>'
            "<key>CFBundleExecutable</key><string>GenomeBrowser</string>"
            "<key>CFBundleIdentifier</key><string>io.github.qjiangzhao.genomebrowser</string>"
            "<key>CFBundleName</key><string>GenomeBrowser</string>"
            "<key>CFBundlePackageType</key><string>APPL</string>"
            "<key>NSHighResolutionCapable</key><true/>"
            "</dict></plist>\n")
        exe.write_text(script)
        exe.chmod(0o755)
    return app


def _start_as_mac_app() -> None:
    """macOS: started from Terminal, a plain Python program stays in the background until
    clicked (recent macOS no longer lets it take the front by itself). So start again
    through ``open`` and the app bundle, waiting for it and keeping its messages in this
    terminal; quitting GenomeBrowser returns here as before."""
    if sys.platform != "darwin" or os.environ.get(_BUNDLED) or (os.environ.get("GENOMEBROWSER_PLAIN") or os.environ.get("GENOMEFLOW_PLAIN")):
        return
    try:
        app = _mac_bundle(sys.executable)
    except OSError:
        return                                   # read-only folder: start as before
    args = [str(Path(a).resolve()) if Path(a).exists() else a for a in sys.argv[1:]]
    cmd = ["open", "-W", "-n", str(app)]
    for stream, flag in ((sys.stdout, "--stdout"), (sys.stderr, "--stderr")):
        try:
            if stream.isatty():
                cmd += [flag, os.ttyname(stream.fileno())]
        except (OSError, ValueError):
            pass
    if args:
        cmd += ["--args", *args]
    raise SystemExit(subprocess.call(cmd))


if __name__ == "__main__":
    try:
        import genomebrowser_rs
        import numpy  # noqa: F401
        import PySide6.QtWidgets  # noqa: F401

        if getattr(genomebrowser_rs, "API", 0) < _RUST_API:
            # built from an older rust/: the .venv's copy is built again below
            raise ImportError("genomebrowser_rs is out of date", name="genomebrowser_rs")
    except ImportError as exc:
        if os.environ.get(_HANDED_OVER):
            if exc.name == "genomebrowser_rs":
                raise SystemExit(_RUST_HELP) from None
            raise
        os.environ[_HANDED_OVER] = "1"
        command = _venv_command()
        os.execv(command[0], [*command, str(Path(__file__).resolve()), *sys.argv[1:]])

    _start_as_mac_app()

    from genomebrowser.cli import main

    raise SystemExit(main())
