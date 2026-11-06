#!/usr/bin/env python3
"""Launch GenomeFlow: ``./GenomeFlow.py [genome.fa | session.rvgb | result.rvmap]``.

Works from any shell. When this Python lacks the app's libraries, the project's own
``.venv`` takes over; the first run creates it."""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
_HANDED_OVER = "GENOMEFLOW_LAUNCHED"
_PROBE = "import numpy, PySide6.QtWidgets"


def _works(command: list[str]) -> bool:
    return subprocess.run([*command, "-c", _PROBE], capture_output=True).returncode == 0


def _venv_command() -> list[str]:
    python = ROOT / ".venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    if not python.exists():
        print("Setting up GenomeFlow (first run only, this takes a minute)…", flush=True)
        subprocess.check_call([sys.executable, "-m", "venv", str(ROOT / ".venv")])
        subprocess.check_call([str(python), "-m", "pip", "install", "-q", "-e", str(ROOT)])
    # an Intel Python on an Apple silicon Mac would start the venv's Python as Intel too
    for command in ([str(python)], ["/usr/bin/arch", "-arm64", str(python)]):
        if _works(command):
            return command
    raise SystemExit(f"GenomeFlow's environment does not work. Delete {ROOT / '.venv'} "
                     "and start again.")


if __name__ == "__main__":
    try:
        import numpy  # noqa: F401
        import PySide6.QtWidgets  # noqa: F401
    except ImportError:
        if os.environ.get(_HANDED_OVER):
            raise
        os.environ[_HANDED_OVER] = "1"
        command = _venv_command()
        os.execv(command[0], [*command, str(Path(__file__).resolve()), *sys.argv[1:]])

    from genomeflow.cli import main

    raise SystemExit(main())
