"""Sort / index / convert SAM·BAM using pysam (macOS / Linux) or bundled samtools (Windows).

Windows ships the Win-NGS UCRT64 samtools 1.23.1 bundle under
``genomeflow/assets/samtools/win64/``. Unix uses pysam's htslib — no separate
``samtools`` install is required there.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from genomeflow.backends.genome_tracks import (
    BAM_SUFFIXES,
    SAM_SUFFIXES,
    TrackError,
    bam_index_path,
    pysam_available,
)

# Win-NGS unofficial Windows bundle (MIT/Expat samtools + MSYS2 runtime DLLs).
_WIN_BUNDLE = Path(__file__).resolve().parent.parent / "assets" / "samtools" / "win64"
_WIN_EXE = _WIN_BUNDLE / "samtools.exe"


def windows_samtools() -> Path | None:
    """Path to the bundled ``samtools.exe`` on Windows, else ``None``."""
    if sys.platform != "win32":
        return None
    return _WIN_EXE if _WIN_EXE.is_file() else None


def backend_name() -> str:
    if sys.platform == "win32":
        return "samtools (bundled)" if windows_samtools() else "samtools (missing)"
    return "pysam" if pysam_available() else "unavailable"


def _run_samtools(args: list[str], *, cwd: Path | None = None) -> None:
    exe = windows_samtools()
    if exe is None:
        raise TrackError("Bundled samtools.exe is missing from the GenomeFlow package.")
    env = os.environ.copy()
    # DLLs sit next to the exe
    env["PATH"] = str(exe.parent) + os.pathsep + env.get("PATH", "")
    try:
        subprocess.run([str(exe), *args], check=True, cwd=str(cwd) if cwd else None,
                       capture_output=True, text=True, env=env)
    except FileNotFoundError as exc:
        raise TrackError(f"Cannot run samtools: {exc}") from exc
    except subprocess.CalledProcessError as exc:
        err = (exc.stderr or exc.stdout or "").strip() or str(exc)
        raise TrackError(f"samtools {' '.join(args[:2])} failed: {err}") from exc


def _pysam_call(fn_name: str, args: list[str]) -> None:
    import pysam

    fn = getattr(pysam, fn_name)
    try:
        # catch_stdout avoids dumping htslib chatter into the terminal
        fn(*args, catch_stdout=True)
    except TypeError:
        fn(*args)
    except Exception as exc:  # noqa: BLE001 - pysam raises assorted errors
        raise TrackError(f"pysam {fn_name} failed: {exc}") from exc


def convert_to_bam(path: Path, out: Path | None = None) -> Path:
    """SAM → BAM. Writes ``out`` or ``<name>.bam`` next to the input."""
    path = Path(path)
    if out is None:
        stem = path.name[:-3] if path.name.lower().endswith(".gz") else path.stem
        if stem.lower().endswith(".sam"):
            stem = stem[:-4]
        out = path.with_name(stem + ".bam")
    out = Path(out)
    if sys.platform == "win32":
        _run_samtools(["view", "-b", "-o", str(out), str(path)])
    else:
        if not pysam_available():
            raise TrackError("pysam is required to convert SAM on macOS / Linux.")
        # pysam.view ignores ``-o`` and returns BAM bytes; write them ourselves
        import pysam

        try:
            data = pysam.view("-b", str(path), catch_stdout=True)
        except TypeError:
            data = pysam.view("-b", str(path))
        except Exception as exc:  # noqa: BLE001
            raise TrackError(f"pysam view failed: {exc}") from exc
        if not isinstance(data, (bytes, bytearray)) or not data:
            raise TrackError(f"pysam view produced no BAM for {path.name}.")
        out.write_bytes(bytes(data))
    if not out.is_file():
        raise TrackError(f"Failed to write BAM: {out}")
    return out


def sort_bam(path: Path, out: Path | None = None) -> Path:
    """Coordinate-sort a BAM (or SAM). Default output: ``<stem>.sorted.bam``."""
    path = Path(path)
    if out is None:
        stem = path.name
        for suf in (".sam.gz", ".bam", ".sam", ".cram"):
            if stem.lower().endswith(suf):
                stem = stem[: -len(suf)]
                break
        out = path.with_name(stem + ".sorted.bam")
    out = Path(out)
    if sys.platform == "win32":
        _run_samtools(["sort", "-o", str(out), str(path)])
    else:
        if not pysam_available():
            raise TrackError("pysam is required to sort alignments on macOS / Linux.")
        _pysam_call("sort", ["-o", str(out), str(path)])
    return out


def index_bam(path: Path) -> Path:
    """Build ``.bai`` (or CSI) beside ``path``. Returns the BAM path."""
    path = Path(path)
    if path.suffix.lower() not in (".bam", ".cram"):
        raise TrackError(f"{path.name}: index needs a BAM or CRAM file.")
    if sys.platform == "win32":
        _run_samtools(["index", str(path)])
    else:
        if not pysam_available():
            raise TrackError("pysam is required to index BAM on macOS / Linux.")
        try:
            import pysam

            pysam.index(str(path))
        except Exception as exc:  # noqa: BLE001
            raise TrackError(f"pysam index failed: {exc}") from exc
    if bam_index_path(path) is None:
        raise TrackError(f"Index was not created for {path.name}.")
    return path


def _header_sorted_coordinate(path: Path) -> bool:
    """True when the BAM HD-SO tag says coordinate (safe to index without re-sort)."""
    path = Path(path)
    if sys.platform != "win32" and pysam_available():
        import pysam

        mode = "rc" if path.suffix.lower() == ".cram" else "rb"
        try:
            with pysam.AlignmentFile(str(path), mode) as bam:
                return (bam.header.to_dict().get("HD") or {}).get("SO") == "coordinate"
        except Exception:  # noqa: BLE001
            return False
    # Windows / no pysam: ask samtools for the header
    exe = windows_samtools()
    if exe is None:
        return False
    env = os.environ.copy()
    env["PATH"] = str(exe.parent) + os.pathsep + env.get("PATH", "")
    try:
        proc = subprocess.run([str(exe), "view", "-H", str(path)], check=True,
                              capture_output=True, text=True, env=env)
    except (OSError, subprocess.CalledProcessError):
        return False
    for line in proc.stdout.splitlines():
        if line.startswith("@HD") and "SO:coordinate" in line:
            return True
    return False


def ensure_indexed_bam(path: Path, progress=None) -> Path:
    """Make ``path`` openable as an indexed BAM: convert / sort / index as needed.

    Returns the BAM that should be opened (may be a new ``.sorted.bam`` beside the
    input). Already-indexed BAMs are returned unchanged.

    ``progress`` is an optional ``callable(str)`` status line (Convert / Sort / Index).
    Unsorted SAM/BAM (header ``SO`` not ``coordinate``) is coordinate-sorted first.
    """
    def tick(msg: str) -> None:
        if progress is not None:
            progress(msg)

    path = Path(path)
    kind = path.suffix.lower()
    name = path.name.lower()
    if name.endswith(SAM_SUFFIXES) or kind in {".sam"} or name.endswith(".sam.gz"):
        tick("Converting SAM to BAM…")
        bam = convert_to_bam(path)
        return ensure_indexed_bam(bam, progress=progress)
    if path.suffix.lower() not in BAM_SUFFIXES:
        raise TrackError(f"{path.name}: not a SAM/BAM/CRAM file.")
    if bam_index_path(path) is not None:
        # double-check the handle can see it (Windows MemoryBam path has no pysam)
        if sys.platform == "win32" or not pysam_available():
            return path
        import pysam

        mode = "rc" if path.suffix.lower() == ".cram" else "rb"
        try:
            with pysam.AlignmentFile(str(path), mode) as bam:
                if bam.has_index():
                    return path
        except Exception:  # noqa: BLE001
            pass
    # no usable index
    if path.suffix.lower() == ".cram":
        # indexing CRAM in place is fine when sorted; sorting CRAM needs a ref —
        # leave a clear message rather than a half-done file
        if _header_sorted_coordinate(path):
            tick("Indexing…")
            return index_bam(path)
        raise TrackError(f"{path.name} has no index. Sort the CRAM with a reference "
                         "FASTA (samtools sort), then index it.")
    if _header_sorted_coordinate(path):
        tick("Indexing…")
        return index_bam(path)
    sorted_bam = path.with_name(
        (path.stem if not path.name.lower().endswith(".bam") else path.stem) + ".sorted.bam")
    # avoid clobbering an existing sorted file that already has an index
    if sorted_bam.is_file() and bam_index_path(sorted_bam) is not None:
        return sorted_bam
    tick("Sorting (not coordinate-sorted)…")
    sort_bam(path, sorted_bam)
    tick("Indexing…")
    return index_bam(sorted_bam)


def needs_index_prep(path: Path) -> bool:
    """True when opening this alignment will need convert/sort/index first."""
    path = Path(path)
    name = path.name.lower()
    if name.endswith(SAM_SUFFIXES) or name.endswith(".sam") or name.endswith(".sam.gz"):
        return True
    if path.suffix.lower() not in BAM_SUFFIXES:
        return False
    if bam_index_path(path) is None:
        return True
    if sys.platform != "win32" and pysam_available():
        import pysam

        mode = "rc" if path.suffix.lower() == ".cram" else "rb"
        try:
            with pysam.AlignmentFile(str(path), mode) as bam:
                return not bam.has_index()
        except Exception:  # noqa: BLE001
            return True
    return False
