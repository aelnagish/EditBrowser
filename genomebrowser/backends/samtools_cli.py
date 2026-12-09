"""Sort / index / convert SAM·BAM using pysam (macOS / Linux) or bundled samtools (Windows).

Windows ships the Win-NGS UCRT64 samtools 1.23.1 bundle under
``genomebrowser/assets/samtools/win64/``. Unix uses pysam's htslib — no separate
``samtools`` install is required there.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from genomebrowser.backends.genome_tracks import (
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
        raise TrackError("Bundled samtools.exe is missing from the GenomeBrowser package.")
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


def _sam_stem(path: Path) -> str:
    stem = path.name[:-3] if path.name.lower().endswith(".gz") else path.stem
    return stem[:-4] if stem.lower().endswith(".sam") else stem


def needs_conversion(path: Path) -> bool:
    """SAM and CRAM: shown only after converting to a BAM (read by the Rust reader)."""
    name = Path(path).name.lower()
    return name.endswith((*SAM_SUFFIXES, ".cram"))


def _converted_stem(path: Path) -> str:
    name = path.name
    return name[:-5] if name.lower().endswith(".cram") else _sam_stem(path)


def converted_bam(path: Path) -> Path | None:
    """A BAM already in the folder for this SAM / CRAM (``<name>.sorted.bam``, else
    ``<name>.bam``), or None. Opened instead of converting again (indexed first if
    it has no index yet)."""
    path = Path(path)
    stem = _converted_stem(path)
    for cand in (path.with_name(stem + ".sorted.bam"), path.with_name(stem + ".bam")):
        if cand.is_file():
            return cand
    return None


def sort_threads() -> int:
    """Threads for samtools sort / index: up to 8, one per core."""
    return max(1, min(8, os.cpu_count() or 2))


def convert_to_sorted_bam(path: Path, reference_fasta: Path | None = None) -> Path:
    """SAM / CRAM → ``<name>.sorted.bam`` beside it, in one coordinate sort (samtools
    sort reads SAM and CRAM and writes BAM). A CRAM needs its reference FASTA."""
    path = Path(path)
    out = path.with_name(_converted_stem(path) + ".sorted.bam")
    part = out.with_name(out.name + ".part")
    args = ["-o", str(part), "-O", "BAM", "-@", str(sort_threads())]
    if path.name.lower().endswith(".cram") and reference_fasta:
        args += ["--reference", str(reference_fasta)]
    try:
        if sys.platform == "win32":
            _run_samtools(["sort", *args, str(path)])
        else:
            if not pysam_available():
                raise TrackError("pysam is required to convert to BAM on macOS / Linux.")
            _pysam_call("sort", [*args, str(path)])
        if not part.is_file() or part.stat().st_size == 0:
            raise TrackError(f"No BAM was written for {path.name}.")
        part.replace(out)
    finally:
        part.unlink(missing_ok=True)
    return out


def convert_to_bam(path: Path, out: Path | None = None) -> Path:
    """SAM → BAM. Writes ``out`` or ``<name>.bam`` next to the input."""
    path = Path(path)
    if out is None:
        out = path.with_name(_sam_stem(path) + ".bam")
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
    threads = ["-@", str(sort_threads())]     # as many cores as convert_to_sorted_bam
    if sys.platform == "win32":
        _run_samtools(["sort", *threads, "-o", str(out), str(path)])
    else:
        if not pysam_available():
            raise TrackError("pysam is required to sort alignments on macOS / Linux.")
        _pysam_call("sort", [*threads, "-o", str(out), str(path)])
    return out


def index_bam(path: Path) -> Path:
    """Build ``.bai`` (or CSI) beside ``path``. Returns the BAM path."""
    path = Path(path)
    if path.suffix.lower() not in (".bam", ".cram"):
        raise TrackError(f"{path.name}: index needs a BAM or CRAM file.")
    if sys.platform == "win32":
        _run_samtools(["index", "-@", str(sort_threads()), str(path)])
    else:
        if not pysam_available():
            raise TrackError("pysam is required to index BAM on macOS / Linux.")
        try:
            import pysam

            pysam.index("-@", str(sort_threads()), str(path))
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


def ensure_indexed_bam(path: Path, progress=None, reference_fasta: Path | None = None
                       ) -> Path:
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
    if needs_conversion(path):
        # SAM / CRAM: the BAM made before (or put there by the user), else a new one
        made = converted_bam(path)
        if made is not None:
            return ensure_indexed_bam(made, progress=progress)
        tick("Converting to a sorted BAM…")
        bam = convert_to_sorted_bam(path, reference_fasta)
        tick("Indexing…")
        return index_bam(bam)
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
    from .web_files import is_web_path

    if is_web_path(path):
        return False          # a web file: its index comes from the server
    path = Path(path)
    if needs_conversion(path):
        made = converted_bam(path)
        return made is None or needs_index_prep(made)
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
