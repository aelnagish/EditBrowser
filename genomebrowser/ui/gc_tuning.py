"""Garbage collection that does not freeze the view.

Reads and features are many small Python objects: with a few BAM files open there are
millions. Python's full ("generation 2") collection walks every one of them, about
0.1 to 0.2 s each time, and it starts by itself in the middle of a pan or a zoom: the
view stops for that long. Nearly all of these objects are freed by reference counting
anyway (they hold no cycles), so the full collection finds next to nothing.

So the automatic full collection is turned off (``quiet_gc``), and ``collect_when_still``
runs one when the view has been still for a moment, then *freezes* what survived:
frozen objects are skipped by later collections, so the next one only looks at what
is new since.
"""

from __future__ import annotations

import gc
import time

# young generations as usual; the full one never by itself
_THRESHOLDS = (700, 10, 1_000_000)
_EVERY = 3.0          # s: at most this often while the view keeps pausing
_last = [0.0]


def quiet_gc() -> None:
    gc.set_threshold(*_THRESHOLDS)


def collect_when_still() -> None:
    """A full collection while the view is still (call it from an idle moment)."""
    now = time.monotonic()
    if now - _last[0] < _EVERY:
        return
    _last[0] = now
    gc.collect()
    gc.freeze()
