"""Shared pytest fixtures for GenomeBrowser tests."""

from __future__ import annotations

import os

import pytest

# Headless-friendly Qt for dialog / widget tests in CI and sandboxes.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


@pytest.fixture(scope="session")
def qapp():
    """Session-scoped QApplication for widget tests."""
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    return app


@pytest.fixture(autouse=True)
def _rail_starts_on_browse():
    """Every test starts with the rail on its Browse page, unfolded (the page in
    front is remembered between runs of the app)."""
    from PySide6.QtCore import QSettings

    from genomebrowser.widgets.genome_navigator import RAIL_FOLDED_KEY, RAIL_PAGE_KEY

    for key in (RAIL_PAGE_KEY, RAIL_FOLDED_KEY):
        QSettings().remove(key)
    yield
