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


@pytest.fixture(autouse=True)
def _message_boxes_never_wait(monkeypatch):
    """A message box would wait for a click nobody makes (offscreen): the test then
    hung with no output. Instead its text goes to stderr (pytest shows it with the
    failure) and it answers Ok (Yes to a question). Tests that check a box patch
    QMessageBox themselves; theirs wins."""
    import sys

    from PySide6.QtWidgets import QMessageBox

    def box(kind):
        def show(_parent, title, text, *args, **kwargs):
            print(f"[QMessageBox.{kind}] {title}: {text}", file=sys.stderr)
            if kind == "question":
                return QMessageBox.StandardButton.Yes
            return QMessageBox.StandardButton.Ok
        return staticmethod(show)

    for kind in ("warning", "critical", "information", "question"):
        monkeypatch.setattr(QMessageBox, kind, box(kind))
    yield
