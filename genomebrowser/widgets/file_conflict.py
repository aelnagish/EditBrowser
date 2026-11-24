"""Shared overwrite / cancel / rename prompt when a target path already exists."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtWidgets import (
    QMessageBox,
    QWidget,
)


def prompt_rename_text(
    parent: QWidget | None,
    *,
    title: str,
    label: str,
    initial: str,
) -> tuple[str, bool]:
    """Wide rename prompt so long filenames fit without horizontal scrolling."""
    from genomebrowser.widgets.dialogs import ask_text

    return ask_text(parent, title, label, initial, width=540)


def confirm_existing_file_path(
    parent: QWidget | None,
    proposed: Path,
    *,
    title: str,
    informative: str | None = None,
    force_html_suffix: bool = False,
    required_suffix: str | None = None,
) -> Path | None:
    """If ``proposed`` already exists, ask to overwrite, rename, or cancel.

    Returns the path to use, or ``None`` if the user cancels.
    When ``force_html_suffix`` is True (MSA / genome plots), renamed paths
    without ``.html`` / ``.htm`` get ``.html`` appended.
    ``required_suffix`` (e.g. ``\".pdf\"``) forces that extension after rename.
    """
    proposed = proposed.expanduser().resolve()
    if not proposed.exists():
        return proposed

    box = QMessageBox(parent)
    box.setWindowTitle(title)
    box.setIcon(QMessageBox.Icon.Warning)
    box.setText("Replace the existing file?")
    box.setInformativeText(
        f"{proposed.name} is already in this folder.\n\n"
        + (informative or "Replace it, or save under another name.")
    )
    overwrite_btn = box.addButton("Replace", QMessageBox.ButtonRole.DestructiveRole)
    rename_btn = box.addButton("Rename…", QMessageBox.ButtonRole.AcceptRole)
    box.addButton(QMessageBox.StandardButton.Cancel)
    box.setDefaultButton(rename_btn)
    box.exec()
    clicked = box.clickedButton()
    if clicked == overwrite_btn:
        return proposed
    if clicked != rename_btn:
        return None

    new_name, ok = prompt_rename_text(
        parent,
        title="Save under another name",
        label="File name",
        initial=proposed.name,
    )
    if not ok or not new_name.strip():
        return None
    name = new_name.strip()
    if Path(name).name != name or "/" in name or "\\" in name:
        QMessageBox.warning(
            parent,
            title,
            "Type a file name only, without a folder.",
        )
        return confirm_existing_file_path(
            parent,
            proposed,
            title=title,
            informative=informative,
            force_html_suffix=force_html_suffix,
            required_suffix=required_suffix,
        )
    path = (proposed.parent / name).expanduser().resolve()
    if force_html_suffix and path.suffix.lower() not in {".html", ".htm"}:
        path = path.with_suffix(".html")
    elif required_suffix:
        suffix = (
            required_suffix
            if required_suffix.startswith(".")
            else f".{required_suffix}"
        )
        if path.suffix.lower() != suffix.lower():
            path = path.with_suffix(suffix)
    if path == proposed:
        return confirm_existing_file_path(
            parent,
            proposed,
            title=title,
            informative=informative,
            force_html_suffix=force_html_suffix,
            required_suffix=required_suffix,
        )
    if path.exists():
        return confirm_existing_file_path(
            parent,
            path,
            title=title,
            informative=informative,
            force_html_suffix=force_html_suffix,
            required_suffix=required_suffix,
        )
    return path
