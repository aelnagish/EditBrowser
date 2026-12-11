"""EditBrowser was GenomeBrowser until December 2026 (and GenomeFlow before): what users
made with the old names keeps working (settings, environment names, folders, file marks)."""

import os
from pathlib import Path

from PySide6.QtCore import QSettings

from editbrowser import app as app_mod
from editbrowser.backends import busco, feature_curation, web_sessions


def _store(qapp, name):
    qapp.setApplicationName(name)
    try:
        return QSettings()
    finally:
        qapp.setApplicationName(app_mod.APP_NAME)


def test_first_start_copies_genomebrowser_settings(qapp):
    before = qapp.applicationName()
    try:
        _store(qapp, "GenomeFlow").setValue("team/name", "from GenomeFlow")
        old = _store(qapp, "GenomeBrowser")
        old.setValue("team/name", "from GenomeBrowser")
        old.setValue("recent/genomes", ["/a.fa", "/b.fa"])
        old.sync()
        qapp.setApplicationName(app_mod.APP_NAME)
        app_mod.adopt_old_settings(qapp)
        new = QSettings()
        assert new.value("team/name") == "from GenomeBrowser"
        assert new.value("recent/genomes") == ["/a.fa", "/b.fa"]
        # once only: a later change in the old store is not copied again
        old.setValue("team/name", "changed")
        old.sync()
        app_mod.adopt_old_settings(qapp)
        assert QSettings().value("team/name") == "from GenomeBrowser"
        assert qapp.applicationName() == app_mod.APP_NAME
    finally:
        qapp.setApplicationName(before)


def test_genomeflow_settings_when_there_are_no_genomebrowser_ones(qapp):
    before = qapp.applicationName()
    try:
        _store(qapp, "GenomeFlow").setValue("team/name", "from GenomeFlow")
        qapp.setApplicationName(app_mod.APP_NAME)
        for key in QSettings().allKeys():
            QSettings().remove(key)
        app_mod.adopt_old_settings(qapp)
        assert QSettings().value("team/name") == "from GenomeFlow"
    finally:
        qapp.setApplicationName(before)


def test_old_environment_names_still_work(monkeypatch):
    import importlib

    import editbrowser

    monkeypatch.delenv("EDITBROWSER_READ_WORKERS", raising=False)
    monkeypatch.setenv("GENOMEBROWSER_READ_WORKERS", "3")
    importlib.reload(editbrowser)
    assert os.environ["EDITBROWSER_READ_WORKERS"] == "3"
    monkeypatch.delenv("EDITBROWSER_READ_WORKERS")


def test_online_sessions_made_before_the_rename_stay_in_use(tmp_path, monkeypatch):
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    monkeypatch.delenv("EDITBROWSER_ONLINE_SESSIONS", raising=False)
    monkeypatch.setattr(web_sessions, "_override", None)
    assert web_sessions.online_dir() == tmp_path / "Documents" / "EditBrowser" / "Online sessions"
    old = tmp_path / "Documents" / "GenomeBrowser" / "Online sessions"
    old.mkdir(parents=True)
    assert web_sessions.online_dir() == old


def test_marks_written_by_genomebrowser_are_recognised(tmp_path):
    f = tmp_path / "plain.gff3"
    f.write_text("##gff-version 3\n##genomebrowser-plain-features 1\nchr1\t.\tgene\t1\t9\t.\t+\t.\tID=a\n")
    assert feature_curation.is_wrapped(f)
    assert busco.RAN_HERE == "# run from EditBrowser"
