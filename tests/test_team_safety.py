"""Team Sync made safer, borrowed from git (qian 2026-11-23): a lock in the shared
folder, a health check and a whole-file write, a local backup of the team files, Undo
last Sync, confirmed genes only a manager deletes, a preview, named versions, who made
each exon, names on trust (no passwords), restore points of the whole team, and
confirmations kept in an exported GFF3."""

from __future__ import annotations

import os
import sqlite3
import time
from pathlib import Path

from genome_vcs import Repository, team_files
from genome_vcs import serialization as vser
from genome_vcs.repository import check_file
from tests.test_team import GFF, _panel, _wait


# -- the shared folder's files -------------------------------------------------------


def _folder(tmp_path):
    shared = tmp_path / "ann_team_history_db.sqlite"
    folder = team_files.TeamFolder(shared)
    folder.add_member("Bob", team_files.MANAGER, by="Bob")
    folder.add_member("Alice", by="Bob")
    return folder


def test_one_sync_at_a_time_and_a_stale_lock_times_out(tmp_path):
    folder = _folder(tmp_path)
    a = folder.try_lock("Alice", "mac")
    assert a and folder.lock_holder()["name"] == "Alice"
    assert folder.try_lock("Bob", "pc") == ""          # Bob waits
    folder.unlock("not-hers")                          # only the holder unlocks
    assert folder.lock_holder() is not None
    folder.unlock(a)
    assert folder.lock_holder() is None
    b = folder.try_lock("Bob", "pc")
    assert b
    old = time.time() - folder.LOCK_STALE_S - 5        # Bob's Sync died long ago
    os.utime(folder.lock_path, (old, old))
    assert folder.lock_holder() is None
    c = folder.try_lock("Alice", "mac")
    assert c and folder.lock_holder()["name"] == "Alice"


def test_team_records_live_in_the_databases_and_rebuild_a_lost_shared_copy(tmp_path):
    """qian 2026-11-24: the team's records are rows of the .gvcs files, nothing beside
    the shared database; your own copy has them, so a new shared copy gets them back."""
    (tmp_path / "ann.gff3").write_text(GFF)
    repo = Repository.init(tmp_path / "ann.gff3", "Bob", branch="curator/Bob")
    shared = repo.make_shared(tmp_path / "shared" / "ann_team_history_db.sqlite")
    mine = team_files.TeamFolder(shared, local=repo.path)
    mine.add_member("Bob", team_files.MANAGER, by="Bob")
    mine.add_member("Alice", by="Bob")              # a manager's word: shared at once
    assert team_files.TeamFolder(shared).members().keys() == {"Bob", "Alice"}
    mine.add_event("Bob", "looked at g1")           # his own record: at his next Sync
    assert not team_files.TeamFolder(shared).activity()
    repo.push()
    assert [e["text"] for e in team_files.TeamFolder(shared).activity()] == ["looked at g1"]
    # a teammate's comment, shared by her: Bob reads it before he syncs
    team_files.TeamFolder(shared).add_comment("Alice", "look at g2", about={"gene": "g2"})
    assert any("look at g2" in str(th) for th in mine.threads())
    repo.fetch()
    assert {p.name for p in shared.parent.iterdir()} == {"ann_team_history_db.sqlite"}
    # the shared copy is gone: a new one made from Bob's copy has everything
    shared.unlink()
    new = repo.make_shared(tmp_path / "new" / "ann_team_history_db.sqlite")
    view = team_files.TeamFolder(new)
    assert view.members().keys() == {"Bob", "Alice"} and view.managers() == ["Bob"]
    assert any("look at g2" in str(th) for th in view.threads())


def test_an_old_team_folder_moves_into_the_database(tmp_path):
    import json as _json

    (tmp_path / "ann.gff3").write_text(GFF)
    repo = Repository.init(tmp_path / "ann.gff3", "Bob", branch="curator/Bob")
    shared = repo.make_shared(tmp_path / "shared" / "ann_team_history_db.sqlite")
    old = shared.with_name(shared.name + ".team")
    (old / "people").mkdir(parents=True)
    (old / "team.json").write_text(_json.dumps(
        {"members": {"Bob": {"role": "manager"}, "Ann": {"role": "curator"}}}))
    (old / "people" / "Ann.json").write_text(_json.dumps(
        {"name": "Ann", "blocks": {"3": {"taken": "2026-11-20T10:00:00Z"}}}))
    (old / "sync.lock").write_text("{}")
    repo.fetch()                                    # Sync: get, then share
    repo.push()
    assert not old.exists() and shared.with_name(old.name + team_files.LEGACY_DONE).is_dir()
    for f in (team_files.TeamFolder(shared), team_files.TeamFolder(shared, repo.path)):
        assert f.members().keys() == {"Bob", "Ann"} and f.claims()[3]["name"] == "Ann"


def test_restore_points_keep_the_team_files(tmp_path):
    folder = _folder(tmp_path)
    folder.take("Alice", 1)
    p = folder.add_point("Bob", "daily", "c0ffee", host="mac")
    assert [x["id"] for x in folder.points()] == [p["id"]]
    folder.add_member("Carol", by="Bob")
    folder.set_role("Alice", team_files.MANAGER, by="Bob")
    folder.give_back("Alice", 1)
    folder.take("Carol", 2)
    team, people = folder.point_team(p["id"])
    assert set(team["members"]) == {"Bob", "Alice"}
    assert folder.restore_point_files(p["id"])
    assert set(folder.members()) == {"Bob", "Alice"} and folder.managers() == ["Bob"]
    assert "1" in folder.person("Alice").get("blocks", {})
    assert not folder.person("Carol").get("blocks")
    # sync points are pruned per person, the others stay
    folder.KEEP_SYNC_POINTS = 3
    for k in range(5):
        folder.add_point("Bob", "sync", f"c{k}")
    kinds = [x["kind"] for x in folder.points()]
    assert kinds.count("sync") == 3 and kinds.count("daily") == 1
    # passwords from the day they were tried leave team.json at its next save
    data = folder.settings()
    data["members"]["Bob"]["pw"] = {"hash": "x"}
    folder.save_settings(data)
    assert "pw" not in folder.members()["Bob"]


def test_health_check_and_the_whole_file_write(tmp_path):
    (tmp_path / "ann.gff3").write_text(GFF)
    repo = Repository.init(tmp_path / "ann.gff3", "Bob", branch="curator/Bob")
    shared = repo.make_shared(tmp_path / "shared" / "ann_team_history_db.sqlite")
    assert check_file(shared) == ""
    text = (tmp_path / "ann.gff3").read_text().replace("2600", "2650")
    (tmp_path / "ann.gff3").write_text(text)
    repo.commit("longer g3")
    repo.push()
    # nothing half-written is ever left beside the shared file
    assert sorted(p.name for p in shared.parent.iterdir()) == [shared.name]
    other = tmp_path / "other.gvcs"
    other.write_bytes(b"not a database at all" * 100)
    assert check_file(other)
    db = sqlite3.connect(tmp_path / "plain.db")
    db.execute("CREATE TABLE x (a)")
    db.commit()
    db.close()
    assert "not a genome_vcs" in check_file(tmp_path / "plain.db")
    assert "missing" in check_file(tmp_path / "gone.gvcs")


# -- two curators in GenomeBrowser ---------------------------------------------------


def _team(qapp, tmp_path, monkeypatch):
    """Bob (manager) and Alice (curator) share a team; returns their editors and a
    list of what the app said."""
    from genomebrowser.widgets import team_safety, team_ui

    said = []
    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (0, True))
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append("!" + a[2]))
    monkeypatch.setattr(team_ui.TeamMenu, "_say",
                        lambda self, text, warn=False: said.append(("!" if warn else "")
                                                                   + text))
    monkeypatch.setattr(team_ui.TeamMenu, "ask_choice", lambda self, *a: True)
    texts, folders, files, items = [], [], [], []
    monkeypatch.setattr(team_ui.QInputDialog, "getText",
                        lambda *a, **k: (texts.pop(0), True))
    monkeypatch.setattr(team_safety.QInputDialog, "getText",
                        lambda *a, **k: (texts.pop(0), True))
    monkeypatch.setattr(team_ui.QInputDialog, "getItem",
                        lambda _p, _t, _l, opts, *a, **k: (
                            next(x for x in opts if items[0] in x), True))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: folders.pop(0))
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (files.pop(0), ""))
    bob = _panel(qapp, tmp_path / "bob", GFF)
    _wait(qapp, bob, 1)
    bob.genes.start_editing(0)
    _wait(qapp, bob, 2)
    g = bob.genes
    shared_dir = tmp_path / "shared"
    shared_dir.mkdir()
    texts += ["Bob"]
    folders += [str(shared_dir)]
    g.team.setup()
    shared = next(shared_dir.glob("*_team_history_db.sqlite"))
    team_files.TeamFolder(shared).add_member("Alice", by="Bob")
    alice = _panel(qapp, tmp_path / "alice", "")
    _wait(qapp, alice, 0)
    files += [str(shared)]
    folders += [str(tmp_path / "alice" / "copy")]
    items[:] = ["Alice"]
    alice.genes.team.join()
    _wait(qapp, alice, 1)
    return g, alice.genes, said, texts, (bob, alice)


def test_safe_sync_preview_undo_and_protected_genes(qapp, tmp_path, monkeypatch):
    from genomebrowser.widgets import team_safety

    g, a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t, at = g.track(), a.track()
    repo, arepo = g.team.repo(t), a.team.repo(at)
    assert arepo.head == "curator/Alice" and not a.team.is_manager(arepo)

    # Bob confirms g1 and changes g3; Alice changes g2
    t.genes_sel = ["g1"]
    assert g.team.review_genes(["g1"], vser.CONFIRMED)
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    assert g.team.sync(), said
    assert g.team.folder(repo).lock_holder() is None        # the lock is given back
    assert not any(p.name.endswith(".team") for p in Path(repo.remote).parent.iterdir())
    at.doc.set_exon_edge("t2", 0, "end", 1300)
    at.sync()

    # the preview: one of hers goes out, Bob's g3 and his word on g1 come in
    info = a.team.sync_preview(arepo)
    added, changed, deleted = info["out"]
    assert changed == ["g2"] and not added and not deleted
    [(who, inc_a, inc_c, inc_d)] = info["inc"]
    assert who == "Bob" and "g3" in inc_c and info["confirm"] == 1
    dlg = team_safety.SyncPreviewDialog(None, info, str)
    assert dlg.table.rowCount() == len(dlg.rows) >= 2
    seen = []
    monkeypatch.setattr(team_safety.TeamSafety, "ask_sync_preview",
                        lambda self, inf: seen.append(inf) or False)
    monkeypatch.setattr(team_safety.TeamSafety, "_preview_wanted",
                        staticmethod(lambda inf: True))
    assert not a.team.sync()                 # Cancel in the preview: nothing happens
    assert seen and at.doc.find("t3")[1].exons == [(1999, 2600)]
    monkeypatch.setattr(team_safety.TeamSafety, "ask_sync_preview", lambda self, inf: True)

    assert a.team.sync(), said
    assert at.doc.find("t3")[1].exons == [(1999, 2500)]
    assert a.team.last_sync(arepo)
    assert a.team.state()["enabled"]["undo_sync"]

    # Undo last Sync: Bob's g3 goes out of her copy again, her own g2 stays
    assert a.team.undo_last_sync(), said
    at = a.track()
    assert at.doc.find("t3")[1].exons == [(1999, 2600)]
    assert at.doc.find("t2")[1].exons == [(999, 1300)]
    assert not a.team.last_sync(arepo) and a.team._hold_auto
    assert a.team.sync(), said                       # it comes back at the next Sync
    at = a.track()
    assert at.doc.find("t3")[1].exons == [(1999, 2500)]
    assert not a.team._hold_auto

    # who made each exon
    who = a.team.exon_authors(at, "g2", "t2")
    assert who[(999, 1300)][0] == "Alice"
    assert a.team.exon_authors(at, "g3", "t3")[(1999, 2500)][0] == "Bob"

    # g1 is confirmed: Alice cannot delete it, Bob can
    assert "g1" in a.team.confirmed_units(arepo)
    at.genes_sel = ["g1"]
    at.selected = set()
    monkeypatch.setattr(a, "_gene_target", lambda: (at, at.doc.genes["g1"]))
    a.delete_gene()
    assert "g1" in at.doc.genes and "only a manager" in said[-1], said[-1]
    assert a.team.protected(at, ["g1", "g2"]) == ["g1"]
    assert g.team.protected(t, ["g1"]) == []
    # a deletion that slipped past (by hand in the file) is put back before sharing
    del_text = at.path.read_text().splitlines(keepends=True)
    at.path.write_text("".join(x for x in del_text if "g1" not in x and "t1" not in x))
    assert a.team.protected_pending(arepo) == ["g1"]
    assert not a.team.share_locked(arepo, arepo.push)


def test_sync_shows_a_managers_words_even_with_no_gene_changes(qapp, tmp_path, monkeypatch):
    """qian 2026-11-25: after confirming genes, Sync showed no window. Managers' words
    (confirm, return, taken back) going out or coming in now open the preview too."""
    from genomebrowser.widgets import team_safety

    g, a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t, at = g.track(), a.track()
    repo, arepo = g.team.repo(t), a.team.repo(at)
    assert g.team.sync(), said
    assert a.team.sync(), said
    assert g.team.review_genes(["g1"], vser.CONFIRMED)
    info = g.team.sync_preview(repo)
    assert not any(info["out"]) and not info["inc"]
    assert info["words_out"] == [("g1", "confirmed")]
    assert team_safety.TeamSafety._preview_wanted(info)
    dlg = team_safety.SyncPreviewDialog(None, info, str)
    assert dlg.rows == [("g1", "confirmed", "you")]
    shown = []
    monkeypatch.setattr(team_safety.TeamSafety, "ask_sync_preview",
                        lambda self, inf: shown.append(inf) or True)
    assert g.team.sync(), said
    assert shown and shown[0]["words_out"] == [("g1", "confirmed")]
    # Alice sees the word coming in, with no gene of Bob's
    info = a.team.sync_preview(arepo)
    assert info["words_in"] == [("g1", "confirmed", "Bob")] and not info["inc"]
    assert team_safety.TeamSafety._preview_wanted(info)
    dlg = team_safety.SyncPreviewDialog(None, info, str)
    assert ("g1", "confirmed", "Bob") in dlg.rows
    # taking the word back shows too
    assert g.team.review_genes(["g1"], "")
    assert g.team.sync_preview(repo)["words_out"] == [("g1", "confirm taken back")]

def test_named_versions_and_confirmations_in_gff3(qapp, tmp_path, monkeypatch):
    from genomebrowser.widgets import team_ui

    g, a, said, texts, keep = _team(qapp, tmp_path, monkeypatch)
    t = g.track()
    repo = g.team.repo(t)
    assert g.team.review_genes(["g1"], vser.CONFIRMED)
    assert g.team.sync(), said
    assert not a.team.name_version("R1")                    # curators cannot
    assert g.team.name_version("Release 1"), said
    assert not g.team.name_version("release 1")             # names are unique
    [v] = g.team.named_versions(repo)
    assert v["name"] == "Release 1" and v["by"] == "Bob"
    arepo = a.team.repo(a.track())
    assert [x["name"] for x in a.team.named_versions(arepo)] == ["Release 1"]

    out = tmp_path / "release1.gff3"
    monkeypatch.setattr(team_ui.QFileDialog, "getSaveFileName",
                        lambda *a, **k: (str(out), ""))
    assert a.team.export_named(v), said
    text = out.read_text()
    g1 = next(x for x in text.splitlines() if "\tgene\t" in x and "ID=g1" in x)
    assert "manager_confirmed_by=Bob" in g1
    assert "manager_confirmed_by" not in text.replace(g1, "")

    # Bob changes g3 later, then brings the named version back
    from PySide6.QtWidgets import QDialog

    from genomebrowser.widgets import team_safety as ts

    monkeypatch.setattr(ts.RestorePreviewDialog, "exec",
                        lambda self: QDialog.DialogCode.Accepted)
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    assert g.team.restore_point(v), said
    assert g.track().doc.find("t3")[1].exons == [(1999, 2600)]

    # a new team from the exported file: g1 is confirmed again, by Bob
    from genomebrowser.widgets import team_safety

    (tmp_path / "next").mkdir()
    (tmp_path / "next" / "ann.gff3").write_text(text)
    nrepo = Repository.init(tmp_path / "next" / "ann.gff3", "Carol", branch="curator/Carol")
    assert team_safety.TeamSafety.carry_confirmations(g.team, None, nrepo) == 1
    r = nrepo.reviews()["g1"]
    assert r.state == vser.CONFIRMED and r.by == "Bob" and r.current
    assert "manager_confirmed" not in (tmp_path / "next" / "ann.gff3").read_text()


def test_switching_name_is_asked_once_and_shown_to_everyone(qapp, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    from genomebrowser.widgets import team_panel as tp
    from genomebrowser.widgets import team_ui

    g, a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    folder = g.team.folder(g.team.repo(g.track()))
    arepo = a.team.repo(a.track())
    monkeypatch.setattr(tp, "ask_member", lambda *a_, **k: "Bob")
    asked = []
    monkeypatch.setattr(team_ui.QMessageBox, "question",
                        lambda *a_, **k: asked.append(a_[2]) or QMessageBox.StandardButton.No)
    assert not a.team.switch_member("Bob")
    assert arepo.user == "Alice" and "Work as Bob (manager)" in asked[0]
    monkeypatch.setattr(team_ui.QMessageBox, "question",
                        lambda *a_, **k: QMessageBox.StandardButton.Yes)
    # Bob's own folder on Alice's computer (qian 2026-11-24: one folder per member)
    bob_dir = tmp_path / "bob_on_alice"
    bob_dir.mkdir()
    monkeypatch.setattr(team_ui, "ask_member_folder", lambda *a_, **k: str(bob_dir))
    assert a.team.switch_member("Bob")
    assert arepo.user == "Alice"                       # her copy stays hers
    assert a.team.member_dirs(arepo)["Bob"] == str(bob_dir)
    assert any(p.name.endswith(".gff3") for p in bob_dir.iterdir())
    texts = [e["text"] for e in folder.activity(50)]
    assert any("now works as Bob" in x for x in texts), texts
    dlg = team_ui.MembersDialog(g.team, folder, "Bob")
    assert not hasattr(dlg, "password")


def test_restore_the_whole_team_to_a_point_and_back(qapp, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QDialog

    from genomebrowser.widgets import team_safety as ts

    g, a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t, at = g.track(), a.track()
    repo, arepo = g.team.repo(t), a.team.repo(at)
    folder = g.team.folder(repo)
    # the first Sync of the day makes a point
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    assert g.team.sync(), said
    [p0] = g.team.restore_points(repo)
    assert p0["kind"] == "daily" and p0["commit"] == repo.head_commit()
    assert g.team.point_label(p0) == "Start of the day"
    # later: Alice changes g2, Carol joins, Bob confirms g1
    at.doc.set_exon_edge("t2", 0, "end", 1300)
    at.sync()
    assert a.team.sync(), said
    folder.add_member("Carol", by="Bob")
    assert g.team.sync(), said
    assert g.team.review_genes(["g1"], vser.CONFIRMED)
    assert g.track().doc.find("t2")[1].exons == [(999, 1300)]
    # Alice (a curator) cannot restore; Bob sees what would change, then restores
    assert not a.team.restore_point(p0)
    seen = []
    monkeypatch.setattr(ts.RestorePreviewDialog, "exec",
                        lambda self: seen.append(self) or QDialog.DialogCode.Accepted)
    assert g.team.restore_point(p0), said
    rows = dict(seen[0].rows)
    assert rows.get("g2") == "back to how it was", rows
    assert g.track().doc.find("t2")[1].exons == [(999, 1400)]
    assert "g1" not in g.team.confirmed_units(repo)
    assert "Carol" not in folder.members()
    # Alice gets it at her next Sync
    assert a.team.sync(), said
    assert a.track().doc.find("t2")[1].exons == [(999, 1400)]
    # and the restore can be taken back
    undo = next(p for p in g.team.restore_points(repo) if p["kind"] == "undo")
    assert g.team.point_label(undo).startswith("Before restore to Start of the day")
    assert g.team.restore_point(undo), said
    assert g.track().doc.find("t2")[1].exons == [(999, 1300)]
    assert "g1" in g.team.confirmed_units(repo) and "Carol" in folder.members()


def test_a_synced_row_with_no_point_takes_blocks_from_the_point_before(
        qapp, tmp_path, monkeypatch):
    """qian 2026-11-25: a whole-team restore to a synced save point that kept no
    members and blocks puts them back as at the nearest restore point before it,
    never leaving blocks as they are now while genes go back."""
    from PySide6.QtWidgets import QDialog

    from genomebrowser.widgets import team_safety as ts

    g, a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t = g.track()
    repo = g.team.repo(t)
    folder = g.team.folder(repo)
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    assert g.team.sync(), said
    [p0] = g.team.restore_points(repo)
    # a save point row of History with no restore point of its own, made later
    row = {"commit": repo.head_commit(), "kind": "sync", "by": "Bob",
           "at": "2999-01-01T00:00:00Z"}
    assert g.team.team_files_point(repo, row)["id"] == p0["id"]
    assert g.team.team_files_point(repo, p0) is p0
    assert g.team.team_files_point(repo, {"commit": "x", "at": "2000-01-01T00:00:00Z"}) \
        is None
    # Alice takes a block after the point: the restore gives it back
    assert folder.take("Alice", 1)
    assert "1" in (folder.person("Alice").get("blocks") or {})
    seen = []
    monkeypatch.setattr(ts.RestorePreviewDialog, "exec",
                        lambda self: seen.append(self) or QDialog.DialogCode.Accepted)
    info = g.team.restore_info(repo, row)
    assert info["files"] and info["files_from"].startswith(g.team.point_label(p0))
    assert any("blocks of 1 member" in x for x in info["team"]), info["team"]
    assert g.team.restore_point(row), said
    assert "1" not in (folder.person("Alice").get("blocks") or {})

def test_one_window_edits_a_copy_and_own_pushes_are_no_news(qapp, tmp_path, monkeypatch):
    import json
    import subprocess
    import sys

    g, a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t = g.track()
    repo = g.team.repo(t)
    mark = g.team._edit_mark(t.path)
    assert mark.is_file()                          # this window edits the copy
    # another GenomeBrowser (a live process on this computer) holds a second file
    other = tmp_path / "other.gff3"
    other.write_text(GFF)
    proc = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"])
    try:
        import socket

        g.team._edit_mark(other).write_text(json.dumps(
            {"pid": proc.pid, "host": socket.gethostname()}))
        assert not g.team.claim_edit(other)
        assert "another GenomeBrowser" in said[-1]
    finally:
        proc.kill()
        proc.wait()
    g.team.__dict__["_edit_claims"].pop(str(other))
    assert g.team.claim_edit(other)                # that one has ended: free again
    g.team.release_edits()
    assert not mark.exists()
    # our own push is no news; Alice's is
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    assert g.team.sync()
    assert not g.team.shared_has_news(repo)
    at = a.track()
    at.doc.set_exon_edge("t2", 0, "end", 1300)
    at.sync()
    assert a.team.sync()
    assert g.team.shared_has_news(repo)


def test_a_lock_left_by_a_crash_here_is_free_and_conflicted_copies_are_found(tmp_path):
    import json
    import socket
    import subprocess
    import sys

    folder = _folder(tmp_path)
    proc = subprocess.Popen([sys.executable, "-c", "pass"])
    proc.wait()                                    # a GenomeBrowser that has ended
    folder.lock_path.write_text(json.dumps(
        {"name": "Alice", "token": "t", "pid": proc.pid, "machine": socket.gethostname()}))
    assert folder.lock_holder() is None and folder.try_lock("Bob")
    shared = folder.shared
    odd = [shared.with_name("ann_team_history_db (Alice's conflicted copy "
                            "2026-11-24).sqlite"),
           shared.with_name("ann_team_history_db (Konflikt Bob).sqlite")]
    for p in odd + [shared.with_name("ann_team_history_db.backup.sqlite")]:
        p.write_text("")
    assert team_files.conflicted_copies(shared) == sorted(odd)


def test_sync_moves_conflicted_copies_out_of_the_way(qapp, tmp_path, monkeypatch):
    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    repo = g.team.repo(g.track())
    shared = __import__("pathlib").Path(repo.remote)
    odd = shared.with_name(shared.stem + " (Alice's conflicted copy 2026-11-24)"
                           + shared.suffix)
    odd.write_bytes(shared.read_bytes())
    assert g.team.sync(), said
    folder = g.team.folder(repo)
    assert not odd.exists() and (folder.old_dir / odd.name).is_file()
    assert any("conflicted" in e["text"] for e in folder.activity(20))


def test_join_window_shows_both_places_and_checks_them(qapp, tmp_path, monkeypatch):
    """Join (qian 2026-11-24): one window with the shared file and your own folder,
    each explained; Continue only when both are right; the shared file is only read."""
    from genomebrowser.widgets import team_ui

    bob, alice, _said, _texts, _w = _team(qapp, tmp_path, monkeypatch)
    shared = bob.team.repo().remote
    before = os.path.getmtime(shared)
    d = team_ui.JoinDialog(None)
    assert not d.ok.isEnabled()                          # nothing chosen yet
    d.rows["shared"][0].setText(str(tmp_path / "nothing_team_history_db.sqlite"))
    assert not d.ok.isEnabled() and "No such file" in d.rows["shared"][1].text()
    d.rows["shared"][0].setText(shared)
    assert "2 members" in d.rows["shared"][1].text()
    d.rows["folder"][0].setText(os.path.dirname(shared))        # the shared folder
    assert not d.ok.isEnabled() and "shared folder" in d.rows["folder"][1].text()
    d.rows["folder"][0].setText(str(tmp_path / "alice" / "copy"))  # her copy is there
    # her own copy of this team: opened again, not refused (qian 2026-11-29)
    assert d.ok.isEnabled() and "already here" in d.rows["folder"][1].text()
    assert d.ok.text() == "Open my copy" and d.existing[1] == "Alice"
    (tmp_path / "other").mkdir()
    (tmp_path / "other" / "notes.txt").write_text("x")
    d.rows["folder"][0].setText(str(tmp_path / "other"))          # someone's files
    assert not d.ok.isEnabled() and "not empty" in d.rows["folder"][1].text()
    d.rows["folder"][0].setText(str(tmp_path / "carol"))      # missing: create it first
    assert not d.ok.isEnabled() and "does not exist" in d.rows["folder"][1].text()
    (tmp_path / "carol").mkdir()
    d.rows["folder"][0].setText("")
    d.rows["folder"][0].setText(str(tmp_path / "carol"))
    assert d.ok.isEnabled() and "Your copy goes in" in d.rows["folder"][1].text()
    d._done()
    assert d.shared == shared and d.folder == str(tmp_path / "carol")
    assert os.path.getmtime(shared) == before            # never written by the check
    assert team_ui._default_join_folder("/x/ann_team_history_db.sqlite").endswith("ann")
    d.deleteLater()


def test_genes_and_numbers_move_only_with_sync(qapp, tmp_path, monkeypatch):
    """qian 2026-11-24: no timed writes to the team folder, no sharing on a timer, on
    Approve or on quit, and no merging by itself: only Sync moves genes."""
    bob, alice, _said, _texts, _w = _team(qapp, tmp_path, monkeypatch)
    shared = bob.team.repo().remote
    before = os.path.getmtime(shared)
    at = alice.track()
    alice.go_to_transcript("t1")
    alice.toggle_approve()
    alice.team._edited = True
    alice.team._last_share = 0                        # long ago
    for _ in range(3):
        alice.team._heartbeat(force=True)
    alice.team._on_quit()
    assert os.path.getmtime(shared) == before
    assert {p.name for p in Path(shared).parent.iterdir()} == {Path(shared).name}
    assert not bob.team.auto_merge()                  # off unless turned on
    assert at.doc.find("t1")[1].tag == "Approved"
    assert alice.team.sync()                          # Sync shares it
    assert os.path.getmtime(shared) != before


def test_start_window_asks_where_the_shared_file_goes(qapp, tmp_path, monkeypatch):
    """qian 2026-11-24: Start a team project sets the shared folder in its own window
    (path, Browse…, what it is for), with no folder window popping up after it."""
    from genomebrowser.widgets import team_ui

    monkeypatch.setattr(team_ui.QSettings, "value", lambda *a, **k: "")
    own = tmp_path / "mine"
    own.mkdir()
    d = team_ui.NameDialog(None, "Start a team project", "", last="Qian", blocks=True,
                           shared_stem="ann", own_dir=str(own))
    assert d.where is not None and not d.ok.isEnabled()          # no folder yet
    d.where.setText(str(own))
    assert not d.ok.isEnabled() and "own folder" in d.where_state.text()
    box = tmp_path / "Dropbox" / "team"
    box.mkdir(parents=True)
    (box / "ann_team_history_db.sqlite").write_text("x")
    d.where.setText(str(box))
    assert not d.ok.isEnabled() and "there already" in d.where_state.text()
    (box / "ann_team_history_db.sqlite").unlink()
    d.where.setText("")
    d.where.setText(str(box))
    assert d.ok.isEnabled() and str(box / "ann_team_history_db.sqlite") in d.where_state.text()
    d.field.setText("")
    assert not d.ok.isEnabled()                                    # a name is needed too
    d.field.setText("Qian")
    d._done()
    assert d.result() and d.shared_folder == str(box) and d.genes_per_block == 300
    # Make it a team later, and a new shared file for a team: the same row
    d2 = team_ui.NameDialog(None, "New shared file", "", ask_name=False,
                            shared_stem="ann")
    assert d2.spin is None and d2.where is not None and not d2.ok.isEnabled()


def test_the_shared_file_can_be_moved_later(qapp, tmp_path, monkeypatch):
    """qian 2026-11-24: make the shared file in one place, move it to Dropbox later;
    Find it… points your copy (and Sync) to its new place."""
    import shutil

    from genomebrowser.widgets import team_ui

    g, a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    repo, arepo = g.team.repo(g.track()), a.team.repo(a.track())
    old = Path(repo.remote)
    new = tmp_path / "Dropbox" / old.name
    new.parent.mkdir()
    shutil.move(str(old), str(new))
    shown = []

    def fake_exec(box):
        shown.append(box.text())
        box.clickedButton = lambda: next(b for b in box.buttons()
                                         if b.text() == "Find it…")
        return 0
    monkeypatch.setattr(team_ui.QMessageBox, "exec", fake_exec)
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a_, **k: (str(new), ""))
    assert g.team.sync(), said
    assert "not found" in shown[0] and Path(repo.remote) == new.resolve()
    assert g.team.folder(repo).members()                  # the team came along
    # a teammate who joined before: the same, at her next Sync
    assert a.team.sync(), said
    assert Path(arepo.remote) == new.resolve()
    # another annotation's team file is refused
    other = tmp_path / "other_team_history_db.sqlite"
    from genome_vcs.repository import Repository

    r = Repository.create(other)
    r._set("meta", "file_name", "other.gff3")
    r.close()
    assert not g.team.use_shared(repo, str(other)) and Path(repo.remote) == new.resolve()


def test_a_deleted_shared_file_is_made_again_from_my_copy(qapp, tmp_path, monkeypatch):
    """qian 2026-11-24: the shared team file was deleted. Sync offers Make a new one
    from my copy…: genes, teammates' work as last synced and the team's records."""
    from genomebrowser.widgets import team_ui

    g, a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    repo, arepo = g.team.repo(g.track()), a.team.repo(a.track())
    assert a.team.sync(), said
    assert g.team.sync(), said
    old = Path(repo.remote)
    old.unlink()

    def fake_exec(box):
        box.clickedButton = lambda: next(b for b in box.buttons()
                                         if b.text().startswith("Make a new one"))
        return 0
    monkeypatch.setattr(team_ui.QMessageBox, "exec", fake_exec)
    new_dir = tmp_path / "Dropbox2"
    new_dir.mkdir()
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a_, **k: str(new_dir))
    assert not g.team.sync()                      # this Sync: the file is made again
    new = new_dir / old.name
    assert new.is_file() and Path(repo.remote) == new.resolve()
    view = team_files.TeamFolder(new)
    assert set(view.members()) >= {"Bob", "Alice"}
    from genome_vcs.repository import Repository

    r = Repository.open(new)
    try:
        assert {"curator/Bob", "curator/Alice"} <= set(r.branches())
    finally:
        r.close()
    assert g.team.sync(), said                    # and Sync works from it


def test_track_labels_name_the_curator_unless_it_is_their_block(qapp, tmp_path, monkeypatch):
    """qian 2026-11-26: a model's label shows its curator's name, except when that
    curator holds the gene's block; Two versions name both curators."""
    from types import SimpleNamespace

    from genomebrowser.widgets import genome_tracks_view as tv

    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t = g.track()
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    assert g.team.sync(), said
    assert g.canvas.curator_labels(t) == {"g3": "Bob"}       # no blocks: the name
    holder = {"name": "Bob"}
    monkeypatch.setattr(type(g.team), "blocks",
                        lambda self, repo: SimpleNamespace(of=lambda gid: 1))
    monkeypatch.setattr(type(g.team), "claims",
                        lambda self, repo, fresh=False: {1: holder})
    g.team._labels_key = None
    assert g.canvas.curator_labels(t) == {}                    # his own block
    holder["name"] = "Alice"
    g.team._labels_key = None
    assert g.canvas.curator_labels(t) == {"g3": "Bob"}         # Alice's block
    monkeypatch.setattr(type(g.team), "two_versions", lambda self, repo: [
        SimpleNamespace(unit="g2", shown_by="Bob", kept_by="Alice")])
    g.team._labels_key = None
    names = g.canvas.curator_labels(t)
    assert names["g2"] == "Sync conflict: Bob, Alice"
    it = SimpleNamespace(name="t2, Approved", info={"Parent": "g2"})
    assert tv._status_name(it, frozenset({"g2"}), names) == \
        "t2, Confirmed, Sync conflict: Bob, Alice"


def test_team_windows_name_a_gene_by_its_transcripts():
    """qian 2026-11-26: the Sync window showed a gene's old tool name
    ("maker-…-mRNA-1"); team windows show the transcripts' names, as the track does."""
    from types import SimpleNamespace as NS

    from genomebrowser.widgets.team_safety import gene_label

    tr = NS(name="BLGH_02316-mRNA-1", id="t1")
    g = NS(name="maker-scaffold_6-augustus-gene-51.43-mRNA-1", id="g1", transcripts=[tr])
    assert gene_label(g) == "BLGH_02316-mRNA-1"
    g.transcripts = [NS(name="", id=f"t{i}") for i in range(5)]
    assert gene_label(g) == "t0, t1, t2 +2"
    g.transcripts = []
    assert gene_label(g) == "maker-scaffold_6-augustus-gene-51.43-mRNA-1"


def test_history_says_what_a_sync_shared(qapp, tmp_path, monkeypatch):
    """qian 2026-11-26: a Sync row in History says what its genes became
    ("1 gene (1 modification)"), not only how many."""
    from genomebrowser.widgets.team_ui import _share_size

    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t = g.track()
    repo = g.team.repo(t)
    assert g.team.sync(), said
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    assert g.team.sync(), said
    sh = g.team.folder(repo).shares()[repo.ref("shared/" + repo.head)]
    assert (sh["genes"], sh.get("changed"), sh.get("added"), sh.get("deleted")) == \
        (1, 1, None, None), sh
    assert _share_size(sh) == "1 gene (1 modification)"
    assert _share_size({"genes": 3, "added": 1, "changed": 0, "deleted": 2, "words": 1}) == \
        "3 genes (1 addition, 2 deletions) and 1 manager decision"
    assert _share_size({"genes": 2}) == "2 genes"


def test_history_shows_the_genes_of_each_sync(qapp, tmp_path, monkeypatch):
    """qian 2026-11-26: a Sync row recorded without kinds (an older app) still gets
    them, and its details list the genes that Sync shared."""
    from genomebrowser.widgets.team_ui import HistoryDialog

    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t = g.track()
    repo = g.team.repo(t)
    assert g.team.sync(), said
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    assert g.team.sync(), said
    folder = g.team.folder(repo)
    head = repo.ref("shared/" + repo.head)
    data = folder.person("Bob")
    data["shares"] = [{k: v for k, v in x.items() if k not in ("added", "changed",
                                                                 "deleted")}
                      for x in data["shares"]]
    folder.save_person("Bob", data)
    d = HistoryDialog(g.team, repo)
    r = next(i for i, c in enumerate(d.rows)
             if (c.get("commit") if isinstance(c, dict) else c.id) == head)
    assert d.table.item(r, 2).text() == \
        "⬆ Bob's Sync shared 1 gene (1 modification) with the team"
    d.table.selectRow(r)
    text = d.details.toPlainText()
    assert "Every step in this Sync" in text and "g3" in text, text
    assert ":0-0" not in text
    # its save points are folded into the Sync's row; a step not synced yet shows
    ids = {c.id for c in d.rows if not isinstance(c, dict)}
    assert not (ids & d.synced) - set(d.shares) - set(d.point_of), ids
    t.doc.set_exon_edge("t3", 0, "end", 2400)
    t.sync()
    g.save_track(t)
    g.team._commit_pending(t, repo)
    d2 = HistoryDialog(g.team, repo)
    assert any(not isinstance(c, dict) and c.id not in d2.synced for c in d2.rows)


def test_history_lists_each_gene_changed_since_the_last_sync(qapp, tmp_path, monkeypatch):
    """qian 2026-11-26: History shows every gene changed since the last Sync, one row
    each, and one of them can be put back alone; GFF3 escapes show plain."""
    from genome_vcs import diff as vdiff
    from genomebrowser.widgets.team_ui import HistoryDialog, PendingChange, pending_changes

    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t = g.track()
    repo = g.team.repo(t)
    assert g.team.sync(), said
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    t.doc.set_exon_edge("t3", 0, "end", 2450)
    t.sync()
    g.save_track(t)
    pending = pending_changes(t, repo)
    assert [p.unit for p in pending] == ["g3"], pending
    assert len(pending[0].edits) == 2 and pending[0].at
    d = HistoryDialog(g.team, repo, pending=pending)
    assert isinstance(d.rows[0], PendingChange)
    assert d.table.item(0, 3).text() == "Not synced"
    assert d.table.item(0, 2).text().startswith("Modified ")
    d.table.selectRow(0)
    text = d.details.toPlainText()
    assert "Modified t3" in text and "Exon 1 end moved: 2,600 → 2,450" in text, text
    assert "2 edits (last" in text and "->" not in text and "(none)" not in text, text
    assert d.restore.isEnabled() and not d.export.isEnabled()
    monkeypatch.setattr(g.team, "ask_yes", lambda *a, **k: True)
    before = repo.log()
    d._restore_any()
    assert not [x for x in repo.status() if x.unit == "g3"], repo.status()
    assert len(repo.log()) == len(before)          # no new save point: Undo takes it back
    assert t.doc.done[-1].label == "Restore to last save point"
    assert pending_changes(t, repo) == []
    assert vdiff._plain("Anna%2C 2026-11-26", "-") == "Anna, 2026-11-26"


def test_pending_edits_in_the_save_points_own_second(qapp, tmp_path, monkeypatch):
    """Journal and save point times are whole seconds: an edit in the save point's
    own second counts unless the save point already holds it (was flaky)."""
    from genomebrowser.widgets import team_ui
    from genomebrowser.widgets.team_ui import pending_changes

    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t = g.track()
    repo = g.team.repo(t)
    t.doc.set_exon_edge("t3", 0, "end", 2550)        # goes into the Sync below
    t.sync()
    assert g.team.sync(), said
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    t.doc.set_exon_edge("t3", 0, "end", 2450)
    t.sync()
    g.save_track(t)
    since = team_ui._entry_time(repo.get_commit(repo.head_commit()))
    monkeypatch.setattr(team_ui, "_entry_time", lambda x: since)
    pending = pending_changes(t, repo)
    assert [p.unit for p in pending] == ["g3"], pending
    assert [e.label for _k, e in pending[0].edits][-2:] == [e.label for e in t.doc.done[-2:]]
    assert len(pending[0].edits) == 2, pending[0].edits


def test_restore_says_what_it_takes_back_and_can_be_taken_back(qapp, tmp_path, monkeypatch):
    """qian 2026-11-26: Restore is not Undo. It names the later changes it takes back,
    and the restore's row says which point brings them back."""
    from genomebrowser.widgets.team_ui import HistoryDialog

    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t = g.track()
    repo = g.team.repo(t)
    assert g.team.sync(), said
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    g.save_track(t)
    g.team._commit_pending(t, repo)
    first = repo.head_commit()
    t.doc.set_exon_edge("t3", 0, "end", 2400)
    t.sync()
    g.save_track(t)
    g.team._commit_pending(t, repo)
    later = repo.head_commit()
    asked = []
    monkeypatch.setattr(g.team, "ask_yes", lambda title, text, *a, **k:
                        asked.append(text) or True)
    d = HistoryDialog(g.team, repo)
    d.table.selectRow(next(i for i, c in enumerate(d.rows)
                           if getattr(c, "id", None) == first))
    table = d.table
    d._restore_any()
    # the window stays open: the same window, its list built again (qian 2026-11-26)
    assert d.again is None and d.table is not table
    restored = repo.head_commit()
    assert getattr(d.rows[0], "id", None) == restored, d.rows[:2]
    assert "1 gene (t3)" in asked[-1] and "bring the changes back" in asked[-1], asked
    assert repo.get_commit(restored).parent == later
    d2 = HistoryDialog(g.team, repo)
    d2.table.selectRow(next(i for i, c in enumerate(d2.rows)
                            if getattr(c, "id", None) == restored))
    assert f"Before this restore: save point {later[:8]}" in d2.details.toPlainText()
    d2.table.selectRow(next(i for i, c in enumerate(d2.rows)
                            if getattr(c, "id", None) == later))
    d2._restore_any()
    assert not repo.diff(later, None)        # the taken-back change is back


def test_a_sync_with_nothing_to_do_says_so(qapp, tmp_path, monkeypatch):
    """qian 2026-11-26: Sync with nothing to send or take shows a small window."""
    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    assert g.team.sync(), said
    said.clear()
    assert g.team.sync(), said
    assert any("Nothing to sync" in x for x in said), said
    t = g.track()
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    said.clear()
    assert g.team.sync(), said
    assert not any("Nothing to sync" in x for x in said), said


def test_sync_window_keeps_a_gene_on_one_row():
    """qian 2026-11-26: the same transcript together: "changed, confirmed" on one
    row, genes in the order of their names."""
    from genomebrowser.widgets.team_safety import group_rows

    names = {"g29": "BLGH_02329-mRNA-1", "g28": "BLGH_02328-mRNA-1",
             "g80": "BLGH_02480-mRNA-1"}
    rows = [("g29", "changed", "Jiangzhao"), ("g28", "confirmed", "Jiangzhao"),
            ("g29", "confirmed", "Jiangzhao"), ("g80", "confirmed", "Jiangzhao")]
    assert group_rows(rows, names.get) == [
        ("g28", "confirmed", "Jiangzhao"), ("g29", "changed, confirmed", "Jiangzhao"),
        ("g80", "confirmed", "Jiangzhao")]


def test_sync_window_names_transcripts_first_and_both_on_one_row():
    """qian 2026-11-26: transcript first, then the gene's name; a gene changed by
    you and a teammate is one row, not two; the conflict copy is not named."""
    from types import SimpleNamespace as NS

    from genomebrowser.widgets.team_safety import gene_title, join_both

    g = NS(id="g80", name="bghG0000520", transcripts=[
        NS(id="t1", name="BLGH_02480-mRNA-1"), NS(id="t1.Jiangzhao",
                                                  name="BLGH_02480-mRNA-1.Jiangzhao")])
    assert gene_title(g) == "BLGH_02480-mRNA-1 (bghG0000520)"
    assert gene_title(NS(id="g", name="", transcripts=[])) == "g"
    rows = [("g80", "changed", "you"), ("g80", "changed", "Jiangzhao"),
            ("g81", "confirmed", "Anna")]
    assert join_both(rows, {"g80"}) == [
        ("g80", "changed by both", "you, Jiangzhao"), ("g81", "confirmed", "Anna")]


def test_history_words_number_exons_and_say_the_approval():
    """qian 2026-11-26: exons by number in transcript order, and the approval always
    said, also one an edit took away."""
    from genome_vcs import diff as vdiff

    a = ("c\t.\tgene\t100\t900\t.\t-\t.\tID=g\n"
         "c\t.\tmRNA\t100\t900\t.\t-\t.\tID=t;Parent=g\n"
         "c\t.\texon\t100\t300\t.\t-\t.\tParent=t\n"
         "c\t.\texon\t500\t900\t.\t-\t.\tParent=t\n")
    b = a.replace("100\t300", "150\t300").replace(
        "ID=t;Parent=g", "ID=t;Parent=g;approved_by=Anna;approved_at=2026-11-26T11:47:00Z")
    got = vdiff.describe_plain(a, b)
    assert got[0].startswith("Approved by Anna") and "approving again" in got[0], got
    assert "Exon 2 end moved: 100 → 150 (now 150-300)" in got, got
    c = b.replace("approved_by=Anna", "status=Approved;approved_by=Anna")
    assert vdiff.describe_plain(a, c)[0].startswith("Approved by Anna, "), c


def test_history_draws_a_restore_as_a_jump(qapp, tmp_path, monkeypatch):
    """qian 2026-11-26: a restore jumps back to its point (dashed line, the point
    tinted when the restore row is picked), the rows it took back are greyed, and
    each dot has its member's colour."""
    from genomebrowser.widgets.team_ui import DOT_ROLE, JUMP_ROLE, HistoryDialog

    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t = g.track()
    repo = g.team.repo(t)
    assert g.team.sync(), said
    made = []
    for end in (2500, 2400):
        t.doc.set_exon_edge("t3", 0, "end", end)
        t.sync()
        g.save_track(t)
        g.team._commit_pending(t, repo)
        made.append(repo.head_commit())
    mid, later = made
    assert mid != later
    monkeypatch.setattr(g.team, "ask_yes", lambda *a, **k: True)
    d = HistoryDialog(g.team, repo)

    def ids():
        return [getattr(c, "id", None) or (c.get("commit") if isinstance(c, dict)
                                           else None) for c in d.rows]

    d.table.selectRow(ids().index(mid))
    d._restore_any()
    restored = repo.head_commit()
    rows = ids()
    top, back = rows.index(restored), rows.index(mid)
    assert (top, back) in d._jumps, (d._jumps, top, back)
    assert (0, "start") in d.table.item(top, 0).data(JUMP_ROLE)
    assert any(k == "end" for _l, k in d.table.item(back, 0).data(JUMP_ROLE))
    assert d.table.item(top, 0).data(DOT_ROLE) == g.team.color_of("Bob", repo)
    between = rows.index(later)               # taken back by the restore: greyed
    assert top < between < back and between in d._set_aside
    assert d.table.item(between, 2).font().italic()
    d.table.selectRow(between)
    d.table.selectRow(top)
    assert d._lit and d._lit[0] == back
    assert "Went back to:" in d.details.toPlainText()
    d.resize(900, 520)
    d.show()
    qapp.processEvents()
    d.grab().save(os.environ.get("JUMP_SHOT", str(tmp_path / "j.png")))


def test_history_draws_the_path_and_shows_ids(qapp, tmp_path, monkeypatch):
    """qian 2026-11-26: History shows each save point's ID and the path of the
    Syncs like a git tree (Bob's and Alice's lines meet at a Sync)."""
    from genomebrowser.widgets.team_ui import GRAPH_ROLE, HistoryDialog, pending_changes

    g, a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    t, at = g.track(), a.track()
    assert g.team.sync(), said
    t.doc.set_exon_edge("t3", 0, "end", 2500)
    t.sync()
    at.doc.set_exon_edge("t1", 0, "end", 1450) if at.doc.tx_gene.get("t1") else None
    at.sync()
    assert a.team.sync(), said
    assert g.team.sync(), said
    t.doc.set_exon_edge("t3", 0, "end", 2400)
    t.sync()
    g.save_track(t)
    repo = g.team.repo(t)
    d = HistoryDialog(g.team, repo, pending=pending_changes(t, repo))
    ids = d.table.columnCount() - 1
    assert d.table.horizontalHeaderItem(ids).text() == "ID"
    first = next(r for r, c in enumerate(d.rows) if not isinstance(c, dict)
                 and not c.id.startswith("pending:"))
    assert d.table.item(first, ids).text() == d.rows[first].short
    graph = [d.table.item(r, 0).data(GRAPH_ROLE) for r in range(len(d.rows))]
    assert graph[0][0] == 0 and graph[0][4].startswith("pending:")
    assert any(len(x[3]) == 2 for x in graph if x[0] is not None), graph   # a merge
    assert max(len(x[1]) for x in graph) >= 2, graph                        # two lines
    d.resize(900, 520)
    d.show()
    qapp.processEvents()
    d.grab().save(os.environ.get("HISTORY_SHOT", str(tmp_path / "h.png")))


def test_one_name_on_two_computers_shows_a_red_sign(qapp, tmp_path, monkeypatch):
    """qian 2026-11-26: a member active on two computers gets a red sign after the
    name (Team panel header and Members), with which computer and what to do."""
    import datetime as dt

    from genomebrowser.widgets import team_ui

    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    assert g.team.sync(), said
    now = dt.datetime.now(dt.timezone.utc).isoformat()
    old = (dt.datetime.now(dt.timezone.utc) - dt.timedelta(hours=5)).isoformat()
    g.team._other_pcs = [{"id": "lab", "host": "Lab iMac", "last": now}]
    g.refresh()
    panel = g.team_panel
    assert not panel.two_pc.isHidden()
    tip = " ".join(panel.two_pc.tip_lines)
    assert "Your name is active on two computers" in tip and "Lab iMac" in tip, tip
    assert "Sync on the other computer first" in tip
    if os.environ.get("TWO_PC_SHOT"):
        panel.resize(320, 200)
        panel.show()
        qapp.processEvents()
        panel.grab().save(os.environ["TWO_PC_SHOT"])
    g.team._other_pcs = []
    g.refresh()
    assert panel.two_pc.isHidden()
    assert [c["id"] for c in team_ui.active_computers(
        {"a": {"last": now}, "b": {"last": old}})] == ["a"]      # 3 hours at most
    repo = g.team.repo(g.track())
    folder = g.team.folder(repo)
    folder.seen("Alice", "pc1", "Alice's Mac")
    folder.seen("Alice", "pc2", "Lab iMac")
    g.team_panel._members_key = None
    g.refresh()
    rows_ = {r.name: r for r in g.team_panel.member_rows}
    assert rows_["Alice"].two_pc is not None and rows_["Bob"].two_pc is None
    assert "Lab iMac" in rows_["Alice"].two_pc.toolTip()
    dlg = team_ui.MembersDialog(g.team, folder, "Bob")
    rows = {dlg.table.item(r, 0).text(): r for r in range(dlg.table.rowCount())}
    alice = dlg.table.item(rows["Alice"], 0)
    assert not alice.icon().isNull() and "Lab iMac" in alice.toolTip()
    assert dlg.table.item(rows["Bob"], 0).icon().isNull()


def test_right_click_on_name_or_photo_shows_the_shared_file(qapp, tmp_path, monkeypatch):
    """qian 2026-11-26: the header's hover says right-click shows the shared file;
    it does, on the name and on the photo."""
    from PySide6.QtCore import QEvent, QPoint, QPointF, Qt
    from PySide6.QtGui import QContextMenuEvent, QMouseEvent

    g, _a, said, _texts, _keep = _team(qapp, tmp_path, monkeypatch)
    assert g.team.sync(), said
    g.refresh()
    panel = g.team_panel
    shown = []
    monkeypatch.setattr(panel, "_shared_menu", lambda pos: shown.append(pos))
    panel.show()
    qapp.processEvents()
    qapp.sendEvent(panel.me, QContextMenuEvent(QContextMenuEvent.Reason.Mouse,
                                               QPoint(3, 3)))
    assert len(shown) == 1
    photo = panel.avatar_host.itemAt(0).widget()
    press = QMouseEvent(QEvent.Type.MouseButtonPress, QPointF(5, 5), QPointF(5, 5),
                        Qt.MouseButton.RightButton, Qt.MouseButton.RightButton,
                        Qt.KeyboardModifier.NoModifier)
    photo.mousePressEvent(press)
    assert len(shown) == 2
    assert "Right-click the name or the photo" in " ".join(panel.me.tip_lines)
    # the menu itself (qian 2026-11-26): photo first, then files, then the windows
    words = [a.text() for a in panel.header_menu().actions() if a.text()]
    assert words[0] == "Choose a photo…"
    assert "Copy the shared file's path" in words and "Sync with team" in words
    assert {"History…", "Members…", "Team settings…"} <= set(words), words
    assert any(w.startswith("Show my local folder in ") for w in words)
