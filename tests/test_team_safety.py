"""Team Sync made safer, borrowed from git (qian 2026-11-23): a lock in the shared
folder, a health check and a whole-file write, a local backup of the team files, Undo
last Sync, confirmed genes only a manager deletes, a preview, named versions, who made
each exon, names on trust (no passwords), restore points of the whole team, and
confirmations kept in an exported GFF3."""

from __future__ import annotations

import os
import sqlite3
import time

from genome_vcs import Repository, team_files
from genome_vcs import serialization as vser
from genome_vcs.repository import check_file
from tests.test_team import GFF, _panel, _wait


# -- the shared folder's files -------------------------------------------------------


def _folder(tmp_path):
    shared = tmp_path / "ann.team.gvcs"
    shared.write_text("")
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
    os.utime(folder.root / folder.LOCK, (old, old))
    assert folder.lock_holder() is None
    c = folder.try_lock("Alice", "mac")
    assert c and folder.lock_holder()["name"] == "Alice"


def test_team_files_are_backed_up_and_rebuild_a_lost_folder(tmp_path):
    folder = _folder(tmp_path)
    folder.add_comment("Alice", "look at g2", about={"gene": "g2"})
    dest = tmp_path / "backup"
    folder.backup_to(dest)
    assert (dest / "latest" / "team.json").is_file()
    assert len(list((dest / "days").iterdir())) == 1
    # the shared folder is gone: a new one gets everything back
    new = team_files.TeamFolder(tmp_path / "new" / "ann.team.gvcs")
    assert not new.exists()
    assert new.restore_from(dest / "latest") >= 2
    assert new.members().keys() == {"Bob", "Alice"} and new.managers() == ["Bob"]
    assert any("look at g2" in str(th) for th in new.threads())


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
    shared = repo.make_shared(tmp_path / "shared" / "ann.team.gvcs")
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
    shared = next(shared_dir.glob("*.gvcs"))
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
    assert (g.team.backup_dir(repo) / "latest" / "team.json").is_file()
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
    assert a.team.switch_member("Bob")
    assert arepo.user == "Bob"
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
    (folder.root / folder.LOCK).write_text(json.dumps(
        {"name": "Alice", "token": "t", "pid": proc.pid, "machine": socket.gethostname()}))
    assert folder.lock_holder() is None and folder.try_lock("Bob")
    shared = folder.shared
    odd = [shared.with_name("ann.team (Alice's conflicted copy 2026-11-24).gvcs"),
           shared.with_name("ann.team (Konflikt Bob).gvcs")]
    for p in odd + [shared.with_name("ann.team.backup.gvcs")]:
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
    assert not odd.exists() and (folder.root / "old" / odd.name).is_file()
    assert any("conflicted" in e["text"] for e in folder.activity(20))
