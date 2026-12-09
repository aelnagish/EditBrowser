"""The Team menu on genome_vcs, end to end: bob starts a team project in GenomeBrowser and
shares it in a folder; alice joins from that folder in GenomeBrowser; both edit; bob gets
her work, settles the conflict, and shares the result."""

from __future__ import annotations

import time

from genome_vcs import Repository, team_files

BLOCK = [0]          # genes per block the manager picks when the team starts (0: none)

GFF = "".join(
    f"c\t.\tgene\t{a}\t{b}\t.\t+\t.\tID=g{k}\n"
    f"c\t.\tmRNA\t{a}\t{b}\t.\t+\t.\tID=t{k};Parent=g{k}\n"
    f"c\t.\texon\t{a}\t{b}\t.\t+\t.\tParent=t{k}\n"
    for k, (a, b) in enumerate([(100, 400), (1000, 1400), (2000, 2600)], 1))


def _panel(qapp, folder, gff):
    from genomebrowser.backends import genome_tracks as gt
    from genomebrowser.widgets import contig_view as cv

    folder.mkdir(exist_ok=True)
    (folder / "g.fa").write_text(">c\n" + "ACGT" * 1000 + "\n")
    tracks = []
    if gff:
        (folder / "ann.gff3").write_text(gff)
        tracks = [{"path": str(folder / "ann.gff3")}]
    session = folder / "g.rvgb"
    gt.write_session(session, folder / "g.fa", tracks)
    panel = cv.ContigViewPanel(session)
    panel.resize(900, 500)
    panel.show()
    panel._rail.show_page("team")          # the Team page in front
    return panel


def _wait(qapp, panel, n):
    t0 = time.time()
    while (len(panel.canvas.tracks) < n or not panel._tracks_btn.isEnabled()) \
            and time.time() - t0 < 10:
        qapp.processEvents()


def test_two_curators_in_genomebrowser(qapp, tmp_path, monkeypatch):
    from genomebrowser.widgets import team_ui

    said = []
    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (BLOCK[0], True))
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append("!" + a[2]))
    texts, folders, files, items = [], [], [], []
    monkeypatch.setattr(team_ui.QInputDialog, "getText",
                        lambda *a, **k: (texts.pop(0), True))
    monkeypatch.setattr(team_ui.QInputDialog, "getItem",
                        lambda _p, _t, _l, opts, *a, **k: (
                            next(x for x in opts if items[0] in x), True))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: folders.pop(0))
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (files.pop(0), ""))
    monkeypatch.setattr(team_ui.ConflictDialog, "exec", lambda self: (
        self.choice["g2"].setCurrentIndex(1), 1)[1])
    monkeypatch.setattr(team_ui.HistoryDialog, "exec", lambda self: 0)
    monkeypatch.setattr(team_ui.TeamMenu, "_text", lambda self, title, text: said.append(text))

    # bob: a team project, shared in a folder
    bob = _panel(qapp, tmp_path / "bob", GFF)
    _wait(qapp, bob, 1)
    bob.genes.start_editing(0)
    _wait(qapp, bob, 2)
    g = bob.genes
    t = g.track()
    shared_dir = tmp_path / "shared"
    shared_dir.mkdir()
    texts += ["Bob"]
    folders += [str(shared_dir)]
    g.team.setup()
    repo = g.team.repo(t)
    assert repo.head == "curator/Bob" and t.doc.curator == "Bob", said
    shared = next(shared_dir.glob("*_team_history_db.sqlite"))
    assert shared.name in said[-1] and "branch" not in said[-1]

    # alice: joins in her own GenomeBrowser, with no annotation open
    alice = _panel(qapp, tmp_path / "alice", "")
    _wait(qapp, alice, 0)
    files += [str(shared)]
    folders += [str(tmp_path / "alice" / "copy")]
    team = team_files.TeamFolder(shared)
    assert team.managers() == ["Bob"]      # who makes the team is its first manager
    team.add_member("Alice", by="Bob")     # … and puts the names in the list
    items[:] = ["Alice"]                   # she picks hers from the list
    alice.genes.team.join()
    _wait(qapp, alice, 1)
    a = alice.genes
    at = a.track()
    assert at is not None and at.path.parent == tmp_path / "alice" / "copy", said
    arepo = a.team.repo(at)
    assert arepo.head == "curator/Alice"
    at.doc.set_exon_edge("t2", 0, "end", 1500)
    at.doc.set_tag("t1", "Approved")
    at.sync()
    texts += ["alice's fixes"]
    a.team.commit()
    a.team.push()
    assert "Shared" in said[-1], said

    # bob: his own edit of g2, then her work
    t.doc.set_exon_edge("t2", 0, "end", 1450)
    t.sync()
    a.team.changes()
    items[:] = ["Alice"]
    g.team.get_work()                       # g2: changed differently by both
    assert not repo.merging(), said         # nothing stops: both versions are kept
    [two] = repo.two_versions()
    assert two.unit == "g2" and {two.shown_by, two.kept_by} == {"Alice", "Bob"}
    assert "both versions are kept" in said[-1], said
    g.refresh()
    assert "1 Sync conflict (with Alice)" in g.team_panel.waiting_lines()
    hover = dict(g.team.hover_rows(t, type("I", (), {"info": {"_gid": "g2"}})()))
    assert "settle in Team" in hover["Two versions"]
    # the dialog: Bob is one of the two, so he may settle; he takes hers
    dlg = team_ui.TwoVersionsDialog(g.team, repo)
    assert dlg.keep.isEnabled() and dlg.other.isEnabled() and dlg.table.rowCount() == 1
    # mainly a list (qian 2026-11-26): gene, where, with whom; the track shows the rest
    assert {dlg.keep.text(), dlg.other.text()} == {"Keep mine", "Keep Alice's"}
    assert [dlg.table.horizontalHeaderItem(k).text() for k in range(4)] == [
        "Gene", "Where", "With", "Note"]
    assert dlg.table.item(0, 0).text() == "t2" and dlg.table.item(0, 2).text() == "Alice"
    assert dlg.table.item(0, 1).text().startswith("c:")
    gone = []
    monkeypatch.setattr(g.team, "_go_to", gone.append)
    dlg.table.clearSelection()
    dlg.table.selectRow(0)                  # picking a row shows the gene on the track
    assert gone == [dlg.table.item(0, 1).text()], gone
    assert g.team.mode_genes(t, "conflicts") == {"g2"}      # the Curate list's filter
    import os as _os
    if _os.environ.get("CONFLICT_SHOT"):
        dlg.show()
        qapp.processEvents()
        dlg.grab().save(_os.environ["CONFLICT_SHOT"])
    dlg._settle("shown" if two.shown_by == "Alice" else "kept")
    assert dlg.table.rowCount() == 0 and repo.two_versions() == []
    assert t.doc.find("t2")[1].exons == [(999, 1500)]
    assert t.doc.find("t1")[1].tag == "Approved"
    g.team.push()
    assert "Shared" in said[-1], said
    # history and the rail
    assert {c.author for c in repo.log()} == {"Bob", "Alice"}
    menu = team_ui.QMenu()
    g.team.fill(menu)
    assert menu.actions()[0].text() == "Bob"
    g.refresh()
    assert not g.team_section.holder.isHidden()
    assert g.team_panel.me.full_text() == "Bob"
    about = "\n".join(g.team_panel.me.tip_lines)      # branch and shared file: on hover
    assert "Branch: curator/Bob" in about and shared.name in about
    assert g.team_panel.buttons["push"].isEnabled()
    assert not g.team_panel.buttons["setup"].isEnabled()

    # alice gets the merged work: the same annotation on both sides
    items[:] = ["Bob"]
    a.team.get_work()
    assert at.doc.find("t2")[1].exons == [(999, 1500)]
    assert Repository.find(at.path).diff("curator/Bob", None) == []
    for p in (bob, alice):
        p.close()


def test_sync_with_team_and_the_panel(qapp, tmp_path, monkeypatch):
    """Sync does save point + get everyone's work + share in one go; the panel shows
    who has new work and what is waiting."""
    from genomebrowser.widgets import team_ui

    said = []
    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (BLOCK[0], True))
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append("!" + a[2]))
    texts, folders, files = [], [], []
    monkeypatch.setattr(team_ui.QInputDialog, "getText",
                        lambda *a, **k: (texts.pop(0) if texts else "", True))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: folders.pop(0))
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (files.pop(0), ""))
    monkeypatch.setattr(team_ui.ConflictDialog, "exec", lambda self: (
        self.choice["g2"].setCurrentIndex(1), 1)[1])

    bob = _panel(qapp, tmp_path / "bob", GFF)
    _wait(qapp, bob, 1)
    bob.genes.start_editing(0)
    _wait(qapp, bob, 2)
    g = bob.genes
    t = g.track()
    shared_dir = tmp_path / "shared"
    shared_dir.mkdir()
    texts += ["Bob"]
    folders += [str(shared_dir)]
    g.team.setup()
    shared = next(shared_dir.glob("*_team_history_db.sqlite"))

    alice = _panel(qapp, tmp_path / "alice", "")
    _wait(qapp, alice, 0)
    files += [str(shared)]
    folders += [str(tmp_path / "alice" / "copy")]
    team_files.TeamFolder(shared).add_member("Alice", by="Bob")
    monkeypatch.setattr(team_ui.QInputDialog, "getItem",
                        lambda _p, _t, _l, opts, *a, **k: ("Alice", True))
    alice.genes.team.join()
    _wait(qapp, alice, 1)
    a = alice.genes
    at = a.track()
    at.doc.set_exon_edge("t2", 0, "end", 1500)
    at.doc.set_tag("t3", "Approved")
    at.sync()
    a.team.sync()
    assert "shared" in a.team.last_result, said

    # bob: an edit of his own on g1, then Sync brings Alice's g2 and t3 in
    t.doc.set_tag("t1", "Approved")
    t.sync()
    g.refresh()
    g.team_section.set_open(True)
    g.team.repo(t).fetch()                 # what Bob's panel knows after a check
    g.team._overview_key = None
    g.refresh()
    p = g.team_panel
    assert p.body.isVisibleTo(p) and not p.intro.isVisibleTo(p)
    assert p.me.full_text() == "Bob"
    lines = p.waiting_lines()
    assert any("not shared" in x for x in lines), lines
    assert any("New work from Alice" in x for x in lines), lines
    g.team.sync()
    assert t.doc.find("t2")[1].exons == [(999, 1500)]
    assert t.doc.find("t3")[1].tag == "Approved"
    assert t.doc.find("t1")[1].tag == "Approved"
    assert "got" in g.team.last_result and "Alice" in g.team.last_result, g.team.last_result
    g.refresh()
    lines = p.waiting_lines()
    assert lines == ["Up to date"], lines
    # what waits for his Confirm is counted under each curator's name
    got = {r.name: r.news_text() for r in p.member_rows}
    assert got["Alice"].startswith("1 to confirm") or got["Alice"] == "2 to confirm", got
    assert sum(int(x.split(" to confirm")[0].split()[-1]) for x in got.values()
               if "to confirm" in x) == 2, got
    # the history notes are written from what changed, under the author's name
    notes = [(c.author, c.message) for c in g.team.repo(t).log()]
    assert ("Alice", "Alice: 2 genes (g2, g3)") in notes, notes
    assert ("Bob", "Bob: 1 gene (g1)") in notes, notes
    # progress: checked genes out of all, who checked them, and the starting count
    got = g.progress_counts()
    assert (got["done"], got["total"], got["start"]) == (2, 3, 3), got
    assert got["by"] == {"Alice": 1, "Bob": 1}, got
    assert g.panel.progress.text.startswith("Checked 2 of 3 genes"), g.panel.progress.text

    # both change g2: Alice's Sync does not stop; both versions are kept and shared
    t.doc.set_exon_edge("t2", 0, "end", 1450)
    t.sync()
    g.team.sync()
    at.doc.set_exon_edge("t2", 0, "end", 1300)   # 150 bp apart: not the same model
    at.sync()
    a.team.sync()
    assert "both versions are kept" in a.team.last_result, a.team.last_result
    arepo = a.team.repo(at)
    assert not arepo.merging()
    [two] = arepo.two_versions()
    # Which one is shown: the block holder's, else the one edited on the later day
    # (edits are stamped with the UTC date, qian 2026-11-26), else the same pick on
    # every computer. Both edits here are made on one day.
    shown, kept = two.shown_by, two.kept_by
    assert {shown, kept} == {"Alice", "Bob"}
    model = {"Alice": [(999, 1300)], "Bob": [(999, 1450)]}
    assert at.doc.find("t2")[1].exons == model[shown]
    a.refresh()
    assert "1 Sync conflict (with Bob)" in a.team_panel.waiting_lines()
    # Bob's next Sync shows him the same; a third curator could look but not settle
    g.team.sync()
    assert [x.unit for x in g.team.repo(t).two_versions()] == ["g2"]
    assert t.doc.find("t2")[1].exons == model[shown]
    # both versions are on the track as separate transcripts, each with its name
    # (qian 2026-11-26)
    assert t.doc.find(f"t2.{kept}")[1].exons == model[kept]
    labels = g.team.curator_labels(t)
    assert labels["t2"] == f"Sync conflict: {shown}'s version", labels
    assert labels[f"t2.{kept}"] == f"Sync conflict: {kept}'s version", labels
    # everyone can solve a Sync conflict (qian 2026-11-26)
    assert a.team.two_is_mine(arepo, type("X", (), {"shown_by": "Carol",
                                                    "kept_by": "Dave"})())
    # Alice asks a manager (Bob made the team: he is one); then takes Bob's version
    assert a.team.ask_manager("g2") and arepo.two_versions()[0].ask == "Alice"
    assert a.team.settle_two("g2", "kept" if kept == "Bob" else "shown")
    assert at.doc.find("t2")[1].exons == [(999, 1450)]
    a.team.sync()
    g.team.sync()
    assert g.team.repo(t).two_versions() == []
    # any version can be written out as a plain GFF3
    out = tmp_path / "alice_version.gff3"
    monkeypatch.setattr(team_ui.QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), ""))
    assert g.team.export_version("curator/Alice", "Alice")
    from genomebrowser.backends import gene_models as gm

    assert gm.GeneDocument(out, journal=False).find("t2")[1].exons == [(999, 1450)]
    first = g.team.repo(t).log()[-1]
    assert g.team.export_version(first.id, "first")
    assert gm.GeneDocument(out, journal=False).find("t2")[1].exons == [(999, 1400)]
    # a new conflict on g2, solved by deleting one version's transcript (anyone may)
    t.doc.set_exon_edge("t2", 0, "end", 1460)
    t.sync()
    g.team.sync()
    at.doc.set_exon_edge("t2", 0, "end", 1250)
    at.sync()
    a.team.sync()
    g.team.sync()
    alices = [x.id for x in t.doc.genes["g2"].transcripts
              if x.attrs.get("sync_conflict") == "Alice"]
    assert len(alices) == 1 and len(t.doc.genes["g2"].transcripts) == 2
    t.doc.delete_transcript(alices[0])                 # Alice's goes: Bob's stays
    t.sync()
    assert g.team.solve_conflicts(t, ["g2"]) == ["g2"]
    tr = t.doc.find("t2")[1]
    assert tr.exons == [(999, 1460)] and "sync_conflict" not in tr.attrs
    assert g.team.two_versions(g.team.repo(t)) == []
    g.team.sync()
    a.team.sync()
    assert at.doc.find("t2")[1].exons == [(999, 1460)] and arepo.two_versions() == []
    for w in (bob, alice):
        w.close()


def test_join_refuses_a_copy_inside_the_shared_folder(qapp, tmp_path, monkeypatch):
    from genome_vcs import Repository
    from genomebrowser.widgets import team_ui

    said = []
    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (BLOCK[0], True))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append(a[2]))
    shared_dir = tmp_path / "shared"
    shared_dir.mkdir()
    (tmp_path / "ann.gff3").write_text(GFF)
    repo = Repository.init(tmp_path / "ann.gff3", "Bob")
    shared = repo.make_shared(shared_dir / "ann_team_history_db.sqlite")
    repo.close()
    p = _panel(qapp, tmp_path / "alice", "")
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (str(shared), ""))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: str(shared_dir))
    p.genes.team.join()
    assert said and "outside the shared folder" in said[0]
    assert sorted(x.name for x in shared_dir.iterdir()) == ["ann_team_history_db.sqlite"]
    p.close()


def test_a_lost_shared_copy_is_made_again_with_everyones_work(tmp_path):
    """The shared copy is deleted: one curator makes a new one from their copy, with
    the teammates' work they had synced, and the others carry on with it."""
    from genome_vcs import Repository

    (tmp_path / "bob").mkdir()
    (tmp_path / "bob" / "ann.gff3").write_text(GFF)
    bob = Repository.init(tmp_path / "bob" / "ann.gff3", "Bob")
    bob.create_branch("curator/Bob")
    bob.switch("curator/Bob")
    shared = bob.make_shared(tmp_path / "s1" / "ann_team_history_db.sqlite")
    alice = Repository.clone(shared, tmp_path / "alice", "Alice")
    alice.create_branch("curator/Alice")
    alice.switch("curator/Alice")
    text = alice.working.read_text().replace("\t2600\t", "\t2700\t")
    alice.working.write_text(text)
    a_cid = alice.commit("alice")
    alice.push()
    bob.fetch()                                  # Bob has seen Alice's work
    shared.unlink()                              # the shared copy is lost
    new = bob.make_shared(tmp_path / "s2" / "ann_team_history_db.sqlite")
    other = Repository.open(new)
    assert other.ref("curator/Alice") == a_cid and other.ref("curator/Bob") == bob.ref("curator/Bob")
    other.close()
    alice.remote = str(new)
    assert "curator/Bob" in alice.fetch()
    alice.push()


def test_a_name_already_in_the_team_is_refused(qapp, tmp_path, monkeypatch):
    from genome_vcs import Repository
    from genomebrowser.widgets import team_ui

    said, texts = [], ["bob", "Alice"]
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QInputDialog, "getText", lambda *a, **k: (texts.pop(0), True))
    (tmp_path / "ann.gff3").write_text(GFF)
    repo = Repository.init(tmp_path / "ann.gff3", "Bob")
    repo.create_branch("curator/Bob")
    shared = repo.make_shared(tmp_path / "shared" / "ann_team_history_db.sqlite")
    repo.close()
    p = _panel(qapp, tmp_path / "alice", "")
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (str(shared), ""))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: str(tmp_path / "alice" / "copy"))
    monkeypatch.setattr(team_ui.TeamMenu, "_is_me", lambda self, name, computers=None: False)
    p.genes.team.join()
    assert any("already uses the name" in x for x in said), said
    _wait(qapp, p, 1)
    assert p.genes.team.repo(p.genes.track()).head == "curator/Alice"
    p.close()


def test_the_same_curator_on_a_second_computer(qapp, tmp_path, monkeypatch):
    """Bob joins again from another computer under his own name: that copy carries on
    with his branch and the work he shared from the first one."""
    from genome_vcs import Repository
    from genomebrowser.widgets import team_ui

    said, texts = [], ["Bob"]
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QInputDialog, "getText", lambda *a, **k: (texts.pop(0), True))
    monkeypatch.setattr(team_ui.TeamMenu, "_is_me", lambda self, name, computers=None: True)
    (tmp_path / "pc1").mkdir()
    (tmp_path / "pc1" / "ann.gff3").write_text(GFF)
    pc1 = Repository.init(tmp_path / "pc1" / "ann.gff3", "Bob")
    pc1.create_branch("curator/Bob")
    pc1.switch("curator/Bob")
    shared = pc1.make_shared(tmp_path / "shared" / "ann_team_history_db.sqlite")
    text = (tmp_path / "pc1" / "ann.gff3").read_text().replace("\t1400\t", "\t1450\t")
    (tmp_path / "pc1" / "ann.gff3").write_text(text)
    pc1.commit("on the first computer")
    pc1.push()
    pc1.close()
    p = _panel(qapp, tmp_path / "pc2", "")
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (str(shared), ""))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: str(tmp_path / "pc2" / "copy"))
    p.genes.team.join()
    assert not any("already uses the name" in x for x in said), said
    _wait(qapp, p, 1)
    t = p.genes.track()
    assert p.genes.team.repo(t).head == "curator/Bob"
    assert t.doc.find("t2")[1].exons[-1][1] == 1450
    p.close()


def test_editing_on_a_teammates_branch(tmp_path):
    """Bob switches to Alice's branch and changes a gene there: his Sync shares onto
    her branch, and her next Sync brings his change into her copy (no refusal)."""
    from genome_vcs import Repository
    from genome_vcs.repository import SHARED

    (tmp_path / "bob").mkdir()
    (tmp_path / "bob" / "ann.gff3").write_text(GFF)
    bob = Repository.init(tmp_path / "bob" / "ann.gff3", "Bob")
    shared = bob.make_shared(tmp_path / "s" / "ann_team_history_db.sqlite")
    alice = Repository.clone(shared, tmp_path / "alice", "Alice")
    alice.create_branch("curator/Alice")
    alice.switch("curator/Alice")
    alice.push()
    bob.fetch()
    bob.switch("curator/Alice")                       # Bob on Alice's branch
    bob.working.write_text(bob.working.read_text().replace("\t400\t", "\t450\t"))
    bob.commit("bob on alice's branch")
    bob.push()
    # Alice changes another gene; her Sync = commit, merge shared/<her branch>, push
    alice.working.write_text(alice.working.read_text().replace("\t2600\t", "\t2700\t"))
    alice.commit("alice")
    alice.fetch()
    alice.merge(SHARED + "curator/Alice")
    alice.push()
    text = alice.working.read_text()
    assert "\t450\t" in text and "\t2700\t" in text
    assert {c.author for c in alice.log()} >= {"Bob", "Alice"}


def test_contributions_count_who_did_what(tmp_path):
    """Approved without a change, modified (and what), new and deleted genes, each
    counted for the curator who did it."""
    from genome_vcs import Repository

    f = tmp_path / "ann.gff3"
    f.write_text(GFF)
    repo = Repository.init(f, "Boss")
    text = f.read_text()
    # Alice approves g1 as it is and moves an exon edge of g2
    text = text.replace("ID=t1;Parent=g1", "ID=t1;Parent=g1;status=Approved")
    text = text.replace("ID=g1\n", "ID=g1;last_curator=Alice;last_edited=2026-11-12\n")
    text = text.replace("\t1400\t", "\t1450\t")
    text = text.replace("ID=g2\n", "ID=g2;last_curator=Alice;last_edited=2026-11-12\n")
    f.write_text(text)
    repo.commit("alice", "Alice")
    # Bob deletes g3 and adds g4
    text = "".join(ln for ln in f.read_text().splitlines(True) if "g3" not in ln and "t3" not in ln)
    text += ("c\t.\tgene\t3000\t3300\t.\t+\t.\tID=g4;last_curator=Bob\n"
             "c\t.\tmRNA\t3000\t3300\t.\t+\t.\tID=t4;Parent=g4\n"
             "c\t.\texon\t3000\t3300\t.\t+\t.\tParent=t4\n")
    f.write_text(text)
    repo.commit("bob", "Bob")
    got = repo.contributions()
    a, b = got["Alice"], got["Bob"]
    assert (a["approved"], a["modified"], a["new"], a["deleted"]) == (1, 1, 0, 0), a
    assert a["what"] == {"exons": 1}, a
    assert (b["approved"], b["modified"], b["new"], b["deleted"]) == (0, 0, 1, 1), b
    assert got == repo.contributions(working=True)
    assert repo.start_units() == 3


def test_the_team_folder_keeps_names_roles_and_computers(tmp_path):
    team = team_files.TeamFolder(tmp_path / "ann_team_history_db.sqlite")
    assert not team.exists() and team.is_manager("Anyone")    # no list yet: all may
    team.add_member("Bob", team_files.MANAGER)
    team.add_member("Alice", by="Bob")
    assert team.exists() and not (tmp_path / "ann_team_history_db.sqlite.team").exists()
    assert team.managers() == ["Bob"] and team.role("Alice") == "curator"
    assert team.is_manager("Bob") and not team.is_manager("Alice")
    try:
        team.add_member("alice")                  # the same name, typed differently
    except ValueError as exc:
        assert "Alice" in str(exc)
    else:
        raise AssertionError("a second spelling of a name was taken")
    # the same name from two computers: each is told about the other
    assert team.seen("Alice", "pc1", "office") == []
    other = team.seen("Alice", "pc2", "laptop")
    assert [o["host"] for o in other] == ["office"]
    assert {c["id"] for c in team.computers("Alice")} == {"pc1", "pc2"}
    assert set(team.everyone()) == {"Alice"}
    # no manager left: anyone can become one
    team.remove_member("Bob")
    assert team.is_manager("Alice")


def test_names_roles_and_the_hover_line(qapp, tmp_path, monkeypatch):
    """The maker of a team is its manager and adds the names; a curator sees the list
    but cannot change it; a second computer under the same name is noticed at Sync;
    hovering a gene says what happened to it."""
    from genomebrowser.widgets import team_ui

    said = []
    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (BLOCK[0], True))
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append("!" + a[2]))
    texts, folders, files = [], [], []
    monkeypatch.setattr(team_ui.QInputDialog, "getText",
                        lambda *a, **k: (texts.pop(0) if texts else "", True))
    monkeypatch.setattr(team_ui.QInputDialog, "getItem",
                        lambda _p, _t, _l, opts, *a, **k: ("Alice", True))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: folders.pop(0))
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (files.pop(0), ""))

    bob = _panel(qapp, tmp_path / "bob", GFF)
    _wait(qapp, bob, 1)
    bob.genes.start_editing(0)
    _wait(qapp, bob, 2)
    g = bob.genes
    t = g.track()
    (tmp_path / "shared").mkdir()
    texts += ["Bob"]
    folders += [str(tmp_path / "shared")]
    g.team.setup()
    repo = g.team.repo(t)
    shared = next((tmp_path / "shared").glob("*_team_history_db.sqlite"))
    team = team_files.TeamFolder(shared)
    assert g.team.is_manager(repo)

    # the manager's dialog: add a name
    dlg = team_ui.MembersDialog(g.team, team, "Bob")
    assert not dlg.add.isHidden() and dlg.names() == ["Bob"]
    from genomebrowser.widgets import team_panel

    monkeypatch.setattr(team_panel, "ask_user", lambda *a, **k: ("Alice", "curator"))
    dlg._add()
    assert dlg.names() == ["Bob", "Alice"] and team.role("Alice") == "curator"

    # alice joins with her name from the list; she is no manager
    alice = _panel(qapp, tmp_path / "alice", "")
    _wait(qapp, alice, 0)
    files += [str(shared)]
    folders += [str(tmp_path / "alice" / "copy")]
    alice.genes.team.join()
    _wait(qapp, alice, 1)
    a = alice.genes
    at = a.track()
    arepo = a.team.repo(at)
    assert arepo.head == "curator/Alice" and not a.team.is_manager(arepo)
    hers = team_ui.MembersDialog(a.team, team, "Alice")
    assert hers.add.isHidden() and hers.become.isHidden()
    assert "Alice" in team.everyone()                 # her computer is on record

    # the same name turns up on another computer: said once, at the next Sync
    team.seen("Alice", "another-pc", "lab-laptop")
    line = a.team._seen(arepo)
    assert "lab-laptop" in line and "tell a manager" in line
    assert a.team._seen(arepo) == ""

    # the hover line of a gene
    def rows(track, gid):
        return dict(a.team.hover_rows(track, type("I", (), {"info": {"_gid": gid}})()))

    assert rows(at, "g1")["Curation"] == "Original, not changed"
    at.doc.set_tag("t1", "Approved")
    at.doc.set_exon_edge("t2", 0, "end", 1500)
    at.sync()
    assert rows(at, "g1")["Curation"].startswith("Original, approved by Alice")
    got = rows(at, "g2")
    assert got["Curation"].startswith("Changed by Alice") and "What" in got, got
    for p in (bob, alice):
        p.close()


def test_blocks_who_works_where(qapp, tmp_path, monkeypatch):
    """The manager sets the block size; curators take blocks themselves; everyone sees
    who holds what on the Blocks track; a change in someone else's block needs a note;
    the block's holder's version is the one shown when two versions meet."""
    from genomebrowser.widgets import team_ui

    said = []
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append("!" + a[2]))
    texts, folders, files = [], [], []
    monkeypatch.setattr(team_ui.QInputDialog, "getText",
                        lambda *a, **k: (texts.pop(0) if texts else "", True))
    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (1, True))
    monkeypatch.setattr(team_ui.QInputDialog, "getItem",
                        lambda _p, _t, _l, opts, *a, **k: ("Alice", True))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: folders.pop(0))
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (files.pop(0), ""))

    bob = _panel(qapp, tmp_path / "bob", GFF)
    _wait(qapp, bob, 1)
    bob.genes.start_editing(0)
    _wait(qapp, bob, 2)
    g = bob.genes
    t = g.track()
    (tmp_path / "shared").mkdir()
    texts += ["Bob"]
    folders += [str(tmp_path / "shared")]
    g.team.setup()                                   # asks the block size: 1 gene
    repo = g.team.repo(t)
    shared = next((tmp_path / "shared").glob("*_team_history_db.sqlite"))
    team = team_files.TeamFolder(shared)
    assert team.block_size() == 1
    blocks = g.team.blocks(repo)
    assert len(blocks) == 3 and blocks.of("g2") == 2

    # bob takes a block: it is his at once, on the panel and on the Blocks track
    g.refresh()
    p = g.team_panel
    assert not hasattr(p, "blocks_text")          # blocks are not listed in the Team page
    assert "You hold no block yet" in g.team.block_info(repo)["text"]
    assert "0 of 3 blocks taken" in g.team.block_info(repo)["text"]
    g.team.take_block()
    [mine] = g.team.my_blocks(repo)
    g.refresh()
    assert f"Block {mine}: 1 genes" in g.team.block_info(repo)["text"]
    # the blocks are a band inside the edited track: no separate Blocks track
    assert not any(getattr(x, "team_blocks", False) for x in bob.canvas.tracks)
    spans = t.overlay_spans["c"]
    assert len(spans) == 3
    assert sum(sp[3] is None for sp in spans) == 2         # two Not assigned, grey
    assert sum(sp[2] == "#c3c9d0" for sp in spans) == 2
    assert f"Block {mine} (Bob)" in [sp[4] for sp in spans]
    assert not bob.canvas.grab().isNull()            # the band is drawn
    g.team.set_blocks_shown(False)                   # right-click > Show blocks
    assert not t.overlay_spans
    g.team.set_blocks_shown(True)
    assert len(t.overlay_spans["c"]) == 3
    # a block that is taken cannot be taken again
    assert not team.take("Alice", mine)
    # two curators take the same block before seeing each other: the earlier holds it
    other = next(k for k in (1, 2, 3) if k != mine)
    data = team.person("Alice")
    data["blocks"] = {str(other): {"taken": "2026-01-01T00:00:00Z", "done": ""}}
    team.save_person("Alice", data)
    data = team.person("Bob")
    data["blocks"][str(other)] = {"taken": "2026-01-02T00:00:00Z", "done": ""}
    team.save_person("Bob", data)
    g.team.refresh_claims()
    assert g.team.my_blocks(repo) == [mine]
    assert f"Alice took block {other} a moment before you" in g.team.last_result
    assert team.claims()[other]["name"] == "Alice"
    # finished, and open again
    g.team._go_to_block(blocks.get(mine))
    g.team.finish_block()
    assert team.claims()[mine]["done"]
    g.team.finish_block()
    assert not team.claims()[mine]["done"]

    # bob changes a gene of Alice's block: a warning at the change, once per block
    # (qian 2026-11-26: no note); Sync asks nothing
    gene = blocks.get(other).genes[0]
    tid = "t" + gene[1:]
    t.doc.set_tag(tid, "Needs review")
    t.sync()
    shown = g.team.warn_outside(t)
    assert f"in Alice's block {other}" in shown and shown in said[-1], said
    assert t.doc.find(tid)[1].tag == "Needs review"           # the change stays
    t.doc.set_tag(tid, "Approved")
    assert g.team.warn_outside(t) == ""                       # that block: once
    g.team.sync()
    assert "Synced" in g.team.last_result, (g.team.last_result, said)
    hover = dict(g.team.hover_rows(t, type("I", (), {"info": {"_gid": gene}})()))
    assert hover["Block"] == f"{other} (Alice)"
    # the holder of a block goes first when two versions meet
    owner = g.team.block_owner(repo)
    assert owner(gene) == "Alice" and owner(blocks.get(mine).genes[0]) == "Bob"
    # give a block back
    g.team._go_to_block(blocks.get(mine))
    g.team.give_back_block()
    assert g.team.my_blocks(repo) == [] and mine not in team.claims()
    # an edit in a block nobody has: take it? (qian 2026-11-26) once per block
    free = next(k for k in (1, 2, 3) if k not in team.claims())
    asked = []
    monkeypatch.setattr(g.team, "ask_take_block",
                        lambda gene, k: asked.append((gene, k)) or True)
    gene = blocks.get(free).genes[0]
    t.doc.set_tag("t" + gene[1:], "Needs review")
    t.sync()
    shown = g.team.warn_outside(t)
    assert f"in block {free}, which nobody has taken" in shown and asked[-1][1] == free
    assert team.claims()[free]["name"] == "Bob" and free in g.team.my_blocks(repo)
    t.doc.set_tag("t" + gene[1:], "Approved")
    assert g.team.warn_outside(t) == "" and len(asked) == 1
    g.team._go_to_block(blocks.get(free))
    g.team.give_back_block()
    # a new size with a block taken: that block stays, the free ones are cut again
    held = {k: list(blocks.get(k).genes) for k in team.claims()}
    g.team.set_block_size()
    again = g.team.blocks(repo)
    assert held and {k: list(again.get(k).genes) for k in team.claims()} == held
    assert "taken ones stay as they are" in g.team.last_result
    bob.close()


def test_a_manager_confirms_and_returns(qapp, tmp_path, monkeypatch):
    """Curators check genes; the manager confirms them or returns one with a note; the
    progress bar has both levels; the confirmed version is the official export."""
    from genomebrowser.backends import gene_models as gm
    from genomebrowser.widgets import team_ui

    said = []
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append("!" + a[2]))
    texts, folders, files = [], [], []
    monkeypatch.setattr(team_ui.QInputDialog, "getText",
                        lambda *a, **k: (texts.pop(0) if texts else "", True))
    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (0, True))
    monkeypatch.setattr(team_ui.QInputDialog, "getItem",
                        lambda _p, _t, _l, opts, *a, **k: ("Alice", True))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: folders.pop(0))
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (files.pop(0), ""))

    bob = _panel(qapp, tmp_path / "bob", GFF)
    _wait(qapp, bob, 1)
    bob.genes.start_editing(0)
    _wait(qapp, bob, 2)
    g = bob.genes
    t = g.track()
    (tmp_path / "shared").mkdir()
    texts += ["Bob"]
    folders += [str(tmp_path / "shared")]
    g.team.setup()
    repo = g.team.repo(t)
    shared = next((tmp_path / "shared").glob("*_team_history_db.sqlite"))
    team_files.TeamFolder(shared).add_member("Alice", by="Bob")
    alice = _panel(qapp, tmp_path / "alice", "")
    _wait(qapp, alice, 0)
    files += [str(shared)]
    folders += [str(tmp_path / "alice" / "copy")]
    alice.genes.team.join()
    _wait(qapp, alice, 1)
    a = alice.genes
    at = a.track()
    arepo = a.team.repo(at)

    # alice checks g1 as it is, and changes and checks g2
    at.doc.set_tag("t1", "Approved")
    at.doc.set_exon_edge("t2", 0, "end", 1500)
    at.doc.set_tag("t2", "Approved")
    at.sync()
    a.team.sync()
    # she is no manager: she cannot confirm
    assert not a.team.review_genes(["g1"], "confirmed")
    assert "Only a manager" in said[-1]
    # bob (the manager) gets her work: two genes wait for him
    g.team.sync()
    g.refresh()
    got = {r.name: r.news_text() for r in g.team_panel.member_rows}
    assert sum(int(x.split(" to confirm")[0].split()[-1]) for x in got.values()
               if "to confirm" in x) == 2, got
    dlg = team_ui.ReviewDialog(g.team, t, repo)
    assert dlg.rows == ["g1", "g2"] and dlg.confirm_all.isEnabled()
    assert "Changed by Alice" in dlg.table.item(1, 3).text()
    dlg.table.selectRow(0)
    dlg._word("confirmed", dlg.picked())               # g1 confirmed
    assert dlg.rows == ["g2"]
    texts += ["the exon end has no read support"]
    dlg.table.selectRow(0)
    dlg._word("returned", dlg.picked())                # g2 returned with a note
    assert dlg.rows == []
    got = g.progress_counts()
    assert (got["done"], got["confirmed"]) == (2, 1), got
    assert g.panel.progress.text.endswith("; 1 confirmed"), g.panel.progress.text
    hover = dict(g.team.hover_rows(t, type("I", (), {"info": {"_gid": "g1"}})()))
    assert hover["Approval"].startswith("Confirmed by Bob")
    g.team.sync()

    # alice sees the returned gene with the note, fixes it; it waits for bob again
    a.team.sync()
    a.refresh()
    lines = a.team_panel.waiting_lines()
    # qian 2026-11-25: on the status line, in red; a click lists them with the note
    assert lines[0].startswith("1 approved gene returned to you"), lines
    from genomebrowser.widgets import rail_style as rs

    assert rs.RED in a.team_panel.status.styleSheet()
    back = team_ui.ReturnedDialog(a.team, at, arepo)
    assert back.rows == ["g2"]
    assert back.table.item(0, 2).text() == "Bob"
    assert "no read support" in back.table.item(0, 4).text()
    hover = dict(a.team.hover_rows(at, type("I", (), {"info": {"_gid": "g2"}})()))
    assert "no read support" in hover["Approval"]
    hers = team_ui.ReviewDialog(a.team, at, arepo)
    assert hers.view.currentData() == "returned" and hers.rows == ["g2"]
    assert not hers.confirm.isEnabled() and not hers.ret.isEnabled()
    at.doc.set_exon_edge("t2", 0, "end", 1450)
    at.sync()
    a.team.sync()
    assert a.team.approval(at, arepo)["waiting"] == ["g2"]
    assert a.team.approval(at, arepo)["returned"] == []

    # the official result: g1 as confirmed, g2 (not confirmed) as at the start
    out = tmp_path / "confirmed.gff3"
    monkeypatch.setattr(team_ui.QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), ""))
    assert a.team.export_confirmed()
    doc = gm.GeneDocument(out, journal=False)
    assert doc.find("t1")[1].tag == "Approved"
    assert doc.find("t2")[1].exons == [(999, 1400)] and not doc.find("t2")[1].tag
    assert "1 of them confirmed" in said[-1]
    for w in (bob, alice):
        w.close()


def test_history_models_on_the_track(qapp, tmp_path, monkeypatch):
    """Right-click a gene > Show history models: its earlier versions under it, grey,
    named by date and curator; one of them can be restored."""
    from genomebrowser.widgets import team_ui

    said = []
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append("!" + a[2]))
    texts, folders = [], []
    monkeypatch.setattr(team_ui.QInputDialog, "getText",
                        lambda *a, **k: (texts.pop(0) if texts else "", True))
    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (0, True))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: folders.pop(0))

    bob = _panel(qapp, tmp_path / "bob", GFF)
    _wait(qapp, bob, 1)
    bob.genes.start_editing(0)
    _wait(qapp, bob, 2)
    g = bob.genes
    t = g.track()
    (tmp_path / "shared").mkdir()
    texts += ["Bob"]
    folders += [str(tmp_path / "shared")]
    g.team.setup()
    # no earlier version yet
    g.team.toggle_history_models(t, "g2")
    assert "no earlier version" in said[-1]
    # two edits, each its own save point
    t.doc.set_exon_edge("t2", 0, "end", 1500)
    t.sync()
    g.team.sync()
    t.doc.set_exon_edge("t2", 0, "end", 1450)
    t.sync()
    g.team.sync()
    versions = g.team.gene_versions(t, "g2")
    assert [v["label"].split(", ")[-1] for v in versions] == ["Bob", "Original"]
    assert any("1,500 -> 1,000-1,450" in d for d in versions[0]["now"]), versions[0]
    assert any("1,400 -> 1,000-1,500" in d for d in versions[0]["then"]), versions[0]

    g.team.toggle_history_models(t, "g2")
    got = sorted(((r, it) for it, r in t.fetch("c", 0, 4000) if "_history" in it.info),
                 key=lambda x: x[0])
    items = [it for _r, it in got]                # by row: the newest first
    assert len(items) == 2 and [it.blocks[0][:2] for it in items] == [(999, 1500), (999, 1400)]
    assert items[1].name == "Original" and items[0].name.endswith(", Bob")
    rows = {it.info.get("_tid", it.name): r for it, r in t.fetch("c", 0, 4000)
            if it.info.get("Parent") == "g2"}
    assert rows["t2"] < got[0][0] < got[1][0]     # the transcript, then the two versions
    bob._goto.setText("c:900-1600")
    bob._go_to()
    assert not bob.canvas.grab().isNull()         # drawn (grey, under the gene)
    card = g.team.hover_rows(t, items[0])
    assert card[0] == ("Earlier version", items[0].name)
    assert any(k == "To get to now" for k, _v in card)
    # the right-click menu of a history model
    menu = team_ui.QMenu()
    g.team.fill_history_menu(menu, t, items[1])
    assert [a.text() for a in menu.actions()][1:] == ["Restore this version",
                                                     "Hide history models"]
    # an edit keeps the models; hiding takes them away
    t.doc.set_tag("t1", "Approved")
    t.sync()
    assert sum("_history" in it.info for it, _r in t.fetch("c", 0, 4000)) == 2
    g.team.toggle_history_models(t, "g2")
    assert not any("_history" in it.info for it, _r in t.fetch("c", 0, 4000))
    # restore the original: the gene is as at the start, and nothing is lost
    g.team.toggle_history_models(t, "g2")
    assert g.team.restore_version(t, "g2", 1)
    assert t.doc.find("t2")[1].exons == [(999, 1400)]
    assert not any("_history" in it.info for it, _r in t.fetch("c", 0, 4000))
    assert len(g.team.gene_versions(t, "g2")) == 2       # both edits are still there
    bob.close()
