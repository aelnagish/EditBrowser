"""The Team menu on genome_vcs, end to end: bob starts a team project in GenomeFlow and
shares it in a folder; alice joins from that folder in GenomeFlow; both edit; bob gets
her work, settles the conflict, and shares the result."""

from __future__ import annotations

import time

from genome_vcs import Repository

GFF = "".join(
    f"c\t.\tgene\t{a}\t{b}\t.\t+\t.\tID=g{k}\n"
    f"c\t.\tmRNA\t{a}\t{b}\t.\t+\t.\tID=t{k};Parent=g{k}\n"
    f"c\t.\texon\t{a}\t{b}\t.\t+\t.\tParent=t{k}\n"
    for k, (a, b) in enumerate([(100, 400), (1000, 1400), (2000, 2600)], 1))


def _panel(qapp, folder, gff):
    from genomeflow.backends import genome_tracks as gt
    from genomeflow.widgets import contig_view as cv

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
    return panel


def _wait(qapp, panel, n):
    t0 = time.time()
    while (len(panel.canvas.tracks) < n or not panel._tracks_btn.isEnabled()) \
            and time.time() - t0 < 10:
        qapp.processEvents()


def test_two_curators_in_genomeflow(qapp, tmp_path, monkeypatch):
    from genomeflow.widgets import team_ui

    said = []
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
    shared = next(shared_dir.glob("*.gvcs"))
    assert str(shared) in said[-1]

    # alice: joins in her own GenomeFlow, with no annotation open
    alice = _panel(qapp, tmp_path / "alice", "")
    _wait(qapp, alice, 0)
    files += [str(shared)]
    folders += [str(tmp_path / "alice" / "copy")]
    texts += ["Alice"]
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
    g.team.get_work()                       # g2 conflicts: settled as hers
    assert not repo.merging(), said
    assert t.doc.find("t2")[1].exons == [(999, 1500)]
    assert t.doc.find("t1")[1].tag == "Approved"
    assert any("merge is complete" in x for x in said)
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
    assert g.team_panel.branch.full_text() == "curator/Bob"
    assert g.team_panel.where.full_text() == shared.name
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
    from genomeflow.widgets import team_ui

    said = []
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
    shared = next(shared_dir.glob("*.gvcs"))

    alice = _panel(qapp, tmp_path / "alice", "")
    _wait(qapp, alice, 0)
    files += [str(shared)]
    folders += [str(tmp_path / "alice" / "copy")]
    texts += ["Alice"]
    alice.genes.team.join()
    _wait(qapp, alice, 1)
    a = alice.genes
    at = a.track()
    at.doc.set_exon_edge("t2", 0, "end", 1500)
    at.doc.set_tag("t3", "Approved")
    at.sync()
    texts += ["alice fixes t2"]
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
    assert p.branch.full_text() == "curator/Bob"
    assert p.where.full_text() == shared.name
    lines = [p.waiting.itemAt(i).layout().itemAt(1).widget().text()
             for i in range(p.waiting.count())]
    assert any("not in a save point" in x for x in lines), lines
    assert any("New work from Alice" in x for x in lines), lines
    texts += ["bob approves t1"]
    g.team.sync()
    assert t.doc.find("t2")[1].exons == [(999, 1500)]
    assert t.doc.find("t3")[1].tag == "Approved"
    assert t.doc.find("t1")[1].tag == "Approved"
    assert "got" in g.team.last_result and "Alice" in g.team.last_result, g.team.last_result
    g.refresh()
    lines = [p.waiting.itemAt(i).layout().itemAt(1).widget().text()
             for i in range(p.waiting.count())]
    assert lines == ["Up to date with the shared copy"], lines

    # both change g2: Alice's Sync stops at the conflict, settles it, then shares
    t.doc.set_exon_edge("t2", 0, "end", 1450)
    t.sync()
    texts += ["bob t2"]
    g.team.sync()
    at.doc.set_exon_edge("t2", 0, "end", 1480)
    at.sync()
    texts += ["alice t2 again"]
    a.team.sync()
    assert any("merge is complete" in x for x in said), said
    assert at.doc.find("t2")[1].exons == [(999, 1450)]       # "theirs" = Bob's
    from genome_vcs import Repository

    assert not Repository.find(at.path).merging()
    # any version can be written out as a plain GFF3
    out = tmp_path / "alice_version.gff3"
    monkeypatch.setattr(team_ui.QFileDialog, "getSaveFileName", lambda *a, **k: (str(out), ""))
    assert g.team.export_version("curator/Alice", "Alice")
    from genomeflow.backends import gene_models as gm

    assert gm.GeneDocument(out, journal=False).find("t2")[1].exons == [(999, 1450)]
    first = g.team.repo(t).log()[-1]
    assert g.team.export_version(first.id, "first")
    assert gm.GeneDocument(out, journal=False).find("t2")[1].exons == [(999, 1400)]
    for w in (bob, alice):
        w.close()


def test_join_refuses_a_copy_inside_the_shared_folder(qapp, tmp_path, monkeypatch):
    from genome_vcs import Repository
    from genomeflow.widgets import team_ui

    said = []
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append(a[2]))
    shared_dir = tmp_path / "shared"
    shared_dir.mkdir()
    (tmp_path / "ann.gff3").write_text(GFF)
    repo = Repository.init(tmp_path / "ann.gff3", "Bob")
    shared = repo.make_shared(shared_dir / "ann.team.gvcs")
    repo.close()
    p = _panel(qapp, tmp_path / "alice", "")
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (str(shared), ""))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: str(shared_dir))
    p.genes.team.join()
    assert said and "outside the shared folder" in said[0]
    assert sorted(x.name for x in shared_dir.iterdir()) == ["ann.team.gvcs"]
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
    shared = bob.make_shared(tmp_path / "s1" / "ann.team.gvcs")
    alice = Repository.clone(shared, tmp_path / "alice", "Alice")
    alice.create_branch("curator/Alice")
    alice.switch("curator/Alice")
    text = alice.working.read_text().replace("\t2600\t", "\t2700\t")
    alice.working.write_text(text)
    a_cid = alice.commit("alice")
    alice.push()
    bob.fetch()                                  # Bob has seen Alice's work
    shared.unlink()                              # the shared copy is lost
    new = bob.make_shared(tmp_path / "s2" / "ann.team.gvcs")
    other = Repository.open(new)
    assert other.ref("curator/Alice") == a_cid and other.ref("curator/Bob") == bob.ref("curator/Bob")
    other.close()
    alice.remote = str(new)
    assert "curator/Bob" in alice.fetch()
    alice.push()


def test_a_name_already_in_the_team_is_refused(qapp, tmp_path, monkeypatch):
    from genome_vcs import Repository
    from genomeflow.widgets import team_ui

    said, texts = [], ["bob", "Alice"]
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QInputDialog, "getText", lambda *a, **k: (texts.pop(0), True))
    (tmp_path / "ann.gff3").write_text(GFF)
    repo = Repository.init(tmp_path / "ann.gff3", "Bob")
    repo.create_branch("curator/Bob")
    shared = repo.make_shared(tmp_path / "shared" / "ann.team.gvcs")
    repo.close()
    p = _panel(qapp, tmp_path / "alice", "")
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (str(shared), ""))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: str(tmp_path / "alice" / "copy"))
    p.genes.team.join()
    assert any("already uses the name" in x for x in said), said
    _wait(qapp, p, 1)
    assert p.genes.team.repo(p.genes.track()).head == "curator/Alice"
    p.close()


def test_editing_on_a_teammates_branch(tmp_path):
    """Bob switches to Alice's branch and changes a gene there: his Sync shares onto
    her branch, and her next Sync brings his change into her copy (no refusal)."""
    from genome_vcs import Repository
    from genome_vcs.repository import SHARED

    (tmp_path / "bob").mkdir()
    (tmp_path / "bob" / "ann.gff3").write_text(GFF)
    bob = Repository.init(tmp_path / "bob" / "ann.gff3", "Bob")
    shared = bob.make_shared(tmp_path / "s" / "ann.team.gvcs")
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
