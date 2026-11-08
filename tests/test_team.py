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
    assert "curator/Bob" in menu.actions()[0].text()
    g.refresh()
    assert not g.team_section.holder.isHidden()
    assert "curator/Bob" in g.team_panel.where.text()
    assert g.team_panel.buttons["push"].isEnabled()
    assert not g.team_panel.buttons["setup"].isEnabled()

    # alice gets the merged work: the same annotation on both sides
    items[:] = ["Bob"]
    a.team.get_work()
    assert at.doc.find("t2")[1].exons == [(999, 1500)]
    assert Repository.find(at.path).diff("curator/Bob", None) == []
    for p in (bob, alice):
        p.close()
