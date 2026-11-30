"""History of this gene (Curation menu): every change made to one gene, newest first,
each with what exactly changed (exons, CDS, strand, status, names ...), who made it
and when. Read only (qian 2026-11-30: only the detailed history; no Restore, Export
or Report in it).

The steps come from two places: the edits made since the annotation was opened (the
undo history, one step per edit) and, in a team, the save points that changed the
gene (with the gene's text after each)."""

from __future__ import annotations

import html
from dataclasses import dataclass, field

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog, QTextBrowser, QWidget

from genome_vcs import diff as vdiff
from genomebrowser.backends import gene_models as gm


@dataclass
class Step:
    when: str                     # ISO time
    who: str
    what: str                     # the edit's or save point's own words
    kind: str                     # "edit" (this session) or "save point"
    changes: list[str] = field(default_factory=list)


def _local(iso: str) -> str:
    """An edit's time (local, no zone) with its zone, as save points have."""
    import datetime as _dt

    try:
        return _dt.datetime.fromisoformat(iso).astimezone().isoformat()
    except (TypeError, ValueError):
        return iso or ""


def _key(iso: str) -> float:
    import datetime as _dt

    try:
        when = _dt.datetime.fromisoformat(iso)
    except (TypeError, ValueError):
        return 0.0
    if when.tzinfo is None:
        when = when.replace(tzinfo=_dt.timezone.utc)
    return when.timestamp()


def gene_text(g) -> str | None:
    """A gene as GFF3 text (None: no gene)."""
    if g is None:
        return None
    return "\n".join(gm.gene_lines(g)) + "\n"


def changes_between(a: str | None, b: str | None) -> list[str]:
    """What changed from gene text ``a`` to ``b``, one plain line each."""
    if b is None:
        return ["Gene deleted"] if a is not None else []
    try:
        return vdiff.describe_plain(a, b)
    except Exception:                  # noqa: BLE001 - the history shows anyway
        return ["Changed"]


def session_steps(doc, gid: str, who: str) -> list[Step]:
    """The edits since the annotation was opened that changed the gene."""
    out = []
    for _k, e in doc.gene_history(gid):
        before, after = e.before.get(gid), e.after.get(gid)
        out.append(Step(_local(e.time), who, e.label, "edit",
                        changes_between(gene_text(before), gene_text(after))))
    return out


def save_point_steps(repo, gid: str) -> list[Step]:
    """The save points that changed the gene, each against the one before it."""
    from genomebrowser.widgets.team_ui import _commit_words

    rows = list(reversed(repo.history(gid)))          # oldest first
    out, prev = [], None
    for c, text in rows:
        if prev is None and text is not None:
            got = changes_between(None, text)
            if got and got[0].startswith("New"):
                got = ["As it was then: " + got[0][len("New: "):]] + got[1:]
        else:
            got = changes_between(prev, text)
        out.append(Step(c.time, c.author, _commit_words(c) or "Save point",
                        "save point", got))
        prev = text
    return out


def steps_for(editor, t, gid: str) -> list[Step]:
    """Every step for gene ``gid`` of track ``t``, newest first."""
    repo = None
    try:
        repo = editor.team.repo(t)
    except Exception:                  # noqa: BLE001 - not in a team: the edits only
        repo = None
    who = getattr(repo, "user", "") or "You"
    steps = session_steps(t.doc, gid, who)
    if repo is not None:
        try:
            steps += save_point_steps(repo, gid)
        except Exception:              # noqa: BLE001 - the edits show anyway
            pass
    steps.sort(key=lambda s: _key(s.when), reverse=True)
    return steps


def steps_html(steps: list[Step], muted: str) -> str:
    from genomebrowser.widgets.team_ui import _when

    if not steps:
        return ("<p>No change recorded for this gene yet: it is as the annotation "
                "had it.</p>")
    parts = []
    for s in steps:
        kind = ("edit" if s.kind == "edit" else "save point")
        head = (f"<b>{html.escape(_when(s.when) if s.when else '')}</b>&nbsp;&nbsp;"
                f"{html.escape(s.who)}&nbsp;&nbsp;"
                f"<span style='color:{muted}'>{kind}: {html.escape(s.what)}</span>")
        body = "".join(
            f"<div style='margin-left:{18 if x.startswith('  ') else 10}px'>"
            f"{html.escape(x.strip())}</div>" for x in s.changes) or \
            f"<div style='margin-left:10px;color:{muted}'>No change to the model</div>"
        parts.append(f"<div style='margin-bottom:10px'>{head}{body}</div>")
    return "".join(parts)


class GeneHistoryDialog(QDialog):
    def __init__(self, parent: QWidget, title: str, steps: list[Step]) -> None:
        super().__init__(parent)
        from genomebrowser.widgets import dialogs

        self.setWindowTitle(title)
        self.setModal(False)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        self.resize(640, 520)
        n = len(steps)
        box, foot, c = dialogs.frame(
            self, title, f"{n} change{'' if n == 1 else 's'}, newest first: what each "
            "changed, who and when." if n else "")
        self.view = QTextBrowser(self)
        self.view.setOpenLinks(False)
        self.view.setHtml(steps_html(steps, c["muted"].name()))
        self.steps = steps
        box.addWidget(self.view, 1)
        close = dialogs.footer_button("Close", self)
        close.clicked.connect(self.close)
        foot.addStretch(1)
        foot.addWidget(close)


def open_for(editor) -> GeneHistoryDialog | None:
    """History of the selected gene (or of the selected transcript's gene)."""
    t = editor.track()
    if t is None:
        return None
    got = t.primary()
    gid = t.genes_sel[0] if t.genes_sel else (got[0].id if got else None)
    if not gid:
        try:
            editor.team._say("Select a gene first.")
        except Exception:              # noqa: BLE001
            pass
        return None
    g = t.doc.genes.get(gid)
    name = (getattr(g, "name", "") or gid) if g is not None else gid
    old = editor.__dict__.get("_gene_history_dlg")
    if old is not None:
        try:
            old.close()
        except RuntimeError:            # already gone
            pass
    d = GeneHistoryDialog(editor.owner, f"History of {name}",
                          steps_for(editor, t, gid))
    editor.__dict__["_gene_history_dlg"] = d
    d.show()
    d.raise_()
    return d
