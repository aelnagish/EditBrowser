"""Bookmarks › Manage bookmarks…: one window for the bookmark groups.

Left, the groups with their counts ("All bookmarks" first, "No group" last) and
New / Rename / Delete under them. Right, the bookmarks of the group picked there;
pick several (Cmd / Shift-click) and drag them onto a group on the left, or use
Move to ▾, or Delete. Double-click a bookmark to go there. Every change goes
through the browser panel (``ContigViewPanel``), so the Bookmarks tab, the overview
dots, the flags over the tracks and the session follow at once.
"""

from __future__ import annotations

from PySide6.QtCore import QPoint, QRectF, QSize, Qt
from PySide6.QtGui import QColor, QDrag, QFontMetrics, QIcon, QPainter, QPen, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from editbrowser.widgets import dialogs
from editbrowser.widgets.genome_navigator import (
    bookmark_group_names,
    bookmarks_in_group,
    group_label,
)

ALL = "\x00all"            # the "All bookmarks" row of the group list
ROLE_GROUP = Qt.ItemDataRole.UserRole
ROLE_INDEX = Qt.ItemDataRole.UserRole + 1


def _list_qss(name: str) -> str:
    """A flat list in the app's look: no frame, rounded rows, the Curate list's blue."""
    return (f"QListWidget#{name} {{ border: 1px solid palette(midlight); border-radius: 6px;"
            " background: palette(base); padding: 3px; outline: none; }"
            f"QListWidget#{name}::item {{ padding: 3px 6px; border-radius: 5px; }}"
            f"QListWidget#{name}::item:selected {{ background: rgba(61,123,224,0.22);"
            " color: palette(text); }"
            f"QListWidget#{name}::item:hover:!selected {{ background: rgba(61,123,224,0.08); }}")


def _dot(color: str) -> QIcon:
    pm = QPixmap(24, 24)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    p.setPen(Qt.PenStyle.NoPen)
    p.setBrush(QColor(color))
    p.drawEllipse(5, 5, 14, 14)
    p.end()
    return QIcon(pm)


DROP_BLUE = "#3d7be0"         # the app's accent; reads on light and dark lists


class _MarkList(QListWidget):
    """The bookmarks; a drag carries a small card with the name, or "N bookmarks"."""

    def startDrag(self, actions) -> None:  # noqa: N802
        try:
            items = self.selectedItems()
            if not items:
                return
            drag = QDrag(self)
            drag.setMimeData(self.mimeData(items))
            text = (items[0].text().split("    ")[0] if len(items) == 1
                    else f"{len(items):,} bookmarks")
            pm = drag_card(self, text)
            drag.setPixmap(pm)
            drag.setHotSpot(QPoint(-12, int(pm.height() / pm.devicePixelRatio()) // 2))
            drag.exec(Qt.DropAction.MoveAction)
        except Exception:  # noqa: BLE001 - Qt handlers must not raise
            pass


def drag_card(w: QWidget, text: str) -> QPixmap:
    """A rounded card with ``text``, in the list's own colours (dark mode too)."""
    pal = w.palette()
    fm = QFontMetrics(w.font())
    dpr = w.devicePixelRatioF() or 1.0
    width, height = fm.horizontalAdvance(text) + 24, fm.height() + 10
    pm = QPixmap(int(width * dpr), int(height * dpr))
    pm.setDevicePixelRatio(dpr)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    p.setPen(QPen(QColor(DROP_BLUE), 1.2))
    p.setBrush(pal.color(pal.ColorRole.Base))
    p.drawRoundedRect(QRectF(0.6, 0.6, width - 1.2, height - 1.2), 6, 6)
    p.setPen(pal.color(pal.ColorRole.Text))
    p.setFont(w.font())
    p.drawText(QRectF(12, 0, width - 24, height), Qt.AlignmentFlag.AlignVCenter, text)
    p.end()
    return pm


class _GroupList(QListWidget):
    """The groups; bookmarks dragged from the list on the right drop onto a group.
    The group under the pointer gets a blue frame while dragging; where a drop
    cannot go (All bookmarks, the group they are in, empty space) the pointer says
    no and nothing is framed."""

    def __init__(self, manager: "BookmarkManager") -> None:
        super().__init__(manager)
        self._m = manager
        self.drop_row = -1               # the group framed during a drag
        self.setAcceptDrops(True)
        self.setDragDropMode(QAbstractItemView.DragDropMode.DropOnly)
        self.setDropIndicatorShown(False)

    def target_at(self, pos) -> str | None:
        """The group a drop at ``pos`` goes to, or None where it cannot go."""
        item = self.itemAt(pos)
        if item is None:
            return None
        g = item.data(ROLE_GROUP)
        if g == ALL:
            return None
        have = {self._m.panel._bookmarks[i].group or "" for i in self._m.selected()
                if 0 <= i < len(self._m.panel._bookmarks)}
        if not have or have == {g}:
            return None                  # already all in that group
        return g

    def _frame(self, row: int) -> None:
        if row != self.drop_row:
            self.drop_row = row
            self.viewport().update()

    def dragEnterEvent(self, event) -> None:  # noqa: N802
        if event.source() is self._m.marks:
            event.acceptProposedAction()
        else:
            event.ignore()

    def dragMoveEvent(self, event) -> None:  # noqa: N802
        try:
            pos = event.position().toPoint()
            if event.source() is self._m.marks and self.target_at(pos) is not None:
                self._frame(self.row(self.itemAt(pos)))
                event.acceptProposedAction()
            else:
                self._frame(-1)
                event.ignore()
        except Exception:  # noqa: BLE001 - Qt handlers must not raise
            event.ignore()

    def dragLeaveEvent(self, event) -> None:  # noqa: N802
        self._frame(-1)
        super().dragLeaveEvent(event)

    def dropEvent(self, event) -> None:  # noqa: N802
        try:
            g = (self.target_at(event.position().toPoint())
                 if event.source() is self._m.marks else None)
            self._frame(-1)
            if g is None:
                event.ignore()
                return
            event.acceptProposedAction()
            self._m.move_selected(g)
        except Exception:  # noqa: BLE001 - Qt handlers must not raise
            pass

    def paintEvent(self, event) -> None:  # noqa: N802
        super().paintEvent(event)
        item = self.item(self.drop_row) if self.drop_row >= 0 else None
        if item is None:
            return
        try:
            r = QRectF(self.visualItemRect(item)).adjusted(1, 1, -1, -1)
            p = QPainter(self.viewport())
            p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
            fill = QColor(DROP_BLUE)
            fill.setAlpha(40)
            p.setBrush(fill)
            p.setPen(QPen(QColor(DROP_BLUE), 2))
            p.drawRoundedRect(r, 5, 5)
            p.end()
        except Exception:  # noqa: BLE001 - Qt handlers must not raise
            pass


class BookmarkManager(dialogs.Dialog):
    """The Manage bookmarks window of one browser panel."""

    def __init__(self, panel) -> None:
        super().__init__(panel, "Manage bookmarks", width=700)
        self.panel = panel
        self.setModal(True)
        row = QHBoxLayout()
        row.setSpacing(12)
        self.body.addLayout(row)

        left = QVBoxLayout()
        left.setContentsMargins(0, 0, 0, 0)
        left.setSpacing(6)
        left.addWidget(self._caption("Groups"))
        self.groups = _GroupList(self)
        self.groups.setObjectName("bmGroups")
        self.groups.setStyleSheet(_list_qss("bmGroups"))
        self.groups.setFixedHeight(320)
        self.groups.currentItemChanged.connect(lambda *_a: self._fill_marks())
        self.groups.itemDoubleClicked.connect(lambda _i: self.rename_group())
        left.addWidget(self.groups)
        gb = QHBoxLayout()
        gb.setSpacing(6)
        self.new_btn = self._button("New…", self.new_group)
        self.rename_btn = self._button("Rename…", self.rename_group)
        self.delete_group_btn = self._button("Delete…", self.delete_group)
        for b in (self.new_btn, self.rename_btn, self.delete_group_btn):
            gb.addWidget(b)
        gb.addStretch(1)
        left.addLayout(gb)
        lw = QWidget(self)
        lw.setLayout(left)
        lw.setFixedWidth(270)
        row.addWidget(lw)

        right = QVBoxLayout()
        right.setSpacing(6)
        self.marks_caption = self._caption("Bookmarks")
        right.addWidget(self.marks_caption)
        self.marks = _MarkList(self)
        self.marks.setObjectName("bmMarks")
        self.marks.setStyleSheet(_list_qss("bmMarks"))
        self.marks.setFixedHeight(320)
        self.marks.setIconSize(QSize(12, 12))
        self.marks.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.marks.setDragEnabled(True)
        self.marks.setDragDropMode(QAbstractItemView.DragDropMode.DragOnly)
        self.marks.itemSelectionChanged.connect(self._enable)
        self.marks.itemDoubleClicked.connect(self._go)
        self.marks.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.marks.customContextMenuRequested.connect(self._marks_menu)
        right.addWidget(self.marks)
        mb = QHBoxLayout()
        mb.setSpacing(6)
        self.move_btn = self._button("Move to ▾", None)
        self._move_menu = QMenu(self.move_btn)
        self._move_menu.aboutToShow.connect(self._fill_move_menu)
        self.move_btn.setMenu(self._move_menu)
        self.move_btn.setStyleSheet(self.move_btn.styleSheet()
                                    + "QPushButton::menu-indicator { image: none; width: 0px; }")
        self.delete_btn = self._button("Delete", self.delete_selected)
        mb.addWidget(self.move_btn)
        mb.addWidget(self.delete_btn)
        mb.addStretch(1)
        right.addLayout(mb)
        row.addLayout(right, 1)

        self.button("Close", self.accept, default=True)
        self.refresh(select=getattr(panel, "_bm_shown", None))

    # ------------------------------------------------------------- building
    def _caption(self, text: str) -> QLabel:
        lab = QLabel(text, self)
        f = lab.font()
        f.setBold(True)
        lab.setFont(f)
        return lab

    def _button(self, text: str, slot) -> QPushButton:
        """A button in the look and text size of the footer's Close (qian)."""
        b = dialogs.footer_button(text, self, self.c)
        b.setMinimumWidth(0)
        if slot is not None:
            b.clicked.connect(slot)
        return b

    # ------------------------------------------------------------- state
    def _bookmarks(self) -> list:
        return list(self.panel._bookmarks)

    def _groups(self) -> list[str]:
        return bookmark_group_names(self.panel._bookmarks, self.panel._bm_groups)

    def current_group(self):
        """None: All bookmarks; "": No group; else a group's name."""
        item = self.groups.currentItem()
        g = item.data(ROLE_GROUP) if item is not None else ALL
        return None if g == ALL else g

    def selected(self) -> list[int]:
        """Indices (in the panel's bookmark list) of the bookmarks picked."""
        return sorted(int(i.data(ROLE_INDEX)) for i in self.marks.selectedItems())

    def refresh(self, select=ALL) -> None:
        """Lists again from the panel; ``select`` a group (ALL keeps the current one)."""
        keep = self.current_group() if select is ALL else select
        bms = self._bookmarks()
        groups = self._groups()
        self.groups.blockSignals(True)
        self.groups.clear()
        rows = [("All bookmarks", ALL, len(bms))]
        rows += [(g, g, sum(1 for b in bms if b.group == g)) for g in groups]
        loose = sum(1 for b in bms if not b.group)
        if groups and loose:
            rows.append(("No group", "", loose))
        current = 0
        for k, (text, data, n) in enumerate(rows):
            item = QListWidgetItem(f"{text} ({n:,})")
            item.setData(ROLE_GROUP, data)
            item.setToolTip(text)
            self.groups.addItem(item)
            if (keep is None and data == ALL) or (keep is not None and data == keep):
                current = k
        self.groups.setCurrentRow(current)
        self.groups.blockSignals(False)
        self._fill_marks()

    def _fill_marks(self) -> None:
        g = self.current_group()
        self.marks_caption.setText(f"Bookmarks in {group_label(g)}" if g is not None
                                   else "All bookmarks")
        self.marks.clear()
        bms = self._bookmarks()
        index = {id(b): i for i, b in enumerate(bms)}
        for b in bookmarks_in_group(bms, g):
            title = b.name or b.locus()
            text = title if title == b.locus() else f"{title}    {b.locus()}"
            if g is None and b.group:
                text += f"    ({b.group})"
            item = QListWidgetItem(_dot(b.color), text)
            item.setData(ROLE_INDEX, index[id(b)])
            item.setToolTip("\n".join(x for x in (title, b.locus(), b.note) if x))
            self.marks.addItem(item)
        self._enable()

    def _enable(self) -> None:
        g = self.current_group()
        named = bool(g)
        self.rename_btn.setEnabled(named)
        self.delete_group_btn.setEnabled(named)
        some = bool(self.marks.selectedItems())
        self.move_btn.setEnabled(some)
        self.delete_btn.setEnabled(some)

    # ------------------------------------------------------------- actions
    def _changed(self, select=ALL) -> None:
        self.panel._nav_bookmarks_changed()
        self.refresh(select)

    def new_group(self) -> None:
        name, ok = dialogs.ask_text(self, "New bookmark group", "Name of the group")
        name = " ".join(name.split())
        if not ok or not name:
            return
        if name not in self.panel._bm_groups:
            self.panel._bm_groups.append(name)
        picked = self.selected()
        if picked:                      # bookmarks picked: they go into the new group
            self.panel._move_bookmarks(picked, name)
            self.refresh(name)
            return
        self._changed(name)

    def rename_group(self) -> None:
        g = self.current_group()
        if not g:
            return
        before = set(self._groups())
        self.panel._rename_bookmark_group(g)
        after = self._groups()
        # renamed: pick it under its new name (joined with another: that one)
        new = g if g in after else next((x for x in after if x not in before), None)
        self.refresh(new)

    def delete_group(self) -> None:
        g = self.current_group()
        if not g:
            return
        self.panel._delete_bookmark_group(g)
        self.refresh(None if g not in self._groups() else g)

    def move_selected(self, group: str) -> None:
        picked = self.selected()
        if picked:
            self.panel._move_bookmarks(picked, group)
            self.refresh()

    def delete_selected(self) -> None:
        picked = self.selected()
        if not picked:
            return
        if len(picked) == 1:
            self.panel._delete_bookmark(picked[0])
        else:
            self.panel._delete_bookmarks(picked)
        self.refresh()

    def _fill_move_menu(self) -> None:
        m = self._move_menu
        m.clear()
        cur = self.current_group()
        have = {self.panel._bookmarks[i].group or "" for i in self.selected()}
        for g in self._groups():
            act = m.addAction(g.replace("&", "&&"), lambda g_=g: self.move_selected(g_))
            act.setEnabled(have != {g} and cur != g)
        if self._groups():
            act = m.addAction("No group", lambda: self.move_selected(""))
            act.setEnabled(have != {""})
            m.addSeparator()
        m.addAction("New group…", self.new_group)

    def _marks_menu(self, pos) -> None:
        if not self.marks.selectedItems():
            return
        menu = QMenu(self)
        move = menu.addMenu("Move to group")
        self._move_menu, keep = move, self._move_menu
        self._fill_move_menu()
        self._move_menu = keep
        menu.addAction("Delete", self.delete_selected)
        menu.exec(self.marks.viewport().mapToGlobal(pos))

    def _go(self, item) -> None:
        i = int(item.data(ROLE_INDEX))
        if 0 <= i < len(self.panel._bookmarks):
            b = self.panel._bookmarks[i]
            self.panel._nav_go(b.chrom, b.start, b.end, b.name or b.locus())


def manage_bookmarks(panel) -> BookmarkManager:
    """Open the Manage bookmarks window of ``panel`` (Bookmarks menu, Manage button)."""
    w = BookmarkManager(panel)
    w.exec()
    return w
