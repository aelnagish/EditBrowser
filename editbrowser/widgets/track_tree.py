"""One list of hub / UCSC tracks, used by the side panel's Online tab and the track
pickers, in the look of the side panel's Tracks list (qian 2026-12-09).

One left column lines up a track's tick box (the platform's, as the Tracks list's)
and the thin chevron of a row that opens (a group, a set of tracks: semibold, its
count in grey on the right, no tick box). Single tracks come before sets; sets of
2 to 5 tracks start open. Sort: the hub's order, name, or kind of data. Tracks this app cannot show sit in one closed "Can't be
Not supported" row at the end of their level. With ``shown_group`` the ticked tracks
are also listed in a "Shown" group on top. Names give way to "…" so the list can
be made narrow."""

from __future__ import annotations

from PySide6.QtCore import QEvent, QModelIndex, QPointF, QRectF, QSize, Qt, QTimer, Signal
from PySide6.QtGui import QFont, QFontMetrics, QPainter, QPen
from PySide6.QtWidgets import (
    QAbstractItemView,
    QStyle,
    QStyledItemDelegate,
    QTreeWidget,
    QTreeWidgetItem,
    QWidget,
)

ROLE_TRACK = Qt.ItemDataRole.UserRole          # th.HubTrack (None for group rows)
ROLE_KIND = Qt.ItemDataRole.UserRole + 1       # "group" / "track" / "box" / "shown"
ROLE_COUNT = Qt.ItemDataRole.UserRole + 2      # the pill's number, as text
ROLE_DEPTH = Qt.ItemDataRole.UserRole + 3
ROLE_KEY = Qt.ItemDataRole.UserRole + 4        # the track's address key
ROLE_DIM = Qt.ItemDataRole.UserRole + 5        # inside "Not supported": grey

ROW_H = 26
INDENT = 18
COL_W = 16              # the left column: tick box or chevron
CANNOT = "Not supported"
CANNOT_TIP = ("Tracks this app does not support: kinds of data it does not read "
              "yet, or UCSC tables too large to fetch. Hover one for why; open them "
              "on the UCSC site.")
MANY = 20                                      # ticking more at once asks first
OPEN_SMALL = 5           # a set of this many tracks or fewer starts open
SORTS = (("hub", "Hub order"), ("name", "Name"), ("kind", "Kind of data"))


def showable(t) -> bool:
    if t.children:
        return any(showable(c) for c in t.children)
    return bool(t.url and t.supported)


def _dim(it) -> None:
    for k in range(it.childCount()):
        c = it.child(k)
        c.setData(0, ROLE_DIM, True)
        _dim(c)


def _leaves(t):
    if not t.children:
        if t.url and t.supported:
            yield t
        return
    for c in t.children:
        yield from _leaves(c)


class _Delegate(QStyledItemDelegate):
    def __init__(self, tree: "TrackTree") -> None:
        super().__init__(tree)
        self.tree = tree

    def sizeHint(self, option, index) -> QSize:  # noqa: N802
        return QSize(80, ROW_H)

    def paint(self, p: QPainter, option, index: QModelIndex) -> None:
        """One left column for all rows (qian 2026-12-09): a track's tick box, or
        the thin chevron of a row that opens, so they line up; the name after it
        (a row that opens in semibold, its count in grey on the right); children
        one step in; a light rounded hover."""
        tree = self.tree
        it = tree.itemFromIndex(index)
        if it is None:
            return
        pal = option.palette
        r = QRectF(option.rect).adjusted(1, 1, -1, -1)
        kind = it.data(0, ROLE_KIND)
        depth = int(it.data(0, ROLE_DEPTH) or 0)
        p.save()
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        if option.state & QStyle.StateFlag.State_MouseOver:
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(pal.color(pal.ColorRole.AlternateBase))
            p.drawRoundedRect(r, 5, 5)
        muted = pal.color(pal.ColorRole.PlaceholderText)
        text = pal.color(pal.ColorRole.WindowText)
        font = QFont(option.font)          # the Tracks list's rows: a little smaller
        font.setPointSizeF(max(8.0, (font.pointSizeF() or 12.0) - 1.5))
        col = r.left() + 4 + depth * INDENT          # the left column
        cy = r.center().y()
        x = col + COL_W + 6                           # the name
        right = r.right() - 6
        grey = kind == "box" or bool(it.data(0, ROLE_DIM)) or not (
            it.flags() & Qt.ItemFlag.ItemIsUserCheckable or it.childCount())
        if it.childCount():
            pen = QPen(muted, 1.5)
            pen.setCapStyle(Qt.PenCapStyle.RoundCap)
            pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
            p.setPen(pen)
            cx = col + COL_W / 2
            if it.isExpanded():
                p.drawPolyline([QPointF(cx - 4, cy - 2), QPointF(cx, cy + 2),
                                QPointF(cx + 4, cy - 2)])
            else:
                p.drawPolyline([QPointF(cx - 2, cy - 4), QPointF(cx + 2, cy),
                                QPointF(cx - 2, cy + 4)])
            count = str(it.data(0, ROLE_COUNT) or "")
            if count:
                fm = QFontMetrics(font)
                w = fm.horizontalAdvance(count)
                p.setFont(font)
                p.setPen(muted)
                p.drawText(QRectF(right - w, r.top(), w, r.height()),
                           Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight, count)
                right -= w + 8
            if kind != "box":
                font.setWeight(QFont.Weight.DemiBold)
        elif it.flags() & Qt.ItemFlag.ItemIsUserCheckable:
            # drawn as for a real tick box (the Tracks list's are QCheckBoxes); for
            # the view itself a style sheet turned the box into a black square
            from PySide6.QtWidgets import QStyleOptionButton

            probe = tree.probe
            style = probe.style()
            bw = style.pixelMetric(QStyle.PixelMetric.PM_IndicatorWidth)
            bh = style.pixelMetric(QStyle.PixelMetric.PM_IndicatorHeight)
            opt = QStyleOptionButton()
            opt.initFrom(probe)          # its palette: the view's is see-through
            opt.rect = QRectF(col + (COL_W - bw) / 2, cy - bh / 2, bw, bh).toRect()
            opt.state = QStyle.StateFlag.State_Enabled | (
                QStyle.StateFlag.State_On if it.checkState(0) == Qt.CheckState.Checked
                else QStyle.StateFlag.State_Off)
            style.drawPrimitive(QStyle.PrimitiveElement.PE_IndicatorCheckBox, opt, p, probe)
        p.setFont(font)
        p.setPen(muted if grey else text)
        fm = QFontMetrics(font)
        label = fm.elidedText(it.text(0), Qt.TextElideMode.ElideRight, int(max(0, right - x)))
        p.drawText(QRectF(x, r.top(), max(0.0, right - x), r.height()),
                   Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, label)
        p.restore()


class TrackTree(QTreeWidget):
    """The tracks of one hub genome. ``toggled`` gives [(track, on)] after each
    click (all the tracks of a composite at once)."""

    toggled = Signal(list)

    def __init__(self, parent: QWidget | None = None, *, shown_group: bool = False,
                 key=None) -> None:
        super().__init__(parent)
        self.shown_group = shown_group
        self.key = key or (lambda url: url)      # url -> the key ticks are kept by
        self.confirm_many = None                 # (n) -> bool, before ticking many
        self._leaf: dict[str, QTreeWidgetItem] = {}
        self._state: dict[str, bool] = {}
        self._changed: set[str] = set()
        self._shown_item: QTreeWidgetItem | None = None
        self._busy = False
        self.total = 0
        self.matches = 0
        self.sort_mode = "hub"
        self._genome = None
        self._default_max = 0
        self.setHeaderHidden(True)
        self.setColumnCount(1)
        self.setRootIsDecorated(False)
        self.setIndentation(0)
        self.setUniformRowHeights(True)
        self.setItemDelegate(_Delegate(self))
        from PySide6.QtWidgets import QCheckBox

        self.probe = QCheckBox(self)            # only lends its tick box look
        self.probe.hide()
        self.setMouseTracking(True)
        self.viewport().setAttribute(Qt.WidgetAttribute.WA_Hover, True)
        self.setFrameShape(QTreeWidget.Shape.NoFrame)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setVerticalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)
        self.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.setStyleSheet("QTreeWidget { background: transparent; border: none;"
                           " outline: 0; }")
        self.itemChanged.connect(self._item_changed)
        # right-click a track: copy its address, to paste in Add tracks from the web
        # or a Common genomes card's Tracks box (qian 2026-12-11)
        self.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.customContextMenuRequested.connect(self._menu)
        self._flush_timer = QTimer(self)
        self._flush_timer.setSingleShot(True)
        self._flush_timer.setInterval(0)
        self._flush_timer.timeout.connect(self._flush)

    def _menu(self, pos) -> None:
        try:
            from PySide6.QtWidgets import QApplication, QMenu

            item = self.itemAt(pos)
            t = item.data(0, ROLE_TRACK) if item is not None else None
            if t is None or getattr(t, "is_container", False):
                return
            url = str(getattr(t, "url", "") or "")
            m = QMenu(self)
            m.setToolTipsVisible(True)
            act = m.addAction("Copy web address")
            if url and getattr(t, "supported", False):
                act.setToolTip("Paste it in Tracks › Add tracks from the web… or in the "
                               "Tracks box of a Common genomes card")
            else:
                act.setEnabled(False)
                act.setToolTip("This track has no address this app can open")
            got = m.exec(self.viewport().mapToGlobal(pos))
            m.deleteLater()
            if got is act and act.isEnabled():
                QApplication.clipboard().setText(url)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            pass

    # -- filling ------------------------------------------------------------
    def fill(self, genome, ticked: set[str] | None = None, *, default_max: int = 0) -> None:
        """The genome's tracks; ``ticked`` keys ticked (None: the hub's own
        default tracks, at most ``default_max``)."""
        self._busy = True
        self.setUpdatesEnabled(False)
        try:
            self.clear()
            self._leaf.clear()
            self._state.clear()
            self._shown_item = None
            budget = [default_max]

            def order(tracks):
                # single tracks first, then the sets of tracks (a row that opens);
                # within each as the hub lists them, by name, or by kind of data
                key = {"name": lambda t: (t.label or t.name).lower(),
                       "kind": lambda t: ((t.type.split() or [""])[0].lower(),
                                          (t.label or t.name).lower())}.get(self.sort_mode)
                singles = [t for t in tracks if not t.children]
                sets = [t for t in tracks if t.children]
                if key is not None:
                    singles.sort(key=key)
                    sets.sort(key=lambda t: (t.label or t.name).lower())
                return singles + sets

            def add_level(parent, tracks, depth: int) -> int:
                tracks = order(tracks)
                in_box = False
                up = parent
                while up is not None:
                    if up.data(0, ROLE_KIND) == "box":
                        in_box = True        # one "Not supported" only, on top (qian)
                        break
                    up = up.parent()
                if in_box:
                    ok, bad = list(tracks), []
                else:
                    ok = [t for t in tracks if showable(t)]
                    bad = [t for t in tracks if not showable(t)]
                n = 0
                for t in ok:
                    n += add(parent, t, depth)
                if bad:
                    box = QTreeWidgetItem([CANNOT])
                    box.setData(0, ROLE_KIND, "box")
                    box.setData(0, ROLE_DEPTH, depth)
                    box.setData(0, ROLE_COUNT, f"{len(bad):,}")
                    box.setToolTip(0, CANNOT_TIP)
                    box.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    put(parent, box)
                    for t in bad:
                        add(box, t, depth + 1)
                    _dim(box)
                return n

            def put(parent, it) -> None:
                if parent is None:
                    self.addTopLevelItem(it)
                else:
                    parent.addChild(it)

            def add(parent, t, depth: int) -> int:
                group = depth == 0 and t.children and t.name.startswith("group_")
                it = QTreeWidgetItem([t.label or t.name])
                it.setData(0, ROLE_TRACK, t)
                it.setData(0, ROLE_DEPTH, depth)
                tip = t.long_label or t.label or t.name
                if t.note:
                    tip = f"{tip}\n{t.note}"
                it.setToolTip(0, tip)
                put(parent, it)
                if group:
                    it.setData(0, ROLE_KIND, "group")
                    it.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    n = add_level(it, t.children, 1)
                    it.setData(0, ROLE_COUNT, f"{n:,}")
                    return n
                it.setData(0, ROLE_KIND, "track")
                if t.children:
                    n = add_level(it, t.children, depth + 1)
                    it.setData(0, ROLE_COUNT, f"{n:,}" if n else "")
                    # a row that opens has no tick box: its tracks have (qian)
                    it.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    return n
                if not showable(t):
                    it.setFlags(Qt.ItemFlag.ItemIsEnabled)
                    return 0
                key = self.key(t.url)
                if ticked is not None:
                    on = key in ticked
                else:
                    on = t.visible and budget[0] > 0
                    budget[0] -= int(on)
                it.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
                it.setData(0, ROLE_KEY, key)
                it.setCheckState(0, Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
                self._leaf[key] = it
                self._state[key] = on
                return 1

            self.total = add_level(None, genome.tracks, 0)
            self._genome, self._default_max = genome, default_max
            self.collapseAll()
            self._open_small()
            if self.shown_group:
                self._shown_item = QTreeWidgetItem(["Shown"])
                self._shown_item.setData(0, ROLE_KIND, "shown")
                self._shown_item.setData(0, ROLE_DEPTH, 0)
                self._shown_item.setFlags(Qt.ItemFlag.ItemIsEnabled)
                self.insertTopLevelItem(0, self._shown_item)
                self._refill_shown()
        finally:
            self.setUpdatesEnabled(True)
            self._busy = False
        self.matches = self.total

    def _open_small(self) -> None:
        """Sets of a few tracks (2 to ``OPEN_SMALL``) start open, so their tracks
        sit in the list like the others (qian 2026-12-09)."""
        def walk(it) -> None:
            for k in range(it.childCount()):
                c = it.child(k)
                if c.data(0, ROLE_KIND) == "track" and c.childCount() and \
                        not c.data(0, ROLE_DIM) and \
                        all(c.child(j).childCount() == 0 for j in range(c.childCount())) \
                        and 2 <= c.childCount() <= OPEN_SMALL:
                    c.setExpanded(True)
                walk(c)

        root = self.invisibleRootItem()
        walk(root)

    def set_sort(self, mode: str) -> None:
        """List in the hub's order, by name, or by kind of data (single tracks
        first, then sets, in each case); ticks are kept."""
        if mode == self.sort_mode or self._genome is None:
            self.sort_mode = mode
            return
        self.sort_mode = mode
        self.fill(self._genome, self.ticked_keys(), default_max=self._default_max)

    def _refill_shown(self) -> None:
        if self._shown_item is None:
            return
        sh = self._shown_item
        was_busy, self._busy = self._busy, True
        try:
            sh.takeChildren()
            on = [k for k, v in self._state.items() if v]
            for k in on:
                src = self._leaf[k]
                it = QTreeWidgetItem([src.text(0)])
                it.setData(0, ROLE_TRACK, src.data(0, ROLE_TRACK))
                it.setData(0, ROLE_KIND, "track")
                it.setData(0, ROLE_DEPTH, 1)
                it.setData(0, ROLE_KEY, k)
                it.setToolTip(0, src.toolTip(0))
                it.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
                it.setCheckState(0, Qt.CheckState.Checked)
                it.setData(0, Qt.ItemDataRole.UserRole + 9, "copy")
                sh.addChild(it)
            sh.setData(0, ROLE_COUNT, f"{len(on):,}")
            sh.setHidden(not on)
            if on and not sh.isExpanded():
                sh.setExpanded(True)
        finally:
            self._busy = was_busy

    # -- ticks --------------------------------------------------------------
    def set_ticked(self, keys: set[str]) -> None:
        """Tick exactly ``keys`` (no ``toggled``)."""
        self._busy = True
        try:
            for k, it in self._leaf.items():
                on = k in keys
                if self._state.get(k) != on:
                    it.setCheckState(0, Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
                    self._state[k] = on
        finally:
            self._busy = False
        self._refill_shown()

    def ticked_keys(self) -> set[str]:
        return {k for k, v in self._state.items() if v}

    def chosen(self) -> list:
        return [self._leaf[k].data(0, ROLE_TRACK) for k, v in self._state.items() if v]

    def _item_changed(self, it: QTreeWidgetItem, _col: int) -> None:
        if self._busy:
            return
        key = it.data(0, ROLE_KEY)
        if it.data(0, Qt.ItemDataRole.UserRole + 9) == "copy":
            # a row of the Shown group: the track itself follows
            src = self._leaf.get(key)
            if src is not None:
                src.setCheckState(0, it.checkState(0))
            return
        if key:
            self._changed.add(key)
            self._flush_timer.start()

    def _flush(self) -> None:
        changes = []
        for k in self._changed:
            it = self._leaf.get(k)
            if it is None:
                continue
            on = it.checkState(0) == Qt.CheckState.Checked
            if self._state.get(k) != on:
                changes.append((k, on))
        self._changed.clear()
        adding = [k for k, on in changes if on]
        if len(adding) > MANY and self.confirm_many is not None \
                and not self.confirm_many(len(adding)):
            self._busy = True
            try:
                for k in adding:
                    self._leaf[k].setCheckState(0, Qt.CheckState.Unchecked)
            finally:
                self._busy = False
            changes = [(k, on) for k, on in changes if not on]
        for k, on in changes:
            self._state[k] = on
        self._refill_shown()
        if changes:
            self.toggled.emit([(self._leaf[k].data(0, ROLE_TRACK), on) for k, on in changes])

    # -- clicks: the box ticks, the rest of a row opens or closes -------------
    def mousePressEvent(self, event) -> None:  # noqa: N802
        it = self.itemAt(event.position().toPoint())
        if it is None or event.button() != Qt.MouseButton.LeftButton:
            super().mousePressEvent(event)
            return
        checkable = bool(it.flags() & Qt.ItemFlag.ItemIsUserCheckable)
        if checkable and it.childCount() == 0:
            st = it.checkState(0)
            it.setCheckState(0, Qt.CheckState.Unchecked if st == Qt.CheckState.Checked
                             else Qt.CheckState.Checked)
        elif it.childCount():
            it.setExpanded(not it.isExpanded())
        event.accept()

    def mouseDoubleClickEvent(self, event) -> None:  # noqa: N802
        self.mousePressEvent(event)          # a quick second click ticks back

    def event(self, e) -> bool:
        if e.type() == QEvent.Type.HoverMove:
            self.viewport().update()
        return super().event(e)

    # -- filter -------------------------------------------------------------
    def apply_filter(self, text: str) -> int:
        """Hide the rows not matching ``text``; groups holding matches open. Returns
        the number of matching tracks."""
        text = text.strip().lower()
        hits = [0]

        def walk(it: QTreeWidgetItem) -> bool:
            kids = [walk(it.child(k)) for k in range(it.childCount())]
            mine = not text or text in it.text(0).lower() or \
                text in (it.toolTip(0) or "").lower()
            if it.data(0, ROLE_KIND) in ("group", "box", "shown"):
                mine = not text
            show = mine or any(kids)
            it.setHidden(not show)
            if text and any(kids):
                it.setExpanded(True)
            if show and it.childCount() == 0 and it.data(0, ROLE_KEY) and \
                    it.data(0, Qt.ItemDataRole.UserRole + 9) != "copy":
                hits[0] += 1
            return show

        self.setUpdatesEnabled(False)
        try:
            for k in range(self.topLevelItemCount()):
                walk(self.topLevelItem(k))
            if not text:
                self.collapseAll()
                self._open_small()
                if self._shown_item is not None and self._shown_item.childCount():
                    self._shown_item.setExpanded(True)
                    self._shown_item.setHidden(False)
                elif self._shown_item is not None:
                    self._shown_item.setHidden(True)
        finally:
            self.setUpdatesEnabled(True)
        self.matches = hits[0]
        return hits[0]

    def rows_height(self, most: int = 560) -> int:
        """Room for the rows shown now (up to ``most``), for a window that fits."""
        n = 0

        def walk(it) -> None:
            nonlocal n
            if it.isHidden():
                return
            n += 1
            if it.isExpanded():
                for k in range(it.childCount()):
                    walk(it.child(k))

        for k in range(self.topLevelItemCount()):
            walk(self.topLevelItem(k))
        return min(most, max(3, n) * ROW_H + 6)


def sort_button(parent: QWidget, tree: TrackTree, muted: str, font: QFont, after=None):
    """The small grey "Sort: Hub order ▾" of a count row (as on the other side panel
    pages): the hub's order, name, or kind of data. ``after()`` runs once sorted."""
    from PySide6.QtGui import QActionGroup
    from PySide6.QtWidgets import QMenu, QToolButton

    from editbrowser.widgets.genome_navigator import _flat_sort_style

    btn = QToolButton(parent)
    btn.setObjectName("trackSortBtn")
    _flat_sort_style(btn, muted, font)
    menu = QMenu(btn)
    group = QActionGroup(menu)
    words = dict(SORTS)

    def show() -> None:
        btn.setText(f"Sort: {words.get(tree.sort_mode, 'Hub order')} ▾")

    def pick(mode: str) -> None:
        try:
            tree.set_sort(mode)
            show()
            if after is not None:
                after()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            import logging

            logging.getLogger(__name__).exception("Sort tracks")

    tips = {"hub": "As the hub or UCSC lists them",
            "name": "A to Z", "kind": "Genes, signal, features … together"}
    for mode, word in SORTS:
        act = menu.addAction(word)
        act.setCheckable(True)
        act.setChecked(mode == tree.sort_mode)
        act.setToolTip(tips[mode])
        group.addAction(act)
        act.triggered.connect(lambda _c=False, m=mode: pick(m))
    menu.setToolTipsVisible(True)
    btn.setMenu(menu)
    btn.setToolTip("Single tracks come first, then sets of tracks")
    show()
    return btn
