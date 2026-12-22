# This file is part of chemsuite.
# Copyright (C) 2026 Hunter Picard
#
# chemsuite is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# chemsuite is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with chemsuite.  If not, see <https://www.gnu.org/licenses/>.

"""The panes of one window, and every way of arranging them.

A :class:`DockHost` belongs to a window with panes docked around its central widget: the
document window (the table) and a tool window that holds panels of its own (the Protein
Viewer). It owns the window's panel docks and is the only code that moves them:

* a new panel joins the last one as a tab, or takes a share of the window when it is the first;
* each pane header's **Arrange** menu puts it **Beside** or **Below** another pane (splitting
  that pane's space), **Tab With** another, on one edge of the window, or **Float**;
* :meth:`DockHost.arrange` lays several panes out at once (the document window's Layout menu).

Qt cannot split a pane that shares its space with tabs (``splitDockWidget`` tabs the new pane
instead), so splitting first takes the target's tab companions out and tabs them back onto it
afterwards; building a layout tabs last for the same reason.

**Fixed panes** (Filters, Advanced Search) are the window's own docks with a
:class:`PanePolicy`: pinned to an edge at a fixed width, or always floating. Every move ends
with :meth:`DockHost.settle`, the one place those policies are kept.

**Saving**: :meth:`DockHost.capture` reads the arrangement back as a
:class:`~chemsuite.core.layout.WindowLayout` (where the panes are drawn, which are tabbed,
which float) and :meth:`DockHost.apply` builds one, so a window is saved as plain JSON keyed by
each pane's uid (its ``objectName``), never as Qt's own state.
"""

from __future__ import annotations

import base64
import uuid
from dataclasses import dataclass

from PySide6.QtCore import QByteArray, Qt, QTimer
from PySide6.QtWidgets import QDockWidget, QMainWindow, QMenu, QWidget

from chemsuite.core import layout
from chemsuite.core.layout import Floating, Node, Placed, Split, Tabs, WindowLayout

from ..widgets.panel import ToolPanel
from .panel_dock import PanelDock, PanelHeader, is_open

Area = Qt.DockWidgetArea
LEFT, RIGHT = Area.LeftDockWidgetArea, Area.RightDockWidgetArea
BOTTOM, TOP = Area.BottomDockWidgetArea, Area.TopDockWidgetArea
#: the saved names of the areas around the central widget
AREA_NAMES = {LEFT: "left", RIGHT: "right", BOTTOM: "bottom", TOP: "top"}
AREAS_BY_NAME = {name: area for area, name in AREA_NAMES.items()}
H, V = Qt.Orientation.Horizontal, Qt.Orientation.Vertical


def across(area: Area) -> Qt.Orientation:
    """The direction an area's size is measured in: width beside the center, height above
    or below it."""
    return H if area in (LEFT, RIGHT) else V


@dataclass(frozen=True)
class PanePolicy:
    """What a fixed pane may do.

    ``pinned``: kept at that edge of the window, outside every other pane, ``width`` wide;
    ``float_only``: always a window of its own, first shown ``size`` large over the window.
    A pane with either is never offered to the Arrange menus or the Layout menu.
    """

    pinned: Area | None = None
    width: int | None = None
    float_only: bool = False
    size: tuple[int, int] = (780, 560)

    @property
    def arrangeable(self) -> bool:
        return self.pinned is None and not self.float_only


FREE = PanePolicy()


class DockHost:
    """The panes of one window, and the only code that moves them."""

    #: the Arrange menu's edges, in order, with their names
    areas: tuple[tuple[Area, str], ...] = (
        (RIGHT, "Right"),
        (LEFT, "Left"),
        (BOTTOM, "Bottom"),
        (TOP, "Top"),
    )
    #: a first panel's share of the window's width, and the least it gets
    first_share = 1 / 3
    first_width = 320

    def __init__(self, window: QMainWindow) -> None:
        self.window = window
        #: the tool panels' docks, in the order they were opened
        self.docks: list[PanelDock] = []
        #: the window's own docks (Filters, Advanced Search), each with a policy
        self.fixed: list[QDockWidget] = []
        self._policies: dict[QDockWidget, PanePolicy] = {}
        self._settling = False  # pinning fires visibility signals that call back into settle
        self._refresh_pending = False

    # -- the panes -------------------------------------------------------------------------------
    def policy(self, dock: QDockWidget) -> PanePolicy:
        return self._policies.get(dock, FREE)

    def in_order(self) -> list[QDockWidget]:
        """Every pane in a fixed order (the window's own, then panels as opened): the order
        of their tabs."""
        return [*self.fixed, *self.docks]

    def docked(self) -> list[QDockWidget]:
        """Open, docked panes in a stable order."""
        return [
            d
            for d in self.in_order()
            if is_open(d) and not d.isFloating() and d.widget() is not None
        ]

    def arrangeable(self) -> list[QDockWidget]:
        """Docked panes the Arrange and Layout menus may move."""
        return [d for d in self.docked() if self.policy(d).arrangeable]

    def floating_panels(self) -> list[QDockWidget]:
        """Open panels in windows of their own."""
        return [d for d in self.docks if is_open(d) and d.isFloating() and d.widget() is not None]

    def tab_group(self, dock: QDockWidget) -> list[QDockWidget]:
        """The panes sharing *dock*'s space as tabs (not including *dock*)."""
        return [d for d in self.window.tabifiedDockWidgets(dock) if is_open(d)]

    def add_fixed(self, dock: QDockWidget, policy: PanePolicy) -> None:
        """Add one of the window's own panes (closed), kept by *policy*."""
        self.fixed.append(dock)
        self._policies[dock] = policy
        closable = QDockWidget.DockWidgetFeature.DockWidgetClosable
        if policy.pinned is not None:  # cannot be dragged, floated or arranged elsewhere
            dock.setAllowedAreas(policy.pinned)
            dock.setFeatures(closable)
        if policy.float_only:  # cannot be docked
            dock.setAllowedAreas(Area.NoDockWidgetArea)
            dock.setFeatures(closable | QDockWidget.DockWidgetFeature.DockWidgetFloatable)
        if policy.width is not None:
            dock.setFixedWidth(policy.width)
        self.window.addDockWidget(policy.pinned or RIGHT, dock)
        dock.hide()
        if policy.float_only:
            dock.setFloating(True)
        # opened again: a pinned pane goes back to its edge (panes added while it was closed
        # went past it), a floating one comes forward
        dock.toggleViewAction().toggled.connect(lambda on: on and self._opened(dock))
        dock.setTitleBarWidget(PanelHeader(dock, self))  # one style for all

    def _opened(self, dock: QDockWidget) -> None:
        if self.policy(dock).float_only:
            self.show_pane(dock)
        else:
            self.settle()

    def show_pane(self, dock: QDockWidget) -> None:
        """Bring *dock* forward; an always-floating pane gets a useful size over the right
        of the window the first time, and after that keeps where it was put."""
        policy = self.policy(dock)
        if policy.float_only:
            if not dock.isFloating():
                dock.setFloating(True)
            if not dock.property("placed"):
                frame = self.window.frameGeometry()
                width, height = policy.size
                width, height = min(width, frame.width()), min(height, frame.height())
                dock.resize(width, height)
                dock.move(frame.right() - width - 40, frame.top() + 80)
                dock.setProperty("placed", True)
        dock.show()
        dock.raise_()
        if policy.float_only:
            dock.activateWindow()

    def settle(self) -> None:
        """Keep every fixed pane's policy: pinned panes back at their edge (with anything
        tabbed with them), always-floating panes floating."""
        if self._settling:
            return
        self._settling = True
        try:
            for dock in self.fixed:
                policy = self.policy(dock)
                if not is_open(dock):
                    continue
                if policy.pinned is not None:
                    self._pin(dock, policy.pinned)
                elif policy.float_only and not dock.isFloating():
                    dock.setFloating(True)
        finally:
            self._settling = False

    def _pin(self, dock: QDockWidget, area: Area) -> None:
        dock.setFloating(False)
        companions = self.tab_group(dock)
        current = next((d for d in [dock, *companions] if d.isVisible()), dock)
        for d in [dock, *companions]:
            self.window.removeDockWidget(d)
        self.window.addDockWidget(area, dock, across(area))
        dock.show()
        for d in companions:
            self.window.tabifyDockWidget(dock, d)
            d.show()
        current.raise_()

    # -- panels ----------------------------------------------------------------------------------
    def new_dock(self, title: str, uid: str | None = None) -> PanelDock:
        """A dock for a tool's panel, named by *uid* (a new one when not given)."""
        dock = PanelDock(title, self)
        dock.setObjectName(uid or uuid.uuid4().hex[:8])
        self.docks.append(dock)
        dock.destroyed.connect(lambda _o=None, d=dock: self._forget_dock(d))
        return dock

    def _forget_dock(self, dock: PanelDock) -> None:
        if dock in self.docks:
            self.docks.remove(dock)

    def add_panel(self, widget: QWidget, title: str) -> PanelDock:
        """Show *widget* in a new dock beside the central widget (not under it: tables, plots
        and views all want height). Later panels join the last one as tabs; a first one takes
        :attr:`first_share` of the window, or its minimum width if it ``opens_narrow``; the
        first pane to join one still that narrow gives the slot the share it would have had."""
        previous = [d for d in self.docks if d.isVisible() and not d.isFloating()]
        cramped = bool(previous) and all(
            _opens_narrow(d.widget()) and d.width() <= _least(d) for d in previous
        )
        dock = self.new_dock(title)
        dock.setWidget(widget)
        if isinstance(widget, ToolPanel):
            widget.titleChanged.connect(dock.setWindowTitle)
        self.window.addDockWidget(RIGHT, dock, H)
        if previous:
            self.window.tabifyDockWidget(previous[-1], dock)
        dock.show()
        self.settle()  # the new panel goes inside a pinned pane
        narrow = _opens_narrow(widget)
        if not previous and narrow:
            self.widen(dock, _least(dock))
        elif not previous or (cramped and not narrow):
            width = max(self.first_width, round(self.window.width() * self.first_share))
            self.widen(dock, width)
        dock.raise_()
        self.schedule_header_refresh()
        return dock

    def widen(self, dock: QDockWidget, width: int) -> None:
        """Give a newly docked pane *width* pixels: now, and again once the layout has
        settled (pinning and showing both share the space out again)."""

        def resize() -> None:
            if dock.isVisible() and not dock.isFloating():
                self.window.resizeDocks([dock], [width], H)

        resize()
        QTimer.singleShot(0, self.window, resize)

    # -- moving one pane -------------------------------------------------------------------------
    def split(self, target: QDockWidget, dock: QDockWidget, orientation: Qt.Orientation) -> None:
        """Put *dock* beside (Horizontal) or below (Vertical) *target*, halving its space."""
        if dock is target:
            return
        window = self.window
        dock.setFloating(False)
        window.removeDockWidget(dock)
        if target.isFloating():
            target.setFloating(False)
        companions = self.tab_group(target)
        for d in companions:
            window.removeDockWidget(d)
        window.splitDockWidget(target, dock, orientation)
        if dock in window.tabifiedDockWidgets(target):
            # Qt keeps a former tab group "tabbed" even with one pane left and tabs the new pane
            # into it; re-adding the target gives it a plain slot that splits.
            area = window.dockWidgetArea(target)
            window.removeDockWidget(dock)
            window.removeDockWidget(target)
            window.addDockWidget(area, target)
            target.show()
            window.splitDockWidget(target, dock, orientation)
        dock.show()
        for d in companions:
            window.tabifyDockWidget(target, d)
            d.show()
        target.raise_()
        self._even([target, dock], orientation)
        dock.raise_()
        self.settle()

    def tab_with(self, target: QDockWidget, dock: QDockWidget) -> None:
        if dock is target:
            return
        dock.setFloating(False)
        self.window.removeDockWidget(dock)
        self.window.tabifyDockWidget(target, dock)
        dock.show()
        dock.raise_()
        self.settle()

    def move_to_area(self, dock: QDockWidget, area: Area) -> None:
        """Dock *dock* on one edge, beside whatever is already there; a new edge gets a
        useful share of the window."""
        window = self.window
        dock.setFloating(False)
        window.removeDockWidget(dock)
        there = [d for d in self.docked() if window.dockWidgetArea(d) == area and d is not dock]
        orientation = H if area in (BOTTOM, TOP) else V
        window.addDockWidget(area, dock, orientation)
        dock.show()
        if not there:
            if across(area) is H:
                window.resizeDocks([dock], [max(320, window.width() // 3)], H)
            else:
                window.resizeDocks([dock], [max(240, window.height() // 3)], V)
        dock.raise_()
        self.settle()

    def toggle_floating(self, dock: QDockWidget) -> None:
        dock.setFloating(not dock.isFloating())

    def _even(self, docks: list[QDockWidget], orientation: Qt.Orientation) -> None:
        """Share the space equally between *docks* along *orientation*."""
        if len(docks) < 2:
            return
        sizes = [d.width() if orientation is H else d.height() for d in docks]
        share = max(1, sum(sizes) // len(docks))
        self.window.resizeDocks(docks, [share] * len(docks), orientation)

    # -- the Arrange menu ------------------------------------------------------------------------
    def fill_arrange(self, menu: QMenu, dock: QDockWidget) -> None:
        """The Arrange menu of one pane's header (rebuilt each time it opens)."""
        menu.clear()
        others = [d for d in self.arrangeable() if d is not dock]
        for title, orientation in (("Beside", H), ("Below", V)):
            sub = menu.addMenu(title)
            sub.setEnabled(bool(others))
            for other in others:
                sub.addAction(
                    other.windowTitle(),
                    lambda o=other, r=orientation: self.split(o, dock, r),
                )
        tabs = menu.addMenu("Tab With")
        tabs.setEnabled(bool(others))
        group = set(self.tab_group(dock))
        for other in others:
            action = tabs.addAction(other.windowTitle(), lambda o=other: self.tab_with(o, dock))
            action.setCheckable(True)
            action.setChecked(other in group)
        menu.addSeparator()
        here = None if dock.isFloating() else self.window.dockWidgetArea(dock)
        for area, title in self.areas:
            action = menu.addAction(title, lambda a=area: self.move_to_area(dock, a))
            action.setCheckable(True)
            action.setChecked(area == here)
        menu.addSeparator()
        floating = menu.addAction("Float", lambda: self.toggle_floating(dock))
        floating.setCheckable(True)
        floating.setChecked(dock.isFloating())

    # -- many panes at once ----------------------------------------------------------------------
    def arrange(
        self,
        how: str,
        docks: list[QDockWidget] | None = None,
        area: Area = RIGHT,
        share: float = 1 / 2,
    ) -> int:
        """Lay out every arrangeable docked pane (or *docks*) on one edge, as tabs, side by
        side, stacked or in a grid (:func:`~chemsuite.core.layout.preset`), the panes taking
        *share* of the window; returns how many moved."""
        docks = list(docks if docks is not None else self.arrangeable())
        node = layout.preset(how, [d.objectName() for d in docks])
        if node is None:
            return 0
        by_uid = {d.objectName(): d for d in docks}
        for d in docks:
            d.setFloating(False)
            self.window.removeDockWidget(d)
        self._build(area, node, by_uid)
        self.settle()

        def size() -> None:  # now, and again once Qt has settled the new layout
            if across(area) is H:
                pinned = sum(
                    self.policy(d).width or 0
                    for d in self.fixed
                    if self.policy(d).pinned is not None and is_open(d)
                )
                total = max(320, round((self.window.width() - pinned) * share))
            else:
                central = self.window.centralWidget()
                height = central.height() if central is not None else self.window.height()
                total = max(200, round(height * share))
            self._size(area, node, by_uid, total)

        size()
        QTimer.singleShot(0, self.window, size)
        return len(docks)

    # -- building and reading a layout -----------------------------------------------------------
    def capture(self) -> WindowLayout:
        """Where the panes are now: a tree per edge, each edge's size, and the floating
        panes with their place on screen."""
        window = self.window
        areas: dict[str, Node] = {}
        sizes: dict[str, int] = {}
        for area, name in AREA_NAMES.items():
            here = [d for d in self.docked() if window.dockWidgetArea(d) == area]
            placed, seen = [], set()
            for dock in here:
                if dock in seen:
                    continue
                group = [d for d in here if d is dock or d in self.tab_group(dock)]
                seen.update(group)
                current = next((d for d in group if d.isVisible()), group[0])
                r = current.geometry()
                uids = tuple(d.objectName() for d in group)
                rect = (float(r.x()), float(r.y()), float(r.width()), float(r.height()))
                placed.append(Placed(Tabs(uids, current.objectName()), rect))
            node = layout.infer(placed)
            if node is None:
                continue
            areas[name] = node
            axis = 0 if across(area) is H else 1
            start = min(p.rect[axis] for p in placed)
            end = max(p.rect[axis] + p.rect[axis + 2] for p in placed)
            sizes[name] = max(1, round(end - start))
        floating = tuple(
            Floating(d.objectName(), _encode(bytes(d.saveGeometry().data())))
            for d in self.in_order()
            if is_open(d) and d.isFloating() and d.widget() is not None
        )
        return WindowLayout(areas, sizes, floating)

    def apply(self, saved: WindowLayout) -> None:
        """Arrange the panes as *saved* says. Panes it does not name keep their place, but a
        fixed pane it does not name was closed; names of panes that are gone are skipped."""
        by_uid = {d.objectName(): d for d in self.in_order() if d.widget() is not None}
        saved = layout.prune(saved, by_uid)
        named = set(saved.uids())
        for dock in self.fixed:
            if dock.objectName() not in named:
                dock.hide()
        floating = {item.uid for item in saved.floating}
        for uid in named - floating:  # out of the window, docked or not, to be docked again
            dock = by_uid[uid]
            dock.setFloating(False)
            self.window.removeDockWidget(dock)
        built = []
        for name in layout.AREAS:
            node = saved.areas.get(name)
            if node is not None:
                self._build(AREAS_BY_NAME[name], node, by_uid)
                built.append((AREAS_BY_NAME[name], node, saved.area_sizes.get(name)))
        for item in saved.floating:
            dock = by_uid[item.uid]
            dock.setFloating(True)
            geometry = _decode(item.geometry)
            if geometry is not None:
                dock.restoreGeometry(QByteArray(geometry))
                dock.setProperty("placed", True)
            dock.show()
        self.settle()

        def size() -> None:
            for area, node, total in built:
                self._size(area, node, by_uid, total)

        size()
        QTimer.singleShot(0, self.window, size)
        self.schedule_header_refresh()

    def _build(self, area: Area, node: Node, by_uid: dict[str, QDockWidget]) -> None:
        """Dock the panes of *node* on *area* (they are out of the window)."""
        first = by_uid[_first(node)]
        first.setFloating(False)
        self.window.addDockWidget(area, first, H)
        first.show()
        self._split_out(node, by_uid)
        for tabs in _leaves(node):  # last: Qt cannot split a pane that has tabs
            head = by_uid[tabs.panes[0]]
            for uid in tabs.panes[1:]:
                self.window.tabifyDockWidget(head, by_uid[uid])
                by_uid[uid].show()
            by_uid[tabs.current].raise_()

    def _split_out(self, node: Node, by_uid: dict[str, QDockWidget]) -> None:
        """*node*'s first pane is docked alone in *node*'s place: split the rest out of it.
        Each child's first pane goes in before any child is split further, so every split is
        of a pane that is still alone in its place."""
        if isinstance(node, Tabs):
            return
        orientation = H if node.horizontal else V
        firsts = [by_uid[_first(child)] for child in node.children]
        for before, after in zip(firsts, firsts[1:], strict=False):
            self.window.splitDockWidget(before, after, orientation)
            after.show()
        for child in node.children:
            self._split_out(child, by_uid)

    def _size(
        self, area: Area, node: Node, by_uid: dict[str, QDockWidget], total: int | None
    ) -> None:
        """Give *area* *total* pixels across (if known), then share each split's space by its
        weights, outside in."""
        axis = across(area)
        if total is None:
            self._size_splits(node, by_uid)
        elif isinstance(node, Split) and (H if node.horizontal else V) is axis:
            # the area's own split: its children share the total (their splits go across)
            firsts = [by_uid[_first(child)] for child in node.children]
            self.window.resizeDocks(firsts, _share(node.sizes, total), axis)
            for child in node.children:
                self._size_splits(child, by_uid)
        else:
            self.window.resizeDocks([by_uid[_first(node)]], [total], axis)
            self._size_splits(node, by_uid)

    def _size_splits(self, node: Node, by_uid: dict[str, QDockWidget]) -> None:
        if isinstance(node, Tabs):
            return
        orientation = H if node.horizontal else V
        firsts = [by_uid[_first(child)] for child in node.children]
        room = sum(d.width() if orientation is H else d.height() for d in firsts)
        if room > 0:
            self.window.resizeDocks(firsts, _share(node.sizes, room), orientation)
        for child in node.children:
            self._size_splits(child, by_uid)

    # -- the panes' headers ----------------------------------------------------------------------
    def refresh_headers(self) -> None:
        """Bring every pane header's tabs up to date with how the panes are grouped."""
        self._refresh_pending = False
        for dock in self.window.findChildren(QDockWidget):
            header = dock.titleBarWidget()
            if isinstance(header, PanelHeader):
                header.update_tabs()

    def schedule_header_refresh(self) -> None:
        """Refresh the headers once control returns to the event loop (Qt regroups docks in
        several steps, and the grouping is only final afterwards)."""
        if self._refresh_pending:
            return
        self._refresh_pending = True
        QTimer.singleShot(0, self.window, self.refresh_headers)

    def close_docks(self) -> None:
        """Close every panel dock (the window is closing)."""
        for dock in list(self.docks):
            dock.close()
        self.docks.clear()


def _first(node: Node) -> str:
    while isinstance(node, Split):
        node = node.children[0]
    return node.panes[0]


def _leaves(node: Node) -> list[Tabs]:
    if isinstance(node, Tabs):
        return [node]
    return [leaf for child in node.children for leaf in _leaves(child)]


def _opens_narrow(widget: QWidget | None) -> bool:
    return isinstance(widget, ToolPanel) and widget.opens_narrow


def _least(dock: QDockWidget) -> int:
    """The narrowest *dock* can be."""
    return max(dock.minimumSizeHint().width(), dock.minimumWidth())


def _share(weights: tuple[float, ...], total: int) -> list[int]:
    """*total* pixels shared by *weights*."""
    whole = sum(weights)
    return [max(1, round(total * w / whole)) for w in weights]


def _encode(data: bytes) -> str:
    return base64.b64encode(data).decode("ascii")


def _decode(text: str) -> bytes | None:
    try:
        return base64.b64decode(text.encode("ascii"), validate=True) if text else None
    except (ValueError, UnicodeError):
        return None
