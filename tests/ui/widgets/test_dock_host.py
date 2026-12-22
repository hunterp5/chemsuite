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

"""One dock host for every window: the viewer's panels arrange, save and reopen as the
table's do, and a saved layout names panes by uid."""

from __future__ import annotations

import base64
import json

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QWidget

from chemsuite.core import layout
from chemsuite.ui.widgets.panel import ToolPanel
from chemsuite.ui.widgets.panel_window import PanelWindow
from tests.gui import gui

pytestmark = gui

H, V = Qt.Orientation.Horizontal, Qt.Orientation.Vertical


class Panel(ToolPanel):
    def __init__(self, tool_id: str = "", n: int = 0) -> None:
        super().__init__()
        self.tool_id, self.n = tool_id, n

    def state(self) -> dict:
        return {"n": self.n}


def pos(dock):
    return dock.mapTo(dock.window(), dock.rect().topLeft())


def shown_window(qtbot) -> PanelWindow:
    window = PanelWindow(QWidget(), "Viewer", name=lambda: "Viewer")
    qtbot.addWidget(window)
    window.resize(1000, 700)
    window.show()
    qtbot.waitExposed(window)
    return window


def test_splitting_a_tabbed_panel_in_a_tool_window_keeps_its_tabs(qtbot) -> None:
    """The viewer's Arrange menu used Qt's split directly, which tabs the new pane into a
    tabbed target instead of splitting it."""
    window = shown_window(qtbot)
    first, second, third = (window.add_panel(Panel(), t) for t in ("A", "B", "C"))
    assert set(window.tabifiedDockWidgets(first)) == {second, third}
    menu = third.title_bar.arrange_menu
    menu.aboutToShow.emit()
    beside = next(a for a in menu.actions() if a.text() == "Beside").menu()
    next(a for a in beside.actions() if a.text() == "A").trigger()
    qtbot.wait(50)
    assert window.tabifiedDockWidgets(first) == [second]
    assert pos(third).x() > pos(first).x()


def test_a_narrow_panel_opens_at_its_minimum_width_when_alone(qtbot) -> None:
    def narrow() -> Panel:
        panel = Panel()
        panel.opens_narrow = True
        panel.setMinimumWidth(200)
        return panel

    window = shown_window(qtbot)
    alone = window.add_panel(narrow(), "Editor")
    qtbot.wait(50)
    assert 200 <= alone.width() <= 210
    wide = window.add_panel(Panel(), "Report")  # a tab of it: the slot is no longer too narrow
    qtbot.wait(50)
    assert alone in window.tabifiedDockWidgets(wide)
    share = wide.width()
    assert share >= 320

    other = shown_window(qtbot)
    first = other.add_panel(Panel(), "Report")
    qtbot.wait(50)
    assert first.width() == share
    second = other.add_panel(narrow(), "Editor")
    qtbot.wait(50)
    assert second.width() == share  # another pane is there: its width stays


def test_a_tool_window_layout_reads_back_and_applies(qtbot) -> None:
    window = shown_window(qtbot)
    a, b, c, d = (window.add_panel(Panel(), t) for t in "ABCD")
    host = window.panels
    host.split(a, b, V)  # A over B, C and D tabbed with A
    host.toggle_floating(d)
    qtbot.wait(50)
    saved = layout.from_json(json.loads(json.dumps(layout.to_json(host.capture()))))
    assert saved is not None
    uid = {dock: dock.objectName() for dock in (a, b, c, d)}
    assert saved.areas["right"] == layout.Split(
        False, (layout.Tabs((uid[a], uid[c]), uid[a]), layout.leaf(uid[b])),
        saved.areas["right"].sizes,
    )  # fmt: skip
    assert [f.uid for f in saved.floating] == [uid[d]]

    other = shown_window(qtbot)
    again = [other.add_panel(Panel(), t) for t in "ABCD"]
    for dock, old in zip(again, (a, b, c, d), strict=True):
        dock.setObjectName(uid[old])
    other.panels.apply(saved)
    qtbot.wait(50)
    a2, b2, c2, d2 = again
    assert other.tabifiedDockWidgets(a2) == [c2]
    assert pos(b2).y() > pos(a2).y() and abs(pos(b2).x() - pos(a2).x()) < 5
    assert d2.isFloating() and d2.isVisible()


def test_the_viewer_panels_reopen_as_arranged(window, qtbot) -> None:
    """A tool window's panels were reopened tabbed on the right, whatever their arrangement:
    only the window's size and place were saved."""
    from chemsuite.apps.table.document.tools import Tool

    def open_window(ctx, state):
        return ctx.add_window(Panel("fake_viewer"), "Viewer", docks=True)

    def open_panel(ctx, state):
        n = state["n"]
        return ctx.add_panel(Panel("fake_result", n), f"R{n}", beside=ctx.find_panel("fake_viewer"))

    tools = [
        Tool("fake_viewer", "Viewer", (), open_window, restore=open_window),
        Tool("fake_result", "Result", (), open_panel, restore=open_panel),
    ]
    window.show()
    host = window.tool_panels
    host.restore([{"tool": "fake_viewer", "state": {}}], tools)
    viewer = host.windows[-1]
    assert isinstance(viewer, PanelWindow)
    viewer.resize(1000, 700)
    qtbot.waitExposed(viewer)
    for n in range(3):
        open_panel(_context(window), {"n": n})
    first, second, third = viewer.docks
    viewer.panels.split(first, second, H)
    viewer.panels.split(second, third, V)
    qtbot.wait(50)
    saved = host.states()
    assert [e["tool"] for e in saved] == ["fake_viewer"] + ["fake_result"] * 3
    host.close_all()
    qtbot.waitUntil(lambda: not host.windows)

    host.restore(saved, tools)
    viewer = host.windows[-1]
    qtbot.waitExposed(viewer)
    qtbot.wait(50)
    first, second, third = viewer.docks
    assert [d.widget().n for d in viewer.docks] == [0, 1, 2]
    assert not viewer.tabifiedDockWidgets(first) and not viewer.tabifiedDockWidgets(second)
    assert pos(second).x() > pos(first).x()
    assert pos(third).y() > pos(second).y() and abs(pos(third).x() - pos(second).x()) < 5
    host.close_all()


def _context(window):
    from chemsuite.apps.table.document.tools import ToolContext

    return ToolContext(window)


def plots(window, count):
    for k in range(count):
        window.open_tool("scatter" if k % 2 == 0 else "histogram")
    return list(window.tool_panels.docks)


def test_a_missing_panes_place_goes_to_its_neighbors(window, qtbot) -> None:
    window.show()
    qtbot.waitExposed(window)
    first, second, third = plots(window, 3)
    host = window.tool_panels
    host.split(first, second, H)  # first | second, third tabbed with first
    qtbot.wait(50)
    saved = host.capture()
    host.arrange(layout.TABS)
    third.close()
    qtbot.wait(50)
    host.apply(saved)
    qtbot.wait(50)
    assert not window.tabifiedDockWidgets(first)
    assert pos(second).x() > pos(first).x()


def test_a_document_saved_with_qt_state_still_opens_as_saved(window, qtbot) -> None:
    """Documents saved before the layout tree hold Qt's saveState, with panels named
    Panel0… by their place in the saved list."""
    from chemsuite.apps.table.document import dock_layout

    window.show()
    qtbot.waitExposed(window)
    first, second = plots(window, 2)
    for i, dock in enumerate((first, second)):
        dock.setObjectName(f"Panel{i}")
    window.tool_panels.split(first, second, V)
    qtbot.wait(50)
    blob = base64.b64encode(bytes(window.saveState(dock_layout.LAYOUT_VERSION).data()))
    entries = [{k: v for k, v in e.items() if k != "uid"} for e in window.panel_states()]
    window.tool_panels.close_all()
    qtbot.wait(50)

    window.restore_panels(entries)
    dock_layout.restore_docks(window, {"docks": blob.decode("ascii")})
    qtbot.wait(50)
    first, second = window.tool_panels.docks
    assert [d.objectName() for d in (first, second)] == ["Panel0", "Panel1"]
    assert not window.tabifiedDockWidgets(first)
    assert pos(second).y() > pos(first).y()


def test_a_closed_fixed_pane_stays_closed_and_an_open_one_opens(window, qtbot) -> None:
    window.show()
    qtbot.waitExposed(window)
    plots(window, 1)
    host = window.tool_panels
    closed = host.capture()
    window.filter_column("ID")
    window.show_advanced_search()
    qtbot.wait(50)
    opened = host.capture()
    assert window.filter_dock.objectName() in opened.uids()
    assert [f.uid for f in opened.floating] == [window.search_dock.objectName()]
    host.apply(closed)
    assert not window.filter_dock.isVisible() and not window.search_dock.isVisible()
    host.apply(opened)
    qtbot.wait(50)
    assert window.filter_dock.isVisible() and window.search_dock.isFloating()
    assert window.dockWidgetArea(window.filter_dock) == Qt.DockWidgetArea.RightDockWidgetArea
