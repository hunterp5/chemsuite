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
"""Tool windows, and saving and reopening tool panels with the document.

A tool shows its work either in a dock beside the table (``ToolContext.add_panel``) or, for a
workspace of its own such as the Protein Viewer, in a
:class:`~chemsuite.app.shell.windows.ToolWindow` (``ToolContext.add_window``): a top-level
window with its own menu bar, titled after the document, that cannot be docked. Either way it
belongs to the document: it closes with it, and when its widget is a ``ToolPanel`` with a
``tool_id`` it is saved with it and reopened by the tool's ``restore`` (a window also gets its
size and place back, and a window with panels of its own their arrangement).
:class:`DocumentPanels` owns both lists.

Each saved panel keeps its dock's uid, which the saved arrangements name it by.
"""

from __future__ import annotations

import base64
import logging
from collections.abc import Callable, Iterable
from typing import TYPE_CHECKING

import shiboken6
from PySide6.QtCore import QByteArray
from PySide6.QtWidgets import QMenuBar, QStatusBar, QWidget

from chemsuite.core import layout

from ..shell.windows import ToolWindow
from ..widgets.panel import ToolPanel
from .dock_host import BOTTOM, LEFT, RIGHT, DockHost
from .panel_dock import PanelDock
from .panel_window import PanelWindow

if TYPE_CHECKING:
    from .main_window import MainWindow
    from .tools import Tool

log = logging.getLogger(__name__)

GEOMETRY = "geometry"  # a saved window's size and place (base64 of saveGeometry)
LAYOUT = "layout"  # a saved window's own panels' arrangement (core.layout JSON)
UID = "uid"  # a saved panel's dock, as the saved arrangements name it
#: the least width a first panel beside the table gets
PANEL_MIN_WIDTH = 360


class DocumentPanels(DockHost):
    """The tool panels of one document window: docks beside the table and windows of their
    own. The only owner of those lists; the window, its tools and its saved session ask it."""

    window: MainWindow
    areas = (
        (LEFT, "Left of the Table"),
        (RIGHT, "Right of the Table"),
        (BOTTOM, "Below the Table"),
    )
    first_share = 1 / 2
    first_width = PANEL_MIN_WIDTH

    def __init__(self, window: MainWindow) -> None:
        super().__init__(window)
        self.windows: list[ToolWindow] = []

    def widgets(self) -> list[QWidget]:
        """Every open panel: docked beside the table, a window of its own, or docked in one."""
        found = [dock.widget() for dock in self.docks]
        for shown in self.windows:
            found.append(shown.panel)
            if isinstance(shown, PanelWindow):
                found += shown.panel_widgets()
        return found

    # -- windows -------------------------------------------------------------------------------
    def add_window(
        self,
        widget: QWidget,
        title: str,
        menu_bar: QMenuBar | None,
        on_close: Callable[[], None] | None,
        docks: bool = False,
        status: QStatusBar | None = None,
        name: Callable[[], str] | None = None,
        modified: Callable[[], bool] | None = None,
    ) -> ToolWindow:
        """Show *widget* in a new tool window of the document; with *docks*, one that can
        hold panels of its own (:class:`PanelWindow`). *status* is the widget's status strip,
        which the window wears at its foot."""
        window = self.window
        make = PanelWindow if docks else ToolWindow
        shown = make(widget, title, name=name or (lambda: window.document_name), menu_bar=menu_bar,
                     on_close=on_close, status=status, modified=modified)  # fmt: skip
        window.windowTitleChanged.connect(shown.retitle)
        self.windows.append(shown)
        shown.destroyed.connect(lambda _o=None, w=shown: self._forget_window(w))
        shown.show()
        return shown

    def _forget_window(self, shown: ToolWindow) -> None:
        if shown in self.windows:
            self.windows.remove(shown)

    def find(self, tool_id: str, *, front: bool = True) -> QWidget | None:
        """The open panel of *tool_id*, if there is one: brought to the front unless *front*
        is False."""
        for dock in self.docks:
            widget = dock.widget()
            if isinstance(widget, ToolPanel) and widget.tool_id == tool_id:
                if front:
                    dock.show()
                    dock.raise_()
                return widget
        for shown in self.windows:
            if isinstance(shown.panel, ToolPanel) and shown.panel.tool_id == tool_id:
                if front:
                    shown.bring_forward()
                return shown.panel
            if isinstance(shown, PanelWindow):
                found = shown.find_panel(tool_id, front=front)
                if found is not None:
                    return found
        return None

    def close_all(self) -> None:
        """Close every panel (the document is closing or being replaced)."""
        self.close_docks()
        for shown in list(self.windows):
            if shiboken6.isValid(shown):
                shown.close()
        self.windows.clear()

    # -- saving and reopening ------------------------------------------------------------------
    def states(self) -> list[dict]:
        """Saved form of the open panels and tool windows that can be restored
        (``Tool.restore``): each panel with its dock's uid, each window with its size and
        place and, when it holds panels, their arrangement. A panel docked in a window
        follows the window's own entry, so the window is open again by then."""
        states = [e for e in map(_dock_entry, self.docks) if e is not None]
        for shown in self.windows:
            entry = _entry(shown.panel)
            if entry is not None:
                geometry = bytes(shown.saveGeometry().data())
                entry[GEOMETRY] = base64.b64encode(geometry).decode("ascii")
                if isinstance(shown, PanelWindow):
                    entry[LAYOUT] = layout.to_json(shown.panels.capture())
                states.append(entry)
            if isinstance(shown, PanelWindow):
                states += [e for e in map(_dock_entry, shown.docks) if e is not None]
        return states

    def restore(self, saved: list, tools: Iterable[Tool]) -> None:
        from .tools import ToolContext

        by_id = {}
        for tool in tools:
            by_id.update(dict.fromkeys((*tool.aliases, tool.id), tool))
        arranged: list[tuple[PanelWindow, layout.WindowLayout]] = []
        for i, entry in enumerate(saved):
            tool = by_id.get(entry.get("tool")) if isinstance(entry, dict) else None
            if tool is None or tool.restore is None or tool.missing():
                log.warning("cannot restore saved panel %r", entry)
                continue
            docks, windows = self._all_docks(), list(self.windows)
            try:
                tool.restore(ToolContext(self.window, tool.app), dict(entry.get("state") or {}))
            except (KeyError, ValueError, TypeError):  # a damaged or outdated entry
                log.exception("failed to restore panel %r", entry)
                continue
            added = [d for d in self._all_docks() if d not in docks]
            if added:
                uid = entry.get(UID)
                # documents saved before uids named their docks Panel0… by position
                added[-1].setObjectName(uid if isinstance(uid, str) and uid else f"Panel{i}")
            opened = [w for w in self.windows if w not in windows]
            if opened and isinstance(entry.get(GEOMETRY), str):
                _place(opened[-1], entry[GEOMETRY])
            arrangement = layout.from_json(entry.get(LAYOUT))
            if opened and isinstance(opened[-1], PanelWindow) and arrangement is not None:
                arranged.append((opened[-1], arrangement))
        for shown, arrangement in arranged:  # once every panel docked in them is back
            if shiboken6.isValid(shown):
                shown.panels.apply(arrangement)

    def _all_docks(self) -> list[PanelDock]:
        """The panel docks beside the table and in every tool window."""
        found = list(self.docks)
        for shown in self.windows:
            if isinstance(shown, PanelWindow):
                found += shown.docks
        return found


def _entry(widget: QWidget) -> dict | None:
    """The saved form of a tool's widget, if it can be restored."""
    if isinstance(widget, ToolPanel) and widget.tool_id:
        return {"tool": widget.tool_id, "state": widget.state()}
    return None


def _dock_entry(dock: PanelDock) -> dict | None:
    """The saved form of a docked panel, with the dock's uid."""
    entry = _entry(dock.widget())
    if entry is not None:
        entry[UID] = dock.objectName()
    return entry


def _place(shown: ToolWindow, text: str) -> None:
    try:
        geometry = base64.b64decode(text.encode("ascii"), validate=True)
    except ValueError:
        return
    shown.restoreGeometry(QByteArray(geometry))
