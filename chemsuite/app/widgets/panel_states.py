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
"""What is saved of the open panels: their states, a window's place, how the panes are arranged."""

from __future__ import annotations

import base64

from PySide6.QtCore import QByteArray
from PySide6.QtWidgets import QWidget

from chemsuite.core import layout

from ..shell.windows import ToolWindow
from .panel import ToolPanel
from .panel_dock import PanelDock
from .panel_window import PanelWindow

GEOMETRY = "geometry"  # a saved window's size and place (base64 of saveGeometry)
LAYOUT = "layout"  # a saved window's own panels' arrangement (core.layout JSON)
UID = "uid"  # a saved panel's dock, as the saved arrangements name it


def window_states(shown: ToolWindow) -> list[dict]:
    """The saved form of a tool window (its size and place and, when it holds panels, their
    arrangement) and then of each panel docked in it."""
    states = []
    entry = _entry(shown.panel)
    if entry is not None:
        geometry = bytes(shown.saveGeometry().data())
        entry[GEOMETRY] = base64.b64encode(geometry).decode("ascii")
        if isinstance(shown, PanelWindow):
            entry[LAYOUT] = layout.to_json(shown.panels.capture())
        states.append(entry)
    if isinstance(shown, PanelWindow):
        states += [e for e in map(dock_entry, shown.docks) if e is not None]
    return states


def _entry(widget: QWidget) -> dict | None:
    """The saved form of a tool's widget, if it can be restored."""
    if isinstance(widget, ToolPanel) and widget.tool_id:
        return {"tool": widget.tool_id, "state": widget.state()}
    return None


def dock_entry(dock: PanelDock) -> dict | None:
    """The saved form of a docked panel, with the dock's uid."""
    entry = _entry(dock.widget())
    if entry is not None:
        entry[UID] = dock.objectName()
    return entry


def place(shown: ToolWindow, text: str) -> None:
    try:
        geometry = base64.b64decode(text.encode("ascii"), validate=True)
    except ValueError:
        return
    shown.restoreGeometry(QByteArray(geometry))
