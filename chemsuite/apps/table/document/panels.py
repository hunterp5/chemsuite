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

A tool shows its work in a dock beside the table (``ToolContext.add_panel``). It belongs to the
document: it closes with it, and when its widget is a ``ToolPanel`` with a ``tool_id`` it is saved
with it and reopened by the tool's ``restore``. :class:`DocumentPanels` owns the list.

Each saved panel keeps its dock's uid, which the saved arrangements name it by.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable
from typing import TYPE_CHECKING

from PySide6.QtWidgets import QWidget

from chemsuite.ui.widgets.dock_host import BOTTOM, LEFT, RIGHT, DockHost
from chemsuite.ui.widgets.panel import ToolPanel
from chemsuite.ui.widgets.panel_states import (
    UID,
    dock_entry,
)

if TYPE_CHECKING:
    from .main_window import MainWindow
    from .tools import Tool

log = logging.getLogger(__name__)

#: the least width a first panel beside the table gets
PANEL_MIN_WIDTH = 360


class DocumentPanels(DockHost):
    """The tool panels of one document window: docks beside the table. The
    only owner of that list; the window, its tools and its saved session ask it."""

    window: MainWindow
    areas = (
        (LEFT, "Left of the Table"),
        (RIGHT, "Right of the Table"),
        (BOTTOM, "Below the Table"),
    )
    first_share = 1 / 2
    first_width = PANEL_MIN_WIDTH

    def widgets(self) -> list[QWidget]:
        """Every open panel."""
        return [dock.widget() for dock in self.docks]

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
        return None

    # -- saving and reopening ------------------------------------------------------------------
    def states(self) -> list[dict]:
        """Saved form of the open panels that can be restored (``Tool.restore``), each with its
        dock's uid."""
        states = [e for e in map(dock_entry, self.docks) if e is not None]
        return states + self.window.workspace.link_panels()

    def restore(self, saved: list, tools: Iterable[Tool]) -> None:
        from .tools import ToolContext

        by_id = {}
        for tool in tools:
            by_id.update(dict.fromkeys((*tool.aliases, tool.id), tool))
        for i, entry in enumerate(saved):
            tool = by_id.get(entry.get("tool")) if isinstance(entry, dict) else None
            if tool is None or tool.restore is None or tool.missing():
                log.warning("cannot restore saved panel %r", entry)
                continue
            docks = list(self.docks)
            try:
                tool.restore(ToolContext(self.window), dict(entry.get("state") or {}))
            except (KeyError, ValueError, TypeError):  # a damaged or outdated entry
                log.exception("failed to restore panel %r", entry)
                continue
            added = [d for d in self.docks if d not in docks]
            if added:
                uid = entry.get(UID)
                # documents saved before uids named their docks Panel0… by position
                added[-1].setObjectName(uid if isinstance(uid, str) and uid else f"Panel{i}")
