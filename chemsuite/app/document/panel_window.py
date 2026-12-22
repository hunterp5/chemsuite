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
"""A tool window whose own results dock beside it.

A workspace with a window of its own — the Protein Viewer — computes things there: what a
preparation decided, the poses a docking run produced. Those belong beside the structure they
describe, not beside the table in another window, so :class:`PanelWindow` is a
:class:`~chemsuite.app.shell.windows.ToolWindow` that can hold panel docks of its own, with
the same headers, tabs and Arrange menu as the panes beside the table: its
:class:`~chemsuite.app.document.dock_host.DockHost` is the same as the document window's,
without Filters, Search or the Layout menu.
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtGui import QCloseEvent
from PySide6.QtWidgets import QMenuBar, QStatusBar, QWidget

from ..shell.metrics import SEPARATOR_STYLE
from ..shell.windows import ToolWindow
from ..widgets.panel import ToolPanel
from .dock_host import DockHost
from .panel_dock import HIDE_DOCK_TABS, PanelDock


class PanelWindow(ToolWindow):
    """A tool window that can hold panel docks beside its own widget."""

    def __init__(
        self,
        widget: QWidget,
        title: str,
        *,
        name: Callable[[], str],
        menu_bar: QMenuBar | None = None,
        on_close: Callable[[], None] | None = None,
        status: QStatusBar | None = None,
        modified: Callable[[], bool] | None = None,
    ) -> None:
        super().__init__(widget, title, name=name, menu_bar=menu_bar, on_close=on_close,
                         status=status, modified=modified)  # fmt: skip
        # the tabs are in the panes' own headers, and a pane meets its neighbour at the same
        # hairline as beside the table
        self.setStyleSheet(SEPARATOR_STYLE + HIDE_DOCK_TABS)
        self.panels = DockHost(self)

    @property
    def docks(self) -> list[PanelDock]:
        return self.panels.docks

    def add_panel(self, widget: QWidget, title: str) -> PanelDock:
        """Show *widget* in a dock beside this window's own. Later panels join the last one
        as tabs, as they do beside the table."""
        return self.panels.add_panel(widget, title)

    def find_panel(self, tool_id: str, *, front: bool = True) -> QWidget | None:
        """The open panel of *tool_id* in this window: brought to the front, with the window,
        unless *front* is False."""
        for dock in self.docks:
            widget = dock.widget()
            if isinstance(widget, ToolPanel) and widget.tool_id == tool_id:
                if front:
                    self.bring_forward()
                    dock.show()
                    dock.raise_()
                return widget
        return None

    def panel_widgets(self) -> list[QWidget]:
        """The widgets of this window's docks (not its own central widget)."""
        return [dock.widget() for dock in self.docks]

    def closeEvent(self, event: QCloseEvent) -> None:
        self.panels.close_docks()
        super().closeEvent(event)
