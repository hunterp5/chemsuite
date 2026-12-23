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
"""Edit ▸ Editor: the pane that edits atoms, groups and bonds, beside the viewer."""

from __future__ import annotations

from typing import TYPE_CHECKING

from .window import TOOL_ID, macromolecule_workspace

if TYPE_CHECKING:
    from .context import ViewerContext


def open_editor(ctx: ViewerContext, state: dict | None = None):
    """Open the Editor pane beside the viewer, or bring the open one forward."""
    from chemsuite.apps.viewer.ui.editor import EditorPanel
    from chemsuite.apps.viewer.ui.panel import MacromoleculePanel

    found = ctx.find_panel(EditorPanel.tool_id)
    if found is not None:
        return found

    def viewer() -> MacromoleculePanel | None:
        panel = ctx.find_panel(TOOL_ID, front=False)
        return panel if isinstance(panel, MacromoleculePanel) else None

    def say(text: str) -> None:
        panel = viewer()
        if panel is not None:
            panel.status.setText(text)

    def collars(on: bool) -> None:
        """The view collars the bonds that can be reordered while the pane is open."""
        panel = viewer()
        if panel is not None:
            panel.edit_bonds(on)

    panel = EditorPanel(macromolecule_workspace(ctx).session(), say, collars)
    if state:
        panel.set_state(state)
    ctx.add_panel(panel, panel.title(), beside=ctx.find_panel(TOOL_ID))
    return panel
