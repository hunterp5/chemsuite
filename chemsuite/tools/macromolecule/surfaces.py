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
"""Display ▸ Surfaces: the pane that makes and lists the document's surfaces, beside the viewer."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from . import tool

if TYPE_CHECKING:
    from chemsuite.app.document.tools import ToolContext


def open_surfaces(ctx: ToolContext):
    """Open the Surfaces pane beside the viewer, or bring the open one forward."""
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel
    from chemsuite.macromolecule.ui.surfaces import SurfacesPanel

    found = ctx.find_panel(SurfacesPanel.tool_id)
    if found is not None:
        return found

    def frame(points: np.ndarray) -> None:
        viewer = ctx.find_panel(tool.TOOL_ID, front=False)
        if isinstance(viewer, MacromoleculePanel):
            viewer.frame_atoms(points)

    panel = SurfacesPanel(tool.macromolecule_workspace(ctx).session(), frame)
    ctx.add_panel(panel, panel.title(), beside=ctx.find_panel(tool.TOOL_ID))
    return panel
