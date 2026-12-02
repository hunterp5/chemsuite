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
"""Pharmacophores in the viewer: the panel that lists them, on the document's store.

The hypotheses live with the document (``macromolecule/workspace/pharmacophores.py``) and are
drawn by the viewer itself; this module is the bridge between them and the Pharmacophores
panel, which asks it to show, hide, light up or forget what it lists.
"""

from __future__ import annotations

from collections.abc import Sequence

from chemsuite.app.document.tools import ToolContext


def open_pharmacophores(ctx: ToolContext):
    """Open the Pharmacophores panel, docked beside the pocket, or bring the open one up to
    date (Tools ▸ Pharmacophores)."""
    from chemsuite.macromolecule.ui.pharmacophores import PharmacophorePanel

    from .tool import TOOL_ID, macromolecule_workspace

    workspace = macromolecule_workspace(ctx)
    store = workspace.pharmacophores

    def listed() -> list:
        """Those of proteins the document still holds: one whose protein was removed is kept,
        so an undo brings it back with its protein, but it is not listed meanwhile."""
        here = set(ctx.table.assets)
        return [one for one in store if one.protein in here]

    panel = ctx.find_panel(PharmacophorePanel.tool_id)
    if isinstance(panel, PharmacophorePanel):
        panel.fill(listed())
        return panel
    panel = PharmacophorePanel(
        listed(),
        show=lambda id, on: store.set_visible(id, on),
        show_feature=lambda id, index, on: store.set_feature_visible(id, index, on),
        remove=lambda id: store.remove(id),
        lit=lambda chosen: light(ctx, chosen),
    )

    def changed() -> None:
        """The store changed (one was added, hidden, moved with its protein or forgotten), or
        a protein was removed or brought back."""
        panel.fill(listed())

    stops = [store.changed.connect(changed), workspace.session().proteinsChanged.connect(changed)]
    panel.destroyed.connect(lambda *_: [stop() for stop in stops])
    ctx.add_panel(panel, panel.title(), beside=ctx.find_panel(TOOL_ID))
    return panel


def light(ctx: ToolContext, chosen: Sequence[tuple[str, int]]) -> bool:
    """Light the features *chosen* names in the pocket (the panel's selection); False when the
    viewer is not open."""
    viewer = viewer_panel(ctx)
    if viewer is None:
        return False
    viewer.light_pharmacophores(chosen)
    return True


def viewer_panel(ctx: ToolContext):
    """The open viewer, or None. Found without ``find_panel``, which brings its window
    forward: choosing a row must not throw the viewer over whatever is in front."""
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    for panel in ctx.parent.panels:
        if isinstance(panel, MacromoleculePanel):
            return panel
    return None


def restore_pharmacophores(ctx: ToolContext, state: dict):
    """Reopen the panel with the document (the hypotheses were saved with the protein
    workspace)."""
    return open_pharmacophores(ctx)
