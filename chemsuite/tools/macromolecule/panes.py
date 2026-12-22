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
"""The panes View ▸ Panels lists in the viewer: which are open, which have something to show,
and how each opens and closes.

A pane about one protein (its poses, its preparation report, its review) opens on the protein
in hand: the focused ligand's, else one with atoms selected, else a visible one.
"""

from __future__ import annotations

from collections.abc import Callable, Container
from typing import TYPE_CHECKING

from chemsuite.macromolecule.ui.panes import Pane

from . import tool

if TYPE_CHECKING:
    from chemsuite.app.document.tools import ToolContext


def panes(ctx: ToolContext) -> list[Pane]:
    """Every pane of the viewer, in the menu's order."""
    workspace = tool.macromolecule_workspace(ctx)

    def about(
        title: str,
        tool_id: str,
        having: Container[str],
        reopen: Callable[[ToolContext, dict], object],
    ) -> Pane:
        """A pane about one protein, of those *having* what it shows."""
        protein = _in_hand(ctx, having)
        return _pane(ctx, title, tool_id, lambda: reopen(ctx, {"protein": protein}), bool(protein))

    return [
        about("Preparation Report", tool.PREPARE_ID, workspace.reports, tool.restore_report),
        about("Inspect", tool.INSPECT_ID, workspace.reviews, tool.restore_inspect),
        about("Poses", tool.POSES_ID, workspace.poses, tool.restore_poses),
        _pane(ctx, "Editor", tool.EDITOR_ID, lambda: tool.show_editor(ctx)),
        _pane(ctx, "Surfaces", tool.SURFACES_ID, lambda: tool.show_surfaces(ctx)),
        _pane(ctx, "Pharmacophores", tool.PHARMACOPHORES_ID, lambda: tool.show_pharmacophores(ctx)),
        _pane(ctx, "Restraints", tool.RESTRAINTS_ID, lambda: tool.show_restraints(ctx)),
        _pane(ctx, "Systems", tool.SYSTEMS_ID, lambda: tool.show_systems(ctx)),
        _pane(ctx, "Simulations", tool.SIMULATIONS_ID, lambda: tool.show_simulations(ctx)),
        _pane(ctx, "Trajectory Analysis", tool.TRAJECTORY_ID, lambda: tool.show_analysis(ctx),
              bool(workspace.md_runs)),
    ]  # fmt: skip


def _pane(
    ctx: ToolContext,
    title: str,
    tool_id: str,
    show: Callable[[], object],
    available: bool = True,
) -> Pane:
    def toggle() -> None:
        if not _close(ctx, tool_id):
            show()

    return Pane(title, ctx.find_panel(tool_id, front=False) is not None, available, toggle)


def _close(ctx: ToolContext, tool_id: str) -> bool:
    """Close the pane as its header's ✕ does; False when it was not open."""
    panel = ctx.find_panel(tool_id, front=False)
    if panel is None:
        return False
    dock = panel.parentWidget()
    if panel.user_closing() and dock is not None:
        dock.close()
    return True


def _in_hand(ctx: ToolContext, having: Container[str]) -> str:
    """The protein a pane opens on, of the document's proteins in *having*; "" for none."""
    session = tool.macromolecule_workspace(ctx).session()
    focused = session.focused[0] if session.focused is not None else ""
    ranked = sorted(
        session.displays,
        key=lambda d: (d.id != focused, not d.selected.any(), not d.visible),
    )
    return next((d.id for d in ranked if d.id in having), "")
