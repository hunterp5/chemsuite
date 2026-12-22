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
    from .context import ViewerContext


def panes(ctx: ViewerContext) -> list[Pane]:
    """Every pane of the viewer, in the menu's order."""
    workspace = tool.macromolecule_workspace(ctx)

    def about(
        title: str,
        tool_id: str,
        having: Container[str],
        reopen: Callable[[ViewerContext, dict], object],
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
    ctx: ViewerContext,
    title: str,
    tool_id: str,
    show: Callable[[], object],
    available: bool = True,
) -> Pane:
    def toggle() -> None:
        if not _close(ctx, tool_id):
            show()

    return Pane(title, ctx.find_panel(tool_id, front=False) is not None, available, toggle)


def _close(ctx: ViewerContext, tool_id: str) -> bool:
    """Close the pane as its header's ✕ does; False when it was not open."""
    panel = ctx.find_panel(tool_id, front=False)
    if panel is None:
        return False
    dock = panel.parentWidget()
    if panel.user_closing() and dock is not None:
        dock.close()
    return True


def _in_hand(ctx: ViewerContext, having: Container[str]) -> str:
    """The protein a pane opens on, of the document's proteins in *having*; "" for none."""
    session = tool.macromolecule_workspace(ctx).session()
    focused = session.focused_protein()
    ranked = sorted(
        session.displays,
        key=lambda d: (d.id != focused, not d.selected.any(), not d.visible),
    )
    return next((d.id for d in ranked if d.id in having), "")


#: what reopens each pane from its saved state
RESTORE: dict[str, Callable[[ViewerContext, dict], object]] = {
    tool.PREPARE_ID: tool.restore_report,
    tool.INSPECT_ID: tool.restore_inspect,
    tool.PHARMACOPHORES_ID: tool.restore_pharmacophores,
    tool.SURFACES_ID: tool.restore_surfaces,
    tool.EDITOR_ID: tool.restore_editor,
    tool.POSES_ID: tool.restore_poses,
    tool.SIMULATIONS_ID: tool.restore_simulations,
    tool.SYSTEMS_ID: tool.restore_systems,
    tool.RESTRAINTS_ID: tool.restore_restraints,
    tool.TRAJECTORY_ID: tool.restore_analysis,
}


def restore(ctx: ViewerContext, tool_id: str, state: dict) -> None:
    """Show the pane *tool_id* again, or the viewer's own window, as *state* saved it."""
    if tool_id in RESTORE:
        RESTORE[tool_id](ctx, state)
    elif tool_id == tool.TOOL_ID:
        panel = ctx.find_panel(tool.TOOL_ID, front=False)
        if panel is not None:
            panel.set_state({k: v for k, v in state.items() if k in tool.WINDOW_STATE})
