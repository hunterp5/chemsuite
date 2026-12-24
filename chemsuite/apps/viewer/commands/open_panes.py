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
"""Opening the viewer's panes and dialogs, and reopening the panes a saved session had.

Each imports its feature only when it is asked for, so starting the viewer loads none of them.
"""

from __future__ import annotations

from .context import ViewerContext

#: Structure ▸ Prepare…, which also reopens its report panel
#: (``chemsuite.apps.viewer.ui.report.TOOL_ID``, kept in step by the tests)
PREPARE_ID = "protein-prepare"
#: the Poses panel (``chemsuite.apps.viewer.ui.poses.TOOL_ID``, kept in step by the tests)
POSES_ID = "protein-poses"
#: Structure ▸ Inspect… and its panel (``chemsuite.apps.viewer.ui.inspector.TOOL_ID``)
INSPECT_ID = "protein-inspect"
#: the Pharmacophores panel (``chemsuite.apps.viewer.ui.pharmacophores.TOOL_ID``)
PHARMACOPHORES_ID = "protein-pharmacophores"
#: the Surfaces pane (``chemsuite.apps.viewer.ui.surfaces.TOOL_ID``)
SURFACES_ID = "protein-surfaces"
#: the Editor pane (``chemsuite.apps.viewer.ui.editor.TOOL_ID``)
EDITOR_ID = "protein-editor"
#: the Simulations panel (``chemsuite.apps.viewer.ui.md_runs.TOOL_ID``)
SIMULATIONS_ID = "protein-simulations"
#: the Systems panel (``chemsuite.apps.viewer.ui.md_systems.TOOL_ID``)
SYSTEMS_ID = "protein-systems"
#: the Restraints panel (``chemsuite.apps.viewer.ui.restraints.TOOL_ID``)
RESTRAINTS_ID = "protein-restraints"
#: the Trajectory Analysis panel (``chemsuite.apps.viewer.ui.md_analysis.TOOL_ID``)
TRAJECTORY_ID = "protein-trajectory-analysis"
#: the Pockets pane (``chemsuite.apps.viewer.ui.pockets.TOOL_ID``)
POCKETS_ID = "protein-pockets"


def open_prepare(ctx: ViewerContext):
    from .prepare.prepare_dialog import open_prepare as show

    return show(ctx)


def open_minimize(ctx: ViewerContext):
    from .md.minimize_dialog import open_minimize as show

    return show(ctx)


def open_simulate(ctx: ViewerContext):
    from .md.simulate_dialog import open_simulate as show

    return show(ctx)


def show_simulations(ctx: ViewerContext):
    from .md.simulate import show_simulations as show

    return show(ctx)


def restore_simulations(ctx: ViewerContext, state: dict):
    from .md.simulate import restore_simulations as reopen

    return reopen(ctx, state)


def open_build(ctx: ViewerContext):
    from .md.build_dialog import open_build as open_

    return open_(ctx)


def show_systems(ctx: ViewerContext):
    from .md.system import show_systems as show

    return show(ctx)


def restore_systems(ctx: ViewerContext, state: dict):
    from .md.system import restore_systems as reopen

    return reopen(ctx, state)


def show_restraints(ctx: ViewerContext):
    from .md.restraints import show_restraints as show

    return show(ctx)


def restore_restraints(ctx: ViewerContext, state: dict):
    from .md.restraints import restore_restraints as reopen

    return reopen(ctx, state)


def show_analysis(ctx: ViewerContext):
    from .md.analysis.pane import show_analysis as show

    return show(ctx)


def restore_analysis(ctx: ViewerContext, state: dict):
    from .md.analysis.pane import restore_analysis as reopen

    return reopen(ctx, state)


def family_regions(ctx: ViewerContext):
    from .regions.regions import family_regions as run

    return run(ctx)


def open_dock(ctx: ViewerContext, pocket: tuple[str, int] | None = None):
    """Dock Ligands…, its search box around the found *pocket* (a protein and the number of one
    of its pockets) where one is named."""
    from .dock.dock_dialog import open_dock as show

    return show(ctx, pocket)


def open_rescore(ctx: ViewerContext):
    from .dock.dock_dialog import open_rescore as show

    return show(ctx)


def open_strain(ctx: ViewerContext):
    from .qm.strain_dialog import open_strain as show

    return show(ctx)


def open_align(ctx: ViewerContext):
    from .align.align_dialog import open_align as show

    return show(ctx)


def open_superpose(ctx: ViewerContext):
    from .align.superpose_dialog import open_superpose as show

    return show(ctx)


def restore_report(ctx: ViewerContext, state: dict):
    from .prepare.prepare_dialog import open_report

    return open_report(ctx, state)


def restore_poses(ctx: ViewerContext, state: dict):
    from .dock.dock import open_poses

    return open_poses(ctx, state)


def open_pharmacophore(ctx: ViewerContext):
    from .pharmacophore.pharmacophore_dialog import open_pharmacophore_dialog

    return open_pharmacophore_dialog(ctx)


def show_pharmacophores(ctx: ViewerContext):
    from .pharmacophore.pharmacophore import open_pharmacophores

    return open_pharmacophores(ctx)


def show_surfaces(ctx: ViewerContext):
    from .surfaces import open_surfaces

    return open_surfaces(ctx)


def restore_surfaces(ctx: ViewerContext, state: dict):
    return show_surfaces(ctx)


def open_find_pockets(ctx: ViewerContext):
    from .pockets.pockets_dialog import open_find_pockets as show

    return show(ctx)


def show_pockets(ctx: ViewerContext):
    from .pockets.pockets import show_pockets as show

    return show(ctx)


def restore_pockets(ctx: ViewerContext, state: dict):
    from .pockets.pockets import restore_pockets as reopen

    return reopen(ctx, state)


def show_editor(ctx: ViewerContext, state: dict | None = None):
    from .editor import open_editor

    return open_editor(ctx, state)


def restore_editor(ctx: ViewerContext, state: dict):
    return show_editor(ctx, state)


def restore_pharmacophores(ctx: ViewerContext, state: dict):
    from .pharmacophore.pharmacophore import restore_pharmacophores as reopen

    return reopen(ctx, state)


def open_inspect(ctx: ViewerContext):
    from .prepare.inspect_dialog import open_inspect as show

    return show(ctx)


def restore_inspect(ctx: ViewerContext, state: dict):
    from .prepare.inspect_dialog import open_saved

    return open_saved(ctx, state)
