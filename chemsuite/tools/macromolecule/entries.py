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
"""The viewer in the table's menus: the Protein button, and the panes a document reopens."""

from __future__ import annotations

from chemsuite.app.document.tools import Tool
from chemsuite.app.shell.jobs import VIEWER

from . import tool
from .table_host import hosted

TOOLS = [
    Tool(
        id=tool.TOOL_ID,
        title="Protein Viewer",
        menu=(),
        bar_button="&Protein",
        open=hosted(tool.open_viewer),
        restore=hosted(tool.open_viewer),
        requires=("gemmi",),
        app=VIEWER,
        shortcut="Ctrl+Shift+R",
        tip="A workspace for macromolecules: open or fetch structures, cartoon and surface, "
        "selections, interactions and ligand pockets",
    ),
    Tool(
        id=tool.PREPARE_ID,
        title="Prepare…",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens its report panel
        open=hosted(tool.open_prepare),
        restore=hosted(tool.restore_report),
        requires=("gemmi",),
        app=VIEWER,
        tip="Hydrogens, missing side chains, Asn/Gln/His flips, His tautomers and protonation "
        "states, applied as one undoable edit with a report of what was decided",
    ),
    Tool(
        id=tool.INSPECT_ID,
        title="Inspect…",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens its panel
        open=hosted(tool.open_inspect),
        restore=hosted(tool.restore_inspect),
        requires=("gemmi",),
        app=VIEWER,
        tip="Everything a preparation would find and decide, each issue to fix or leave and "
        "each choice to overrule, applied as one undoable edit",
    ),
    Tool(
        id=tool.PHARMACOPHORES_ID,
        title="Pharmacophores",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens the panel
        open=hosted(tool.show_pharmacophores),
        restore=hosted(tool.restore_pharmacophores),
        requires=("gemmi",),
        app=VIEWER,
        tip="The pharmacophores kept with the document, listed beside the pockets they were "
        "worked out in",
    ),
    Tool(
        id=tool.SURFACES_ID,
        title="Surfaces",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens the pane
        open=hosted(tool.show_surfaces),
        restore=hosted(tool.restore_surfaces),
        requires=("gemmi",),
        app=VIEWER,
        tip="The surfaces of the document's proteins: whole proteins, chains, selections and "
        "ligand pockets, each shown, colored and made on its own",
    ),
    Tool(
        id=tool.EDITOR_ID,
        title="Editor",
        menu=(),  # the viewer's Edit menu holds it; this entry reopens the pane
        open=hosted(tool.show_editor),
        restore=hosted(tool.restore_editor),
        requires=("gemmi",),
        app=VIEWER,
        tip="Edit the structure in hand: the selected atoms' element and charge, a functional "
        "group in place of an atom, and the order of a bond clicked in the view",
    ),
    Tool(
        id=tool.POSES_ID,
        title="Poses",
        menu=(),  # this entry reopens the Poses panel with the document
        open=lambda ctx: None,
        restore=hosted(tool.restore_poses),
        requires=("gemmi",),
        app=VIEWER,
        tip="The poses of the last docking run, beside the pocket they were docked into",
    ),
    Tool(
        id=tool.SIMULATIONS_ID,
        title="Simulations",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens the panel
        open=hosted(tool.show_simulations),
        restore=hosted(tool.restore_simulations),
        requires=("gemmi",),
        app=VIEWER,
        tip="The molecular dynamics runs made in this document, and how each went",
    ),
    Tool(
        id=tool.SYSTEMS_ID,
        title="Systems",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens the panel
        open=hosted(tool.show_systems),
        restore=hosted(tool.restore_systems),
        requires=("gemmi",),
        app=VIEWER,
        tip="The solvated systems built in this document, ready to simulate",
    ),
    Tool(
        id=tool.RESTRAINTS_ID,
        title="Restraints",
        menu=(),  # one of the viewer's own menus holds it; this entry reopens the panel
        open=hosted(tool.show_restraints),
        restore=hosted(tool.restore_restraints),
        requires=("gemmi",),
        app=VIEWER,
        tip="Atoms held in place, frozen or held at a distance in the MD runs of their protein",
    ),
    Tool(
        id=tool.TRAJECTORY_ID,
        title="Trajectory Analysis",
        menu=(),  # Analyze… in the Simulations panel opens it; this entry reopens the panel
        open=hosted(tool.show_analysis),
        restore=hosted(tool.restore_analysis),
        requires=("gemmi",),
        app=VIEWER,
        tip="What is measured in the MD runs of each protein: RMSD, RMSF, distances, angles, "
        "dihedrals and the ligand's overview, as tables and plots",
    ),
]
