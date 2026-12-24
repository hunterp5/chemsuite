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
"""Chemistry ▸ 3D ▸ Ligand Strain… and Rank Conformers (GFN2)…"""

from __future__ import annotations

from chemsuite.apps.table.document.tool_api import Tool, ToolContext, shown


def _dialog(ctx: ToolContext):
    from .dialog import LigandStrainDialog  # imported on first use: keeps startup fast

    return LigandStrainDialog(ctx)


def _rank(ctx: ToolContext):
    from .rank_dialog import RankConformersDialog

    return RankConformersDialog(ctx)


TOOLS = (
    Tool(
        id="ligand_strain",
        title="Ligand Strain…",
        menu=("Chemistry", "3D"),
        open=shown(_dialog),
        dialog=_dialog,
        requires=("rdkit",),
        needs_structures=True,
        tip="What a 3D geometry costs the ligand, from GFN2-xTB: the energy above its nearest "
        "local minimum, in kcal/mol. Needs xtb (Settings ▸ External).",
    ),
    Tool(
        id="rank_conformers",
        title="Rank Conformers (GFN2)…",
        menu=("Chemistry", "3D"),
        open=shown(_rank),
        dialog=_rank,
        requires=("rdkit",),
        needs_structures=True,
        tip="Relax each conformer with GFN2 and order the ensemble by that energy rather than "
        "by MMFF94, with the global strain of a pose beside it. Needs xtb (Settings ▸ External).",
    ),
)
