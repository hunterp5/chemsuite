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
"""Chemistry ▸ 3D ▸ Torsion Strain… and Fix Bad Torsions…"""

from __future__ import annotations

from chemsuite.apps.table.document.tools import Tool, ToolContext


def _open(ctx: ToolContext):
    from .dialog import TorsionStrainDialog  # imported on first use: keeps startup fast

    dialog = TorsionStrainDialog(ctx)
    ctx.show_dialog(dialog)
    return dialog


def _open_fix(ctx: ToolContext):
    from .fix_dialog import FixTorsionsDialog

    dialog = FixTorsionsDialog(ctx)
    ctx.show_dialog(dialog)
    return dialog


STRAIN = Tool(
    id="torsion_strain",
    title="Torsion Strain…",
    menu=("Chemistry", "3D"),
    open=_open,
    requires=("rdkit",),
    needs_structures=True,
    tip="Grade each 3D structure's rotatable bonds against crystal structures: statistical "
    "strain, red and amber bonds, and the worst bond, as columns.",
)

FIX = Tool(
    id="fix_torsions",
    title="Fix Bad Torsions…",
    menu=("Chemistry", "3D"),
    open=_open_fix,
    requires=("rdkit",),
    needs_structures=True,
    tip="Turn each 3D structure's red bonds to the nearest angle crystal structures show and "
    "relax the molecule around each turn.",
)

TOOLS = (STRAIN, FIX)
