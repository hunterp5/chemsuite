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
"""Registration of the Structural Alerts tool."""

from __future__ import annotations

from chemsuite.apps.table.document.tool_api import Tool, ToolContext, shown


def _dialog(ctx: ToolContext):
    from .dialog import AlertsDialog  # imported on first use: keeps startup fast

    return AlertsDialog(ctx)


TOOL = Tool(
    id="structural_alerts",
    title="Structural Alerts…",
    menu=("Chemistry", "Calculate"),
    open=shown(_dialog),
    dialog=_dialog,
    requires=("rdkit",),
    needs_structures=True,
    tip="Flag substructures known to interfere with assays or make a poor lead: PAINS, "
    "Brenk, NIH and other filter sets, as a count and a names column each.",
)
