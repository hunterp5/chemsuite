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
"""Analyze ▸ Scoring ▸ Selectivity…"""

from __future__ import annotations

from chemsuite.apps.table.document.tool_api import Tool, ToolContext, shown


def _open(ctx: ToolContext):
    from .dialog import SelectivityDialog

    return SelectivityDialog(ctx)


TOOL = Tool(
    id="selectivity",
    title="Selectivity…",
    menu=("Analyze", "Scoring"),
    open=shown(_open),
    dialog=_open,
    tip="Log selectivity of a primary assay over off-targets, and flag narrow windows.",
)
