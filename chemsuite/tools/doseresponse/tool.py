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
"""Analyze ▸ Dose-Response ▸ Fit Curves…"""

from __future__ import annotations

from chemsuite.app.document.tools import Tool, ToolContext


def _open(ctx: ToolContext):
    from .dialog import FitCurvesDialog

    dialog = FitCurvesDialog(ctx)
    ctx.show_dialog(dialog)
    return dialog


TOOL = Tool(
    id="doseresponse",
    title="Fit Curves…",
    menu=("Analyze", "Dose-Response"),
    open=_open,
    tip="Fit a 4-parameter curve to each compound's concentration–response points, into a new "
    "table of IC50s, Hill slopes and quality flags.",
)
