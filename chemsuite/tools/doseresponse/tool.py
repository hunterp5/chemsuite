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
"""Analyze ▸ Dose-Response ▸ Fit Curves…, Review Curves"""

from __future__ import annotations

import re

from chemsuite.app.document.tools import Tool, ToolContext
from chemsuite.core.table import Table

#: the points column Fit Curves writes, "Points (µM)" (the unit checked by the review pane)
POINTS_RE = re.compile(r"^Points \((M|mM|µM|nM|pM|fM)\)$")


def points_column(names: list[str]) -> str | None:
    """The first column of points Fit Curves writes."""
    return next((name for name in names if POINTS_RE.match(name)), None)


def _needs_points(table: Table) -> str:
    if points_column(table.column_names) is None:
        return "Needs a “Points (µM)” column, as Fit Curves writes"
    return ""


def _open(ctx: ToolContext):
    from .dialog import FitCurvesDialog

    dialog = FitCurvesDialog(ctx)
    ctx.show_dialog(dialog)
    return dialog


def _review(ctx: ToolContext):
    from .review import open_review

    return open_review(ctx)


def _restore_review(ctx: ToolContext, state: dict):
    from .review import restore

    return restore(ctx, state)


FIT = Tool(
    id="doseresponse",
    title="Fit Curves…",
    menu=("Analyze", "Dose-Response"),
    open=_open,
    tip="Fit a 4-parameter curve to each compound's concentration–response points, into a new "
    "table of IC50s, Hill slopes and quality flags.",
)

REVIEW = Tool(
    id="doseresponse_review",
    title="Review Curves",
    menu=("Analyze", "Dose-Response"),
    open=_review,
    restore=_restore_review,
    needs=_needs_points,
    tip="Each row's curve: leave points out and fix parameters, refitting the row.",
)
TOOLS = (FIT, REVIEW)
