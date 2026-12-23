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

"""Data ▸ Calculator…, Standardize Values… and Random ▸: everyday helpers in the Data menu."""

from __future__ import annotations

from chemsuite.apps.table.document.tools import Tool, ToolContext, shown

MENU = ("Data",)
RANDOM = (*MENU, "Random")


def _calculator(ctx: ToolContext):
    from .calculator import CalculatorDialog

    return CalculatorDialog(ctx)


def _standardize(ctx: ToolContext):
    from .standardize_units import StandardizeUnitsDialog

    dialog = StandardizeUnitsDialog(ctx)
    ctx.show_dialog(dialog)
    return dialog


def _dialog(name: str):
    def open_(ctx: ToolContext):
        from . import random_dialogs

        dialog = getattr(random_dialogs, name)(ctx)
        ctx.show_dialog(dialog)
        return dialog

    return open_


TOOLS = (
    Tool(
        id="calculator",
        title="Calculator…",
        menu=MENU,
        open=shown(_calculator),
        dialog=_calculator,
        shortcut="Ctrl+Shift+=",
        tip="A new column from a formula: math, text, statistics and chemistry functions "
        "over other columns, e.g. 9 - log10([IC50 (nM)]) or MW([Structure]).",
    ),
    Tool(
        id="standardize_values",
        title="Standardize Values…",
        menu=MENU,
        open=_standardize,
        tip="Values given with a unit column (nM, µM, mg/mL…) as one new column in the unit "
        "you choose; molar and mass units convert through the molecular weight.",
    ),
    Tool(
        id="random_numbers",
        title="Random Numbers…",
        menu=RANDOM,
        open=_dialog("RandomNumbersDialog"),
        tip="Fill a column with random numbers: uniform, whole numbers, normal, log-normal or "
        "a random order, with an optional seed.",
    ),
    Tool(
        id="random_rows",
        title="Random Rows…",
        menu=RANDOM,
        open=_dialog("RandomRowsDialog"),
        tip="Pick a random sample of rows (a number or a percentage) and select them or save "
        "them as a list.",
    ),
)
