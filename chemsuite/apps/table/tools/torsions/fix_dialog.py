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
"""The Fix Bad Torsions dialog."""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QCheckBox, QComboBox

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table.columns import NumberColumn
from chemsuite.apps.table.tools.shared.rows import default_3d_column
from chemsuite.apps.table.tools.shared.written import structure_results
from chemsuite.chem.torsions.batch import FixResults, fix_cells
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import (
    OutputChoice,
    RowsChoice,
    ToolDialog,
    column_field,
)

TURNED = "Bonds Fixed"


class FixTorsionsDialog(ToolDialog):
    """Pick the 3D column and rows; every conformer's red bonds are turned to the nearest angle
    crystal structures show and the molecule is relaxed around each turn."""

    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Fix Bad Torsions", guide="fix-bad-torsions")
        self.ctx = ctx

        inputs = self.section("Input")
        self.structure = QComboBox()
        self.structure.addItems(ctx.structure_columns())
        inputs.row(
            "Structures",
            self.structure,
            help="A column of 3D structures: conformers, docked poses or crystal structures. "
            "Rows without 3D are left empty.",
        )
        self.rows = inputs.row("Rows", RowsChoice(ctx))
        default = default_3d_column(ctx, self.rows.oids())
        if default:
            self.structure.setCurrentText(default)

        output = self.section("Output")
        self.destination = OutputChoice(
            output,
            lambda: f"{self.structure.currentText()} Fixed",
            source_help="Write the fixed structures back into the column they came from, or "
            "into a new column beside it. A row with no bond to turn is written back "
            "unchanged.",
        )
        self.turned = QCheckBox(TURNED)
        self.turned.setToolTip(
            "How many bonds were turned in the row, counted over all of its conformers. A bond "
            "that could not be turned without making another bond red is left as it was and is "
            "not counted."
        )
        self.turned.setChecked(True)
        output.row("Also write", self.turned, help="A column counting the bonds turned.")

        self.recordable(
            structure=column_field(self.structure),
            rows=self.rows,
            **self.destination.recorded(),
            bonds_fixed=self.turned,
        )
        self.structure.currentIndexChanged.connect(lambda *_: self.refresh())
        self.destination.changed.connect(self.refresh)
        self.rows.changed.connect(lambda *_: self.refresh())
        self.refresh()

    # -- what will happen ---------------------------------------------------------------------
    def _rows(self) -> int:
        return len(self.rows.oids())

    def problem(self) -> str:
        if not self.structure.currentText():
            return "There is no structure column to fix."
        if not self._rows():
            return "There are no rows to fix."
        return ""

    def verb(self) -> str:
        return f"Fix {self._rows():,} Rows"

    # -- running ------------------------------------------------------------------------------
    def run(self):
        ctx = self.ctx
        name = self.structure.currentText()
        # Top to bottom as the window shows them: a canceled run keeps the rows it finished,
        # and those should be the rows at the top of the table rather than a scatter down it.
        oids = ctx.in_display_order(self.rows.oids())
        cells = ctx.structure_inputs(name, oids)
        target = self.destination.target(name)
        in_place = self.destination.in_place()
        with_counts = self.turned.isChecked()

        def work(job):
            return fix_cells(cells, progress=job.report, cancel=job.cancel_token)

        def done(results: FixResults) -> None:
            finish(ctx, oids[: len(results)], results, target, in_place, with_counts,
                   overwrite=self.destination.overwrite(name))  # fmt: skip

        return ctx.run("Fixing torsions…", work, done, keep_partial=True)


def finish(
    ctx: ToolContext,
    oids: np.ndarray,
    results: FixResults,
    target: str,
    in_place: bool,
    with_counts: bool,
    *,
    overwrite: bool = False,
) -> dict[str, str]:
    """Write the fixed structures for *oids* (the rows *results* covers), and the count of
    bonds turned when asked for, as one undoable step; nothing when no row had a 3D
    structure."""
    if len(oids) and _blank(results) == len(oids):
        ctx.show_message("No row had a 3D structure to fix; nothing was written")
        return {}
    written = {target: structure_results(oids, results.blobs, results.displays, in_place)}
    if with_counts:
        counts = NumberColumn.from_floats(np.array(results.turned, np.float64), 0)
        written[ctx.table.unique_names([TURNED])[0]] = (oids, counts)
    names = ctx.apply_results(written, label="Fix bad torsions", overwrite=overwrite)
    red = int(np.nansum(np.array(results.red_before, np.float64)))
    fixed = int(np.nansum(np.array(results.turned, np.float64)))
    message = (
        f"Turned {plural(fixed, 'bond')} in {plural(results.fixed_rows, 'row')} "
        f"into “{names[target]}”"
    )
    if fixed < red:
        message += f"; {red - fixed} could not be turned without making another bond red"
    if results.not_3d:
        message += f"; {plural(results.not_3d, 'row')} had no 3D structure"
    ctx.show_message(message)
    return names


def _blank(results: FixResults) -> int:
    return int(np.isnan(np.array(results.turned, np.float64)).sum())
