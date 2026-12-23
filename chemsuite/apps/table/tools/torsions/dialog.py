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
"""The Torsion Strain dialog."""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QCheckBox, QComboBox, QVBoxLayout, QWidget

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table.columns import NumberColumn
from chemsuite.chem.torsions.batch import FIRST, LEAST, StrainResults, grade_cells
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import (
    RowsChoice,
    ToolDialog,
    column_field,
)

#: output key -> (columns written, tooltip)
OUTPUTS = {
    "strain": (
        ("Torsion Strain",),
        "Statistical strain: -RT ln of each rotatable bond's frequency in crystal structures "
        "relative to its most common angle, summed over the bonds. It ranks how unusual the "
        "torsions are; it is not an energy.",
    ),
    "counts": (("Red Bonds", "Amber Bonds"), "How many rotatable bonds are red and amber."),
    "worst": (
        ("Worst Bond",),
        "The bond with the most strain, as its atoms and angle (C14–C20 0°), when it is red or "
        "amber; empty when every bond is green.",
    ),
    "conformer": (
        ("Least-Strained Conformer",),
        "Which conformer was graded, counting from 1.",
    ),
}
DEFAULT_OUTPUTS = ("strain", "counts", "worst")
MODES = {FIRST: "First Conformer", LEAST: "Least-Strained Conformer"}


def default_3d_column(ctx: ToolContext, oids) -> str | None:
    """The column a torsion dialog opens on: the current cell's when it holds 3D, else the
    first column whose first row does, else the default structure column."""
    names = ctx.structure_columns()
    current = ctx.default_structure_column()
    if len(oids):
        first = int(oids[0])
        ordered = [current] + [n for n in names if n != current] if current else names
        for name in ordered:
            if ctx.cell_has_3d(name, first):
                return name
    return current


class TorsionStrainDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Torsion Strain", guide="torsion-strain")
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
        default = self._default_column()
        if default:
            self.structure.setCurrentText(default)

        method = self.section("Method")
        self.mode = QComboBox()
        for key, label in MODES.items():
            self.mode.addItem(label, key)
        self.mode.currentIndexChanged.connect(lambda *_: self.refresh())
        method.row(
            "Grade",
            self.mode,
            help="For a row with several conformers: grade the first only, or every one and "
            "keep the least strained.",
        )

        output = self.section("Output")
        boxes = QWidget()
        layout = QVBoxLayout(boxes)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        self.outputs: dict[str, QCheckBox] = {}
        for key, (names, tip) in OUTPUTS.items():
            box = QCheckBox(", ".join(names))
            box.setToolTip(tip)
            box.setChecked(key in DEFAULT_OUTPUTS)
            box.toggled.connect(lambda *_: self.refresh())
            layout.addWidget(box)
            self.outputs[key] = box
        output.row(
            "Columns",
            boxes,
            help="Each run writes new columns. When a name is already taken, every column of "
            "the run gets the same suffix: (2), (3)…",
        )

        self.recordable(
            structure=column_field(self.structure), rows=self.rows, grade=self.mode, **self.outputs
        )
        self.rows.changed.connect(lambda *_: self.refresh())
        self.refresh()

    def _default_column(self) -> str | None:
        return default_3d_column(self.ctx, self.rows.oids())

    # -- what will happen ---------------------------------------------------------------------
    def chosen_mode(self) -> str:
        return self.mode.currentData()

    def chosen(self) -> list[str]:
        keys = [key for key, box in self.outputs.items() if box.isChecked()]
        return [k for k in keys if k != "conformer" or self.chosen_mode() == LEAST]

    def refresh(self) -> None:
        self.outputs["conformer"].setEnabled(self.chosen_mode() == LEAST)
        super().refresh()

    def _rows(self) -> int:
        return len(self.rows.oids())

    def problem(self) -> str:
        if not self.structure.currentText():
            return "There is no structure column to grade."
        if not self._rows():
            return "There are no rows to grade."
        if not self.chosen():
            return "Choose at least one kind of column to write."
        return ""

    def verb(self) -> str:
        return f"Grade {self._rows():,} Rows"

    # -- running ------------------------------------------------------------------------------
    def run(self):
        ctx = self.ctx
        oids = self.rows.oids()
        cells = ctx.structure_inputs(self.structure.currentText(), oids)
        mode, chosen = self.chosen_mode(), self.chosen()

        def work(job):
            return grade_cells(cells, mode, progress=job.report, cancel=job.cancel_token)

        def done(results: StrainResults) -> None:
            finish(ctx, oids[: len(results)], results, chosen)

        return ctx.run("Grading torsions…", work, done, keep_partial=True)


def finish(
    ctx: ToolContext, oids: np.ndarray, results: StrainResults, chosen: list[str]
) -> dict[str, str]:
    """Write the chosen columns for *oids* (the rows *results* covers), always as new columns;
    nothing when no row had a 3D structure."""
    if len(oids) and _blank(results) == len(oids):
        ctx.show_message("No row had a 3D structure to grade; nothing was written")
        return {}
    values = {
        "strain": [NumberColumn.from_floats(np.array(results.strain, np.float64), 2)],
        "counts": [
            NumberColumn.from_floats(np.array(results.red, np.float64), 0),
            NumberColumn.from_floats(np.array(results.amber, np.float64), 0),
        ],
        "worst": [results.worst],
        "conformer": [NumberColumn.from_floats(np.array(results.conformer, np.float64), 0)],
    }
    requested = [name for key in chosen for name in OUTPUTS[key][0]]
    flat = [value for key in chosen for value in values[key]]
    fresh = ctx.table.unique_names(requested)
    columns = {name: (oids, value) for name, value in zip(fresh, flat, strict=True)}
    written = ctx.apply_results(columns, label="Torsion Strain")
    message = f"Graded the torsions of {plural(len(oids) - _blank(results), 'row')}"
    if results.not_3d:
        message += f"; {plural(results.not_3d, 'row')} had no 3D structure"
    ctx.show_message(message)
    return written


def _blank(results: StrainResults) -> int:
    return int(np.isnan(np.array(results.strain, np.float64)).sum())
