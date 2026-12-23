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

"""The Standardize Structures dialog."""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QSpinBox,
    QWidget,
)

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table.columns import StructureColumn
from chemsuite.apps.table.structures.salts import COUNTERIONS
from chemsuite.apps.table.structures.standardize import (
    Options,
    StandardizeResults,
    standardize_cells,
)
from chemsuite.apps.table.tools.shared.written import structure_results
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import (
    OutputChoice,
    RowsChoice,
    ToolDialog,
    column_field,
)

POOL_MIN_ROWS = 200
PKA_POOL_MIN_ROWS = 1  # protonating takes seconds per molecule: always in worker processes
NOTES_COLUMN = "Standardization Notes"
SALTS_COLUMN = "Salts"

#: option -> (label, help), in the order the steps run
STEPS = {
    "cleanup": (
        "Clean up",
        "Remove explicit hydrogens, disconnect metals bonded to N, O or F, draw functional "
        "groups one way (nitro, N-oxides, azides…) and put charges on the strongest acid.",
    ),
    "strip_salts": ("Strip salts", "Keep the largest organic fragment."),
    "neutralize": (
        "Neutralize",
        "Add or remove hydrogens so charges cancel. Quaternary nitrogens stay charged.",
    ),
    "remove_isotopes": ("Remove isotopes", "Deuterium becomes hydrogen, ¹³C carbon, …"),
    "tautomer": (
        "Canonical tautomer",
        "One consistent tautomer per molecule (RDKit), so duplicates collapse. It is not "
        "necessarily the most stable or the bioactive form. Drawn stereocenters are kept.",
    ),
}
FORM_SALT = (
    "Form salt",
    "Add a counter-ion and balance the charge: an acid's ion protonates the strongest base "
    "in the molecule, a base's ion deprotonates the strongest acid. A molecule with no such "
    "site is left alone and the notes say so. Runs last, so stripping salts first switches "
    "one salt for another.",
)
PROTONATE = (
    "Protonate at pH",
    "The most populated protonation state at the pH, from chemsuite pKa (as the Major "
    "Species of Predict pKa).",
)
NOTES_HELP = (
    f"A “{NOTES_COLUMN}” column is always added: what changed in each structure, and any "
    "undefined stereo to resolve before docking. Stripping salts also writes a “"
    f"{SALTS_COLUMN}” column holding the fragments it removed, so they are not lost."
)


def output_name(source: str) -> str:
    return f"{source} (Standardized)"


class StandardizeDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Standardize Structures", guide="standardize")
        self.ctx = ctx

        inputs = self.section("Input")
        self.structure = QComboBox()
        self.structure.addItems(ctx.structure_columns())
        default = ctx.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        inputs.row("Structures", self.structure)
        self.rows = inputs.row("Rows", RowsChoice(ctx))

        steps = self.section("Steps")
        defaults = Options()
        self.steps: dict[str, QCheckBox] = {}
        for key, (label, tip) in STEPS.items():
            box = QCheckBox(label)
            box.setChecked(getattr(defaults, key))
            self.steps[key] = steps.row("", box, help=tip)
        protonation = QWidget()
        line = QHBoxLayout(protonation)
        line.setContentsMargins(0, 0, 0, 0)
        line.setSpacing(8)
        self.protonate = QCheckBox(PROTONATE[0])
        self.ph = QDoubleSpinBox()
        self.ph.setRange(0.0, 14.0)
        self.ph.setDecimals(1)
        self.ph.setSingleStep(0.1)
        self.ph.setValue(defaults.ph)
        self.ph.setEnabled(False)
        line.addWidget(self.protonate)
        line.addWidget(self.ph)
        line.addStretch(1)
        steps.row("", protonation, help=PROTONATE[1])
        self.protonate.toggled.connect(self.ph.setEnabled)

        salt = QWidget()
        salt_line = QHBoxLayout(salt)
        salt_line.setContentsMargins(0, 0, 0, 0)
        salt_line.setSpacing(8)
        self.form_salt = QCheckBox(FORM_SALT[0])
        self.counterion = QComboBox()
        for ion in COUNTERIONS:
            self.counterion.addItem(ion.label, ion.id)
        self.counterion.setEnabled(False)
        self.salt_count = QSpinBox()
        self.salt_count.setRange(1, 4)
        self.salt_count.setPrefix("× ")
        self.salt_count.setEnabled(False)
        salt_line.addWidget(self.form_salt)
        salt_line.addWidget(self.counterion)
        salt_line.addWidget(self.salt_count)
        salt_line.addStretch(1)
        steps.row("", salt, help=FORM_SALT[1])
        self.form_salt.toggled.connect(self.counterion.setEnabled)
        self.form_salt.toggled.connect(self.salt_count.setEnabled)

        output = self.section("Output")
        self.destination = OutputChoice(
            output,
            lambda: output_name(self.structure.currentText()),
            source_help="Source replaces the structures (a row keeps its structure when it "
            "cannot be standardized). New Column writes a copy, named in Column name. Either "
            "way, Undo restores the table. " + NOTES_HELP,
        )

        self.recordable(
            structure=column_field(self.structure),
            rows=self.rows,
            **self.steps,
            protonate=self.protonate,
            ph=self.ph,
            form_salt=self.form_salt,
            counterion=self.counterion,
            salt_count=self.salt_count,
            **self.destination.recorded(),
        )
        self.structure.currentTextChanged.connect(lambda *_: self.destination.update())
        self.structure.currentTextChanged.connect(lambda *_: self.refresh())
        for signal in (
            self.ph.valueChanged,
            self.rows.changed,
            self.destination.changed,
            self.counterion.currentIndexChanged,
            self.salt_count.valueChanged,
        ):
            signal.connect(lambda *_: self.refresh())
        for box in (*self.steps.values(), self.protonate, self.form_salt):
            box.toggled.connect(lambda *_: self.refresh())
        self.refresh()

    # -- what will happen ---------------------------------------------------------------------
    def options(self) -> Options:
        return Options(
            **{key: box.isChecked() for key, box in self.steps.items()},
            protonate=self.protonate.isChecked(),
            ph=self.ph.value(),
            salt=self.counterion.currentData() if self.form_salt.isChecked() else "",
            salt_count=self.salt_count.value(),
        )

    def _replacing(self) -> bool:
        return self.destination.in_place()

    def _rows(self) -> int:
        return len(self.rows.oids())

    def problem(self) -> str:
        if not self.structure.currentText():
            return "There is no structure column to standardize."
        if not self._rows():
            return "There are no rows to standardize."
        if not self.options().steps():
            return "Choose at least one step."
        return ""

    def verb(self) -> str:
        return f"Standardize {self._rows():,} Rows"

    # -- running ------------------------------------------------------------------------------
    def run(self):
        ctx = self.ctx
        source = self.structure.currentText()
        oids = self.rows.oids()
        cells = ctx.structure_inputs(source, oids)  # workers parse unparsed cells
        options = self.options()
        replace = self._replacing()
        target = self.destination.target(source)
        least = PKA_POOL_MIN_ROWS if options.protonate else POOL_MIN_ROWS

        def work(job):
            return standardize_cells(
                cells,
                options,
                executor=ctx.workers_for(len(cells), least),
                progress=job.report,
                cancel=job.cancel_token,
            )

        def done(results: StandardizeResults) -> None:
            finish(ctx, oids[: len(results)], results, source, target, replace)

        return ctx.run("Standardizing structures…", work, done, keep_partial=True)


def finish(
    ctx: ToolContext,
    oids: np.ndarray,
    results: StandardizeResults,
    source: str,
    target: str,
    replace: bool,
) -> dict[str, str]:
    """Write the results for *oids* (the rows *results* covers) into *target*, with the notes
    column. Replacing writes into *source* (*target*), where a row that could not be
    standardized keeps its structure; otherwise *target* is a new column.
    """
    columns: dict[str, tuple[np.ndarray, object]] = {
        target: structure_results(oids, results.blobs, results.texts, replace),
        NOTES_COLUMN: (oids, results.notes),
    }
    if any(results.salts):  # keep what a strip removed, rather than losing it
        columns[SALTS_COLUMN] = (oids, StructureColumn.from_texts(results.salts))
    written = ctx.apply_results(
        columns, label="Standardize Structures", overwrite={source} if replace else False
    )
    message = f"Standardized {plural(len(oids), 'row')}; {results.changed:,} changed"
    if results.failed:
        message += f"; {results.failed:,} could not be standardized"
    ctx.show_message(message)
    return written
