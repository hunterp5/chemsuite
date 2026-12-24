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
"""The Ligand Strain dialog: GFN2-xTB local strain down a column (``docs/QM_PLAN.md`` X2).

Neither the method nor the solvent is a field, as in the viewer's own dialog
(:mod:`chemsuite.apps.viewer.commands.qm.strain_dialog`): GFN2 in the gas phase is what
``docs/qm/x0-review.md`` measured and what every strain in a document has to be, or the column
cannot be read down. The one setting a chemist may want is how hard the relaxation is asked to
converge, and it is folded away.
"""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QCheckBox, QComboBox, QVBoxLayout, QWidget

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table.columns import NumberColumn
from chemsuite.apps.table.tools.shared.rows import default_3d_column
from chemsuite.chem.qm import config, install, run
from chemsuite.chem.qm.batch import StrainResults, StrainSettings, strain_cells
from chemsuite.chem.qm.errors import NotInstalled
from chemsuite.chem.qm.program import Program
from chemsuite.core.wording import plural
from chemsuite.ui.shell.settings_hub import settings_hub
from chemsuite.ui.widgets.dialogs import RowsChoice, ToolDialog, column_field

#: output key -> (columns written, tooltip)
OUTPUTS = {
    "strain": (
        ("Ligand Strain",),
        "GFN2-xTB energy of the stored geometry above its nearest local minimum, in kcal/mol. "
        "Never negative, and calibrated rather than absolute: a deposited crystal pose reads "
        "about 7 and a docked pose about 12.",
    ),
    "geometry": (
        ("Strain Moved", "Strain Settled"),
        "Moved: how far the heavy atoms travelled to shed the strain (Å) — a large strain shed "
        "by a small movement is a clash, a small one shed by a large movement a floppy "
        "molecule. Settled: how far the restrained step itself moved them before the energy "
        "was taken.",
    ),
}
DEFAULT_OUTPUTS = ("strain",)
#: the convergence levels offered, as ``qm.run`` spells them. ``crude`` and ``vtight`` are left
#: out: the first stops before it has found a minimum, and the last costs several times as much
#: for a strain that moves by less than the number is read to.
LEVELS = (
    (run.SLOPPY, "Sloppy"),
    (run.LOOSE, "Loose"),
    (run.NORMAL, "Normal"),
    (run.TIGHT, "Tight"),
)

_last = StrainSettings()  # remembered for the session


def program(ctx: ToolContext, threads: int = 1) -> Program:
    """The xtb to run: the path set in Settings, chemsuite's downloaded copy, or one on ``PATH``.

    The cache folder is the one the viewer unpacks a download into, so **one download serves
    both applications**. Raises :class:`~chemsuite.chem.qm.errors.NotInstalled` when there is
    none anywhere, so the dialog can say where to set it up rather than start a job that fails.
    """
    return config.program(
        settings_hub().settings, ctx.cache_folder(install.RELEASE), threads=threads
    )


def problem(ctx: ToolContext) -> str:
    """Why a strain cannot be measured here, or ``""``. Starts no process."""
    try:
        program(ctx)
    except NotInstalled as absent:
        return f"{absent} Settings ▸ External is where it is set up or downloaded."
    return ""


class LigandStrainDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Ligand Strain", guide="ligand-strain")
        self.ctx = ctx

        inputs = self.section("Input")
        self.structure = QComboBox()
        self.structure.addItems(ctx.structure_columns())
        inputs.row(
            "Structures",
            self.structure,
            help="A column of 3D structures: conformers, docked poses or crystal structures. "
            "Each row is measured on its first conformer; rows without 3D are left empty. "
            "Hydrogens are added where a row has none.",
        )
        self.rows = inputs.row("Rows", RowsChoice(ctx))
        default = default_3d_column(ctx, self.rows.oids())
        if default:
            self.structure.setCurrentText(default)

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

        more = self.section("More Options", collapsed=True)
        self.level = QComboBox()
        for key, name in LEVELS:
            self.level.addItem(name, key)
        self.level.setCurrentIndex(max(0, self.level.findData(_last.level)))
        more.row(
            "Convergence",
            self.level,
            help="How hard the relaxation is asked to converge. Tighter costs more time for a "
            "strain that moves very little.",
        )

        self.recordable(
            structure=column_field(self.structure),
            rows=self.rows,
            convergence=self.level,
            **self.outputs,
        )
        self.rows.changed.connect(lambda *_: self.refresh())
        self.structure.currentIndexChanged.connect(lambda *_: self.refresh())
        self.refresh()

    # -- what will happen ---------------------------------------------------------------------
    def settings(self) -> StrainSettings:
        level = self.level.currentData()
        return StrainSettings(level=level if isinstance(level, str) else run.NORMAL)

    def chosen(self) -> list[str]:
        return [key for key, box in self.outputs.items() if box.isChecked()]

    def _rows(self) -> int:
        return len(self.rows.oids())

    def problem(self) -> str:
        if not self.structure.currentText():
            return "There is no structure column to measure."
        if not self._rows():
            return "There are no rows to measure."
        if not self.chosen():
            return "Choose at least one kind of column to write."
        return problem(self.ctx)

    def verb(self) -> str:
        return f"Measure {self._rows():,} Rows"

    def keep_settings(self) -> None:
        global _last
        _last = self.settings()

    # -- running --------------------------------------------------------------------------------
    def run(self):
        ctx = self.ctx
        if problem(ctx):  # a macro replaying this on a machine with no xtb
            return None
        # Top to bottom as the window shows them: a canceled run keeps the rows it finished, and
        # those should be the rows at the top of the table rather than a scatter down a sorted one.
        oids = ctx.in_display_order(self.rows.oids())
        cells = ctx.structure_inputs(self.structure.currentText(), oids)
        asked, chosen = self.settings(), self.chosen()
        engine = program(ctx)

        def work(job):
            return strain_cells(cells, engine, asked, progress=job.report, cancel=job.cancel_token)

        def done(results: StrainResults) -> None:
            finish(ctx, oids[: len(results)], results, chosen)

        return ctx.run("Measuring ligand strain…", work, done, keep_partial=True)


def finish(
    ctx: ToolContext, oids: np.ndarray, results: StrainResults, chosen: list[str]
) -> dict[str, str]:
    """Write the chosen columns for *oids* (the rows *results* covers), always as new columns;
    nothing when no row came back with a number."""
    if len(oids) and not results.measured:
        ctx.show_message(f"No row's strain could be measured; {reasons(results)}")
        return {}
    values = {
        "strain": [NumberColumn.from_floats(np.array(results.kcal, np.float64), 1)],
        "geometry": [
            NumberColumn.from_floats(np.array(results.moved, np.float64), 2),
            NumberColumn.from_floats(np.array(results.settled, np.float64), 2),
        ],
    }
    requested = [name for key in chosen for name in OUTPUTS[key][0]]
    flat = [value for key in chosen for value in values[key]]
    fresh = ctx.table.unique_names(requested)
    columns = {name: (oids, value) for name, value in zip(fresh, flat, strict=True)}
    written = ctx.apply_results(columns, label="Ligand Strain")
    ctx.show_message(summary(results))
    return written


def summary(results: StrainResults) -> str:
    """What the status bar says a run came to: the count, the worst number, and everything that
    means the column is not quite what it looks like."""
    said = f"Measured the strain of {plural(results.measured, 'row')}"
    worst = results.worst
    if worst is not None:
        said += f", worst {worst:.1f} kcal/mol"
    rest = reasons(results)
    return f"{said}; {rest}" if rest else said


def reasons(results: StrainResults) -> str:
    """Why some rows have no number, and what was done to the ones that do."""
    said = []
    if results.not_3d:
        said.append(f"{plural(results.not_3d, 'row')} had no 3D structure")
    if results.refused:
        said.append(f"{plural(len(results.refused), 'row')} xtb could not do")
    if results.hydrogens_added:
        said.append(f"hydrogens added to {plural(results.hydrogens_added, 'row')}")
    return ", ".join(said)
