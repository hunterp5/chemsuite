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
"""The Rank Conformers (GFN2) dialog (``docs/QM_PLAN.md`` X3).

Two things from one pass of xtb, because relaxing an ensemble is what produces the global minimum
the second of them is measured against:

- the ensemble **re-ordered by GFN2** rather than by MMFF94, each conformer carrying its GFN2
  energy, ΔE, population and method label;
- an optional **Global Strain** column for a pose column: how far that geometry sits above the
  best conformer the molecule has, which is a different question from
  [Ligand Strain](`dialog.py`)'s local number and is never folded into it.
"""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table.columns import NumberColumn
from chemsuite.apps.table.tools.shared.rows import default_3d_column
from chemsuite.apps.table.tools.shared.written import structure_results
from chemsuite.chem.qm import ensemble, run
from chemsuite.chem.qm.batch import StrainResults, StrainSettings, strain_cells
from chemsuite.chem.qm.ensemble import RankResults
from chemsuite.core.jobs import Canceled
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import (
    OutputChoice,
    RowsChoice,
    Segmented,
    ToolDialog,
    column_field,
)

from .dialog import LEVELS, problem, program

#: what the ranked column is called unless the chemist names it otherwise
OUTPUT_COLUMN = "Conformers (GFN2)"
#: the column the global strain goes in
GLOBAL_COLUMN = "Global Strain"
#: the Measure combo's first entry: no second column to measure
NO_MEASURE = "None"
#: whether the ranked column holds the GFN2 minima themselves or only the re-ordered geometries
RELAXED, AS_GENERATED = "relaxed", "generated"
GEOMETRIES = ((RELAXED, "Relaxed"), (AS_GENERATED, "As Generated"))

_last_level = run.NORMAL
_last_window = ensemble.WINDOW_KCAL
_last_geometries = RELAXED


class RankConformersDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Rank Conformers (GFN2)", guide="rank-conformers")
        self.ctx = ctx
        names = ctx.structure_columns()

        inputs = self.section("Input")
        self.structure = QComboBox()
        self.structure.addItems(names)
        inputs.row(
            "Conformers",
            self.structure,
            help="A column of 3D conformers. Each is relaxed to its own GFN2 minimum and the "
            "column is written back ordered by that energy, lowest first.",
        )
        self.rows = inputs.row("Rows", RowsChoice(ctx))
        default = default_3d_column(ctx, self.rows.oids())
        if default:
            self.structure.setCurrentText(default)
        self.measure = QComboBox()
        self.measure.addItem(NO_MEASURE, "")
        for name in names:
            self.measure.addItem(name, name)
        inputs.row(
            "Measure",
            self.measure,
            help="A column of poses or crystal structures to measure against the global minimum "
            "this ranking finds, as a Global Strain column. Leave it at None to rank only.",
        )

        method = self.section("Method")
        self.window = QDoubleSpinBox()
        self.window.setRange(0.5, 200.0)
        self.window.setSingleStep(0.5)
        self.window.setSuffix(" kcal/mol")
        self.window.setValue(_last_window)
        method.row(
            "Within",
            self.window,
            help="Only conformers this far above the ensemble's lowest are relaxed with GFN2; the "
            "rest are left out of the ranked column. They are compared by force-field energy, "
            "each relaxed first on a copy, so a conformer is not dropped for a clash. An "
            "ensemble that carries no energies has every conformer relaxed.",
        )
        self.geometries = method.row(
            "Geometries",
            Segmented(GEOMETRIES, _last_geometries),
            help="Relaxed writes the GFN2 minima themselves, so each energy belongs to the "
            "geometry it is reported for. As Generated keeps the coordinates and changes only "
            "the order.",
        )

        output = self.section("Output")
        self.destination = OutputChoice(
            output,
            OUTPUT_COLUMN,
            source_help="Source replaces the column's conformers with the ranked ones; New "
            "Column writes them beside it, leaving the generator's own ensemble in the table. "
            "Either way, Undo restores the table.",
            name_help="The new structure column, holding the ranked conformers lowest GFN2 "
            "energy first. A name already in the table is numbered rather than overwritten.",
        )
        self.global_strain = QCheckBox(GLOBAL_COLUMN)
        self.global_strain.setToolTip(
            "How far the Measure column's geometry sits above the best conformer found, in "
            "kcal/mol: its local strain plus the gap between its own minimum and the global "
            "one. Read it beside Ligand Strain — a small local strain with a large global one "
            "is a reasonable geometry of the wrong conformer."
        )
        output.row("Also", self.global_strain)

        more = self.section("More Options", collapsed=True)
        self.level = QComboBox()
        for key, name in LEVELS:
            self.level.addItem(name, key)
        self.level.setCurrentIndex(max(0, self.level.findData(_last_level)))
        more.row(
            "Convergence",
            self.level,
            help="How hard each relaxation is asked to converge. Tighter costs more time for "
            "energies that move very little.",
        )

        self.recordable(
            structure=column_field(self.structure),
            rows=self.rows,
            measure=column_field(self.measure, lambda: self.measure.currentText() != NO_MEASURE),
            within=self.window,
            geometries=self.geometries,
            global_strain=self.global_strain,
            convergence=self.level,
            **self.destination.recorded(),
        )
        for signal in (
            self.rows.changed,
            self.structure.currentIndexChanged,
            self.measure.currentIndexChanged,
        ):
            signal.connect(lambda *_: self._update())
        self.global_strain.toggled.connect(lambda *_: self.refresh())
        self._conformers = 0
        self._update()

    # -- what will happen ---------------------------------------------------------------------
    def _update(self) -> None:
        name = self.structure.currentText()
        self._conformers = self.ctx.conformer_count(name, self.rows.oids()) if name else 0
        measuring = bool(self.measure.currentData())
        self.global_strain.setEnabled(measuring)
        if not measuring:
            self.global_strain.setChecked(False)
        self.refresh()

    def settings(self) -> StrainSettings:
        level = self.level.currentData()
        return StrainSettings(level=level if isinstance(level, str) else run.NORMAL)

    def _rows(self) -> int:
        return len(self.rows.oids())

    def conformers(self) -> int:
        """How many conformers the chosen rows hold: the most the run can cost. The window keeps
        fewer, but which ones is only known once the force field has relaxed them all, and that
        is part of the run.

        Counted in :meth:`_update`, which is every time the column or the rows change, rather
        than in :meth:`verb` — that is asked on every repaint and this walks a molecule a row.
        """
        return self._conformers

    def problem(self) -> str:
        if not self.structure.currentText():
            return "There is no structure column to rank."
        if not self._rows():
            return "There are no rows to rank."
        return problem(self.ctx)

    def verb(self) -> str:
        found = self.conformers()
        return f"Rank Up to {found:,} Conformers" if found != 1 else "Rank 1 Conformer"

    def keep_settings(self) -> None:
        global _last_level, _last_window, _last_geometries
        _last_level = self.settings().level
        _last_window = self.window.value()
        _last_geometries = self.geometries.value()

    # -- running --------------------------------------------------------------------------------
    def run(self):
        ctx = self.ctx
        if problem(ctx):  # a macro replaying this on a machine with no xtb
            return None
        name = self.structure.currentText()
        measure = self.measure.currentData() or ""
        wanted = bool(measure) and self.global_strain.isChecked()
        # Top to bottom as the window shows them: a canceled run keeps the rows it finished, and
        # those should be the rows at the top of the table rather than a scatter down a sorted one.
        oids = ctx.in_display_order(self.rows.oids())
        cells = ctx.structure_inputs(name, oids)
        poses = ctx.structure_inputs(measure, oids) if wanted else []
        asked, window = self.settings(), self.window.value()
        relaxed = self.geometries.value() == RELAXED
        engine = program(ctx)
        target = self.destination.target(name)
        in_place = self.destination.in_place()

        def work(job):
            # Both halves can be canceled, and ``ctx.run`` hands ``done`` whatever Canceled
            # carries: so the partial is re-raised in the same shape the finished result has,
            # and a cancel during the strains still keeps the ensembles already ranked.
            try:
                ranked = ensemble.rank_cells(cells, engine, asked, window,
                                             relaxed_geometries=relaxed,
                                             progress=job.report,
                                             cancel=job.cancel_token)  # fmt: skip
            except Canceled as stop:
                partial = stop.partial
                raise Canceled((partial, None) if partial is not None else None) from stop
            if not wanted:
                return ranked, None
            try:
                strains = strain_cells(poses[: len(ranked)], engine, asked,
                                       progress=job.report, cancel=job.cancel_token)  # fmt: skip
            except Canceled as stop:
                raise Canceled((ranked, stop.partial)) from stop
            return ranked, strains

        def done(found) -> None:
            if found is None:  # canceled before a single ensemble was ranked
                return
            ranked, strains = found
            finish(ctx, oids[: len(ranked)], ranked, strains, target, in_place,
                   self.destination.overwrite(name))  # fmt: skip

        return ctx.run("Ranking conformers…", work, done, keep_partial=True)


def globals_of(ranked: RankResults, strains: StrainResults) -> list[float]:
    """Each row's global strain: its local strain plus the gap between the two minima
    (:func:`chemsuite.chem.qm.ensemble.global_strain`). NaN where either half is missing."""
    import math

    out = []
    for row in range(len(ranked)):
        local = strains.kcal[row] if row < len(strains.kcal) else math.nan
        own = strains.relaxed[row] if row < len(strains.relaxed) else math.nan
        out.append(ensemble.global_strain(local, own, ranked.minima[row]))
    return out


def finish(
    ctx: ToolContext,
    oids: np.ndarray,
    ranked: RankResults,
    strains: StrainResults | None,
    target: str,
    in_place: bool,
    overwrite,
) -> dict[str, str]:
    """Write the ranked column, and the global strain when it was asked for; nothing when no row
    could be ranked."""
    if len(oids) and not ranked.ranked_rows:
        ctx.show_message(f"No row's conformers could be ranked; {reasons(ranked)}")
        return {}
    results = {target: structure_results(oids, ranked.blobs, ranked.displays, in_place)}
    if strains is not None:
        values = NumberColumn.from_floats(np.array(globals_of(ranked, strains), np.float64), 1)
        results[ctx.table.unique_names([GLOBAL_COLUMN])[0]] = (oids, values)
    written = ctx.apply_results(results, label="Rank conformers", overwrite=overwrite)
    ctx.show_message(summary(ranked, strains, written.get(target, target)))
    return written


def summary(ranked: RankResults, strains: StrainResults | None, column: str) -> str:
    """What the status bar says a run came to, led by the thing the tool exists to find out."""
    said = (
        f"Ranked {plural(ranked.relaxed, 'conformer')} in "
        f"{plural(ranked.ranked_rows, 'row')} into “{column}”"
    )
    if ranked.reordered:
        said += f"; GFN2 put a different conformer first in {plural(ranked.reordered, 'row')}"
    rest = reasons(ranked)
    if rest:
        said += f"; {rest}"
    if strains is not None and strains.hydrogens_added:
        said += f"; hydrogens added to {plural(strains.hydrogens_added, 'row')}"
    return said


def reasons(ranked: RankResults) -> str:
    """Why some rows have nothing, and what the ranked column leaves out."""
    said = []
    if ranked.outside:
        said.append(f"{plural(ranked.outside, 'conformer')} outside the window")
    if ranked.windowless:
        said.append(f"{plural(ranked.windowless, 'row')} had no energies to window on")
    if ranked.not_3d:
        said.append(f"{plural(ranked.not_3d, 'row')} had no 3D structure")
    if ranked.refused:
        said.append(f"{plural(len(ranked.refused), 'row')} xtb could not fully do")
    return ", ".join(said)
