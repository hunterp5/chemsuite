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
"""The Generate Conformers and Export Conformers dialogs."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QSpinBox,
)

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.tools.shared.written import structure_results
from chemsuite.chem.conformers import conforge, defaults
from chemsuite.chem.conformers.etkdg import ConformerSettings, generate_conformers
from chemsuite.chem.io.sdf import ADD_H, AS_STORED, REMOVE_H
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import (
    Field,
    OutputChoice,
    RowsChoice,
    Segmented,
    ToolDialog,
    column_field,
    inline,
)

#: Below this many rows the work runs on the job's thread: starting worker processes costs more.
POOL_MIN_ROWS = 50
SUFFIX = " 3D"  # how columns were named before the name became the chemist's to choose
#: what the new column is called unless the chemist names it otherwise
OUTPUT_COLUMN = "Conformers"
FORCE_FIELDS = {"mmff": "MMFF94 (UFF where MMFF lacks parameters)", "uff": "UFF", None: "None"}
METHODS = {"etkdg": "ETKDG (RDKit)", "conforge": "CONFORGE (CDPKit)"}

_last: ConformerSettings | None = None  # remembered for the session
_last_output = OUTPUT_COLUMN


#: the dialog opens on the shared defaults (`chem/conformers/defaults.py`), which shape alignment
#: and docking start from too.
default_settings = defaults.default_settings


def output_name(structure: str) -> str:
    """What a column generated from *structure* was called before the dialog asked."""
    return structure if structure.endswith(SUFFIX) else structure + SUFFIX


def looks_generated(name: str) -> bool:
    """Whether *name* looks like a column Generate Conformers made: the name it defaults to
    (numbered where it was repeated), or the ``" 3D"`` suffix earlier versions gave it."""
    numbered = name == OUTPUT_COLUMN or name.startswith(OUTPUT_COLUMN + " (")
    return name.endswith(SUFFIX) or numbered


class ConformerDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Generate Conformers", guide="generate-conformers")
        self.ctx = ctx

        inputs = self.section("Input")
        self.structure = QComboBox()
        # Generating from a column of conformers again would only re-embed; prefer the source.
        names = ctx.structure_columns()
        self.structure.addItems(names)
        default = ctx.default_structure_column()
        if default and default.endswith(SUFFIX) and default[: -len(SUFFIX)] in names:
            default = default[: -len(SUFFIX)]
        elif default and looks_generated(default):
            default = next((n for n in names if not looks_generated(n)), default)
        if default:
            self.structure.setCurrentText(default)
        inputs.row("Structures", self.structure)
        self.rows = inputs.row("Rows", RowsChoice(ctx))

        method = self.section("Method")
        self.method = QComboBox()
        for key, title in METHODS.items():
            self.method.addItem(title, key)
        if not conforge.available():
            item = self.method.model().item(self.method.findData("conforge"))
            item.setEnabled(False)
            item.setToolTip("CONFORGE needs the cdpkit package.")
        method.row(
            "Generator",
            self.method,
            help="ETKDG: RDKit's distance geometry, then a force field. CONFORGE: CDPKit's "
            "fragment and torsion libraries with MMFF94s (Seidel et al., JCIM 2023).",
        )
        self.count = QSpinBox()
        self.count.setRange(1, 300)
        method.row(
            "Conformers",
            self.count,
            help="At most this many per molecule; rigid molecules get fewer.",
        )
        self.prune = QDoubleSpinBox()
        self.prune.setRange(0.0, 5.0)
        self.prune.setSingleStep(0.1)
        self.prune.setSuffix(" Å")
        method.row(
            "Distinct above",
            self.prune,
            help="Conformers closer than this heavy-atom RMSD count as one (0: keep all).",
        )
        self.force_field = QComboBox()
        for key, title in FORCE_FIELDS.items():
            self.force_field.addItem(title, key)
        method.row("Optimize with", self.force_field)
        self.use_window = QCheckBox()
        self.window = QDoubleSpinBox()
        self.window.setRange(0.5, 200.0)
        self.window.setSuffix(" kcal/mol")
        method.row(
            "Energy window",
            inline(self.use_window, self.window),
            help="Drop conformers more than this above the molecule's lowest energy "
            "(needs a force field; CONFORGE always has one).",
        )

        output = self.section("Output")
        self.destination = OutputChoice(
            output,
            OUTPUT_COLUMN,
            source_help="Source replaces the column's structures with their new conformers "
            "(to regenerate a conformer column, say); a row that cannot be embedded keeps its "
            "structure. New Column writes them to a new column. Either way, Undo restores the "
            "table.",
            name_help="The new structure column, holding each row's conformers lowest energy "
            "first. A name already in the table is numbered rather than overwritten.",
        )
        self.destination.set_name(_last_output)

        more = self.section("More Options", collapsed=True)
        self.seed = QSpinBox()
        self.seed.setRange(-1, 2**31 - 1)
        self.seed.setSpecialValueText("Random")
        more.row(
            "Seed",
            self.seed,
            help="The same seed gives the same conformers every time (ETKDG; CONFORGE always "
            "does).",
        )

        self.recordable(
            structure=column_field(self.structure),
            rows=self.rows,
            generator=self.method,
            conformers=self.count,
            distinct_above=self.prune,
            optimize_with=self.force_field,
            use_energy_window=self.use_window,
            energy_window=self.window,
            seed=self.seed,
            **self.destination.recorded(),
        )
        self.set_settings(_last or default_settings())
        for signal in (
            self.structure.currentIndexChanged,
            self.method.currentIndexChanged,
            self.count.valueChanged,
            self.rows.changed,
            self.force_field.currentIndexChanged,
            self.use_window.toggled,
        ):
            signal.connect(lambda *_: self._update())
        self._update()

    # -- settings -----------------------------------------------------------------------------
    def set_settings(self, settings: ConformerSettings) -> None:
        method = settings.method if conforge.available() else "etkdg"
        self.method.setCurrentIndex(max(0, self.method.findData(method)))
        self.count.setValue(settings.count)
        self.prune.setValue(settings.prune_rms)
        self.force_field.setCurrentIndex(max(0, self.force_field.findData(settings.optimize)))
        self.use_window.setChecked(settings.energy_window is not None)
        self.window.setValue(settings.energy_window or 10.0)
        self.seed.setValue(settings.seed)

    def _conforge(self) -> bool:
        return self.method.currentData() == "conforge"

    def settings(self) -> ConformerSettings:
        optimize = self.force_field.currentData()
        energies = optimize is not None or self._conforge()
        return ConformerSettings(
            count=self.count.value(),
            prune_rms=self.prune.value(),
            optimize=optimize,
            energy_window=self.window.value() if self.use_window.isChecked() and energies else None,
            seed=self.seed.value(),
            method=self.method.currentData(),
        )

    def _update(self) -> None:
        etkdg = not self._conforge()
        energies = self.force_field.currentData() is not None or not etkdg
        self.force_field.setEnabled(etkdg)
        self.seed.setEnabled(etkdg)
        self.use_window.setEnabled(energies)
        self.window.setEnabled(energies and self.use_window.isChecked())
        self.refresh()

    def problem(self) -> str:
        if not self.structure.currentText():
            return "There is no structure column."
        if not len(self.rows.oids()):
            return "There are no rows to work on."
        return ""

    def verb(self) -> str:
        return f"Generate for {len(self.rows.oids()):,} Rows"

    # -- running ------------------------------------------------------------------------------
    def run(self):
        return self.generate(self.settings())

    def keep_settings(self) -> None:
        global _last, _last_output
        _last = self.settings()
        _last_output = self.output_column()

    def output_column(self) -> str:
        """The new column's name: what was typed, or the default when it is blank.
        ``apply_results`` makes it unique, so running again never overwrites."""
        return self.destination.name()

    def generate(self, settings: ConformerSettings):
        ctx = self.ctx
        name = self.structure.currentText()
        # Top to bottom as the window shows them, not in storage order: generating keeps the
        # rows it finished when canceled, and those should be the rows at the top of the
        # table rather than a scatter down a sorted one.
        oids = ctx.in_display_order(self.rows.oids())
        cells = ctx.structure_inputs(name, oids)  # workers parse unparsed cells
        target = self.destination.target(name)
        in_place = self.destination.in_place()

        def work(job):
            return generate_conformers(
                cells,
                settings,
                executor=ctx.workers_for(len(cells), POOL_MIN_ROWS),
                progress=job.report,
                cancel=job.cancel_token,
            )

        def done(batch) -> None:
            done_oids = oids[: len(batch.blobs)]  # after a cancel: only the first rows
            # Only the structures: the count is on each cell's badge and the energies travel
            # with the conformers, so neither needs a column of its own.
            results = {target: structure_results(done_oids, batch.blobs, batch.displays, in_place)}
            names = ctx.apply_results(results, label="Generate conformers",
                                      overwrite=self.destination.overwrite(name))  # fmt: skip
            made = int(batch.counts[batch.counts > 0].sum())
            message = (
                f"Generated {plural(made, 'conformer')} for "
                f"{plural(len(done_oids), 'row')} in “{names[target]}”"
            )
            if batch.failed:
                message += f"; {plural(batch.failed, 'structure')} could not be embedded"
            ctx.show_message(message)

        return ctx.run("Generating conformers…", work, done, keep_partial=True)


class ExportConformersDialog(ToolDialog):
    """Pick the 3D column and rows, then a file: every conformer becomes an SD record."""

    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Export Conformers to SDF", guide="export-conformers-sdf")
        self.ctx = ctx
        inputs = self.section("Input")
        self.structure = QComboBox()
        names = ctx.structure_columns()
        self.structure.addItems(names)
        generated = [n for n in names if looks_generated(n)]
        default = generated[-1] if generated else ctx.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        inputs.row(
            "Structures",
            self.structure,
            help="Each conformer is written as its own record, lowest energy first, with a "
            "“Conformer” field and the row's other columns as data fields.",
        )
        self.rows = inputs.row("Rows", RowsChoice(ctx, "selected" if len(ctx.selection) else "all"))
        output = self.section("Output")
        self.hydrogens = output.row(
            "Hydrogens",
            Segmented(((AS_STORED, "As Stored"), (ADD_H, "Add"), (REMOVE_H, "Remove")), AS_STORED),
            help="As Stored writes each structure's hydrogens as the table holds them. Add "
            "writes every hydrogen, placing missing ones on each conformer. Remove writes heavy "
            "atoms only (deuterium and hydrogens that define stereo stay). The table is not "
            "changed.",
        )
        self.path: Path | None = None  # chosen on OK
        self.recordable(
            structure=column_field(self.structure),
            rows=self.rows,
            hydrogens=self.hydrogens,
            file=Field(lambda: str(self.path or ""), self._set_path),
        )
        self.rows.changed.connect(lambda *_: self.refresh())
        self.refresh()

    def _set_path(self, path: str) -> None:
        self.path = Path(path) if path else None

    def problem(self) -> str:
        if not self.structure.currentText():
            return "There is no structure column."
        return ""

    def verb(self) -> str:
        return f"Export {len(self.rows.oids()):,} Rows…"

    def accept(self) -> None:
        if self._save_step is None and not self._problem():
            path, _ = QFileDialog.getSaveFileName(self, "Export Conformers", "", "SD files (*.sdf)")
            if not path:
                return
            self.path = Path(path if path.lower().endswith(".sdf") else f"{path}.sdf")
        super().accept()

    def run(self):
        assert self.path is not None  # asked for on OK, or a macro's
        return self.export(self.path)

    def export(self, path: Path):
        from chemsuite.apps.table.model.save import write_sdf

        ctx = self.ctx
        oids = self.rows.oids()
        structure = self.structure.currentText()
        hydrogens = self.hydrogens.value()
        snapshot = ctx.table.snapshot()

        def work(job) -> None:
            write_sdf(
                snapshot,
                path,
                oids=oids,
                structure=structure,
                all_conformers=True,
                hydrogens=hydrogens,
                progress=job.report,
                cancel=job.cancel_token,
            )

        return ctx.run(
            f"Exporting {path.name}…",
            work,
            lambda _r: ctx.show_message(f"Exported conformers to {path.name}"),
        )
