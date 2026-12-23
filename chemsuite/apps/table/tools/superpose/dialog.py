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
"""The Superpose dialog: rows onto a reference (a row or a protein's ligand), or each row's
conformers onto its first, optionally on a substructure, into a new column or back over the
structures. The reference is kept with the document as an asset that each superposed structure
names, so the Browser can show it."""

from __future__ import annotations

import numpy as np
import shiboken6
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QLineEdit,
    QPushButton,
    QSpinBox,
)
from rdkit import Chem

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.model.table.columns import NumberColumn
from chemsuite.apps.table.superpose import model as sp
from chemsuite.apps.table.superpose.run import align_conformers_rows, mol_of_cell, superpose_rows
from chemsuite.apps.table.superpose.substructure import MIN_ATOMS, parse_core
from chemsuite.apps.table.tools.protein import ligand_refs
from chemsuite.core.assets import Asset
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

from ..shared.poses import DELTA_E, new_reference_id, output_name, put, reference_asset
from ..shared.written import structure_results

#: Below this many rows the work runs on the job's thread: starting worker processes costs more.
POOL_MIN_ROWS = 20
BEST_CONFORMER = "Best Conformer"
ONTO_REFERENCE = "reference"
ONTO_FIRST = "conformers"
CURRENT_ROW = "row"
OPEN_VIEWER = "viewer"  # not a reference: what opens the viewer, whose ligands are
#: which conformers of each row a new column keeps
BEST = "best"
ALL = "all"
METHOD_TITLES = {
    sp.MCS: "Substructure (MCS)",
    sp.CORE: "Substructure (core)",
    sp.O3A: "Atoms (O3A)",
    sp.SHAPE: "Shape",
    sp.COLOR: "Shape + Features",
    sp.FIELD: "Field (Electrostatics + Shape)",
}
METHOD_HELP = (
    "Substructure: fit the atoms of a common core, the largest one (MCS) or one you give. "
    "Atoms: Open3DALIGN pairs atoms by type without a core. Shape: overlap of the "
    "molecules' volumes. Shape + Features: volume plus donors, acceptors, rings and "
    "charges (Combo is the two Tanimotos added, 0–2). Field: electrostatic potential "
    "overlap plus shape."
)

_last: tuple[str, sp.Settings] | None = None  # (mode, settings), remembered for the session


class SuperposeDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(ctx.parent, "Superpose", guide="superpose")
        self.ctx = ctx
        self._refs: list = []
        self._reference_cache: tuple[object, Chem.Mol | None] | None = None
        names = ctx.structure_columns()
        three_d = [n for n in names if n.endswith(" 3D")]
        default = three_d[-1] if three_d else ctx.default_structure_column()

        inputs = self.inputs = self.section("Input")
        self.structure = QComboBox()
        self.structure.addItems(names)
        if default:
            self.structure.setCurrentText(default)
        inputs.row(
            "Structures",
            self.structure,
            help="Each row's stored 3D conformers are all tried and the best fit kept; a row "
            "with only 2D gets conformers first (not when writing to Source).",
        )
        self.rows = inputs.row("Rows", RowsChoice(ctx))
        self.mode = QComboBox()
        self.mode.addItem("Onto a reference", ONTO_REFERENCE)
        self.mode.addItem("Each row's conformers onto its first", ONTO_FIRST)
        inputs.row("Superpose", self.mode)
        self.reference = QComboBox()
        self.reference.addItem("Current row", CURRENT_ROW)
        self._fill_ligands()
        self.reference.activated.connect(self._reference_picked)
        inputs.row(
            "Reference",
            self.reference,
            help="The table's current row (click another row to change it), or a ligand of a "
            "protein in the viewer, in its bound pose.",
        )
        self.reference_column = QComboBox()
        self.reference_column.addItems(names)
        if default:
            self.reference_column.setCurrentText(default)
        inputs.row(
            "Reference from",
            self.reference_column,
            help="The column the reference row's 3D structure is read from (its first conformer).",
        )

        self.method_section = self.section("Method")
        self.method = QComboBox()
        for key, title in METHOD_TITLES.items():
            self.method.addItem(title, key)
        self.method_section.row("Method", self.method, help=METHOD_HELP)
        self.core = QLineEdit()
        self.core.setPlaceholderText("SMILES or SMARTS")
        self.core.setClearButtonEnabled(True)
        draw = QPushButton("Draw…")
        draw.clicked.connect(lambda: self.draw_into(self.core, "Core"))
        self.core_row = inline(self.core, draw, stretch=0)
        self.method_section.row("Core", self.core_row)
        self.anchor = QLineEdit()
        self.anchor.setPlaceholderText("Optional SMILES or SMARTS")
        self.anchor.setClearButtonEnabled(True)
        draw_anchor = QPushButton("Draw…")
        draw_anchor.clicked.connect(lambda: self.draw_into(self.anchor, "Align On"))
        self.anchor_row = inline(self.anchor, draw_anchor, stretch=0)
        self.method_section.row(
            "Align on",
            self.anchor_row,
            help="A substructure to fit on, atom on atom. Onto a reference: the method then "
            "scores each conformer in that pose and keeps the best; rows without it are fitted "
            "as if none were given, and their Core RMSD is left blank. Conformers onto the "
            "first: each conformer is fitted on its atoms (the first match); rows without it "
            "are fitted on heavy atoms.",
        )

        output = self.output = self.section("Output")
        self.destination = OutputChoice(
            output,
            lambda: output_name(self.structure.currentText()),
            source_help="Source moves the structures where they are: every conformer is kept "
            "and only the coordinates change; a row that cannot be superposed, or has only 2D, "
            "keeps its structure. New Column writes a copy. Either way, Undo restores the "
            "table.",
        )
        self.keep = output.row(
            "Keep",
            Segmented(((BEST, "Best Conformer"), (ALL, "All Conformers")), BEST),
            help="Best Conformer keeps each row's best-fitting conformer alone. All "
            "Conformers keeps every one, each moved onto the reference by its own fit, in "
            "their stored order; Best Conformer still names the best.",
        )

        more = self.section("More Options", collapsed=True)
        self.ring_only = QCheckBox()
        self.complete_rings = QCheckBox()
        self.elements = QCheckBox()
        self.timeout = QSpinBox()
        self.timeout.setRange(1, 600)
        self.timeout.setSuffix(" s")
        more.row("Rings match rings only", self.ring_only)
        more.row("Complete rings only", self.complete_rings)
        more.row(
            "Compare elements",
            self.elements,
            help="Off: any atom matches any other, so only the bond pattern counts.",
        )
        more.row("MCS time limit", self.timeout, help="Per row: the best core found so far.")
        self.mcs_options = (self.ring_only, self.complete_rings, self.elements, self.timeout)
        self.typing = QComboBox()
        self.typing.addItem("MMFF94 types and charges", "mmff")
        self.typing.addItem("Crippen logP contributions", "crippen")
        more.row("Atom typing", self.typing)
        self.color_weight = QDoubleSpinBox()
        self.color_weight.setRange(0.0, 1.0)
        self.color_weight.setSingleStep(0.1)
        more.row(
            "Feature weight",
            self.color_weight,
            help="The share of the features in the optimization: 0 is shape only, 1 features only.",
        )
        self.charges = QComboBox()
        self.charges.addItem("Gasteiger", "gasteiger")
        self.charges.addItem("MMFF94", "mmff")
        more.row("Charges", self.charges)
        self.field_weight = QDoubleSpinBox()
        self.field_weight.setRange(0.0, 1.0)
        self.field_weight.setSingleStep(0.1)
        more.row(
            "Field weight",
            self.field_weight,
            help="The share of the field in the optimization: 0 is shape only, 1 field only.",
        )
        self.conformers = QSpinBox()
        self.conformers.setRange(1, 300)
        more.row(
            "Conformers for 2D rows",
            self.conformers,
            help="Generated as Generate Conformers does (CONFORGE where installed, else ETKDG).",
        )
        self.heavy_only = QCheckBox()
        more.row("Heavy atoms only", self.heavy_only, help="Fit conformers on heavy atoms only.")
        self.more = more

        mode, settings = _last or (ONTO_REFERENCE, sp.Settings())
        self.mode.setCurrentIndex(max(0, self.mode.findData(mode)))
        self.set_settings(settings)
        for signal in (
            self.destination.changed,
            self.keep.changed,
            self.structure.currentIndexChanged,
            self.mode.currentIndexChanged,
            self.reference.currentIndexChanged,
            self.reference_column.currentIndexChanged,
            self.method.currentIndexChanged,
            self.rows.changed,
            self.core.textChanged,
            self.anchor.textChanged,
        ):
            signal.connect(lambda *_: self._update())
        self.recordable(
            structure=column_field(self.structure),
            rows=self.rows,
            superpose=self.mode,
            reference=Field(self._reference_name, self._set_reference, used=self._onto_reference),
            reference_from=column_field(self.reference_column, self._from_row),
            method=self.method,
            core=self.core,
            align_on=self.anchor,
            **self.destination.recorded(),
            keep=self.keep,
            ring_only=self.ring_only,
            complete_rings=self.complete_rings,
            compare_elements=self.elements,
            time_limit=self.timeout,
            atom_typing=self.typing,
            feature_weight=self.color_weight,
            charges=self.charges,
            field_weight=self.field_weight,
            conformers=self.conformers,
            heavy_only=self.heavy_only,
        )
        stop = ctx.watch_current(lambda _oid: self._update())
        self.destroyed.connect(lambda *_: stop())
        unwatch = ligand_refs.watch_viewer(ctx, self._fill_ligands)
        self.destroyed.connect(lambda *_: unwatch())
        self._update()

    def _fill_ligands(self) -> None:
        """The viewer's ligands after the current row; with the viewer closed, what opens it."""
        if not shiboken6.isValid(self):
            return
        chosen = self.reference.currentData()
        chosen_ref = self._refs[chosen] if isinstance(chosen, int) else None
        self._refs = ligand_refs.ligand_refs(self.ctx)
        self._reference_cache = None
        self.reference.blockSignals(True)
        while self.reference.count() > 1:
            self.reference.removeItem(1)
        for index, ref in enumerate(self._refs):
            self.reference.addItem(ref.title, index)
        if ligand_refs.is_closed(self.ctx):
            self.reference.addItem("Open Protein Viewer", OPEN_VIEWER)
        if chosen_ref in self._refs:
            self.reference.setCurrentIndex(1 + self._refs.index(chosen_ref))
        self.reference.blockSignals(False)
        self.reference.currentIndexChanged.emit(self.reference.currentIndex())

    def _reference_picked(self, _index: int) -> None:
        if self.reference.currentData() == OPEN_VIEWER:
            self.reference.setCurrentIndex(0)
            ligand_refs.open_viewer(self.ctx)

    # -- settings -----------------------------------------------------------------------------
    def _from_row(self) -> bool:
        return self._onto_reference() and self.reference.currentData() == CURRENT_ROW

    def _reference_name(self) -> str:
        """The reference as a macro keeps it: the current row, or the ligand's title."""
        chosen = self.reference.currentData()
        return self._refs[chosen].title if isinstance(chosen, int) else CURRENT_ROW

    def _set_reference(self, name: str) -> None:
        titles = [CURRENT_ROW, *(ref.title for ref in self._refs)]
        if name in titles:
            self.reference.setCurrentIndex(titles.index(name))

    def set_settings(self, settings: sp.Settings) -> None:
        self.method.setCurrentIndex(max(0, self.method.findData(settings.method)))
        self.core.setText(settings.core)
        self.anchor.setText(settings.anchor)
        self.ring_only.setChecked(settings.mcs_ring_matches_ring)
        self.complete_rings.setChecked(settings.mcs_complete_rings)
        self.elements.setChecked(settings.mcs_compare_elements)
        self.timeout.setValue(settings.mcs_timeout)
        self.typing.setCurrentIndex(max(0, self.typing.findData(settings.o3a_typing)))
        self.color_weight.setValue(settings.color_weight)
        self.charges.setCurrentIndex(max(0, self.charges.findData(settings.charges)))
        self.field_weight.setValue(settings.field_weight)
        self.conformers.setValue(settings.conformers)
        self.heavy_only.setChecked(settings.heavy_only)
        self.keep.set_value(ALL if settings.all_conformers else BEST)  # Source is chosen each time

    def settings(self) -> sp.Settings:
        return sp.Settings(
            method=self.method.currentData(),
            core=self.core.text().strip(),
            anchor=self.anchor.text().strip(),
            mcs_ring_matches_ring=self.ring_only.isChecked(),
            mcs_complete_rings=self.complete_rings.isChecked(),
            mcs_compare_elements=self.elements.isChecked(),
            mcs_timeout=self.timeout.value(),
            o3a_typing=self.typing.currentData(),
            color_weight=self.color_weight.value(),
            charges=self.charges.currentData(),
            field_weight=self.field_weight.value(),
            conformers=self.conformers.value(),
            heavy_only=self.heavy_only.isChecked(),
            all_conformers=self.keep.value() == ALL,
            in_place=self._in_place(),
        )

    def _onto_reference(self) -> bool:
        return self.mode.currentData() == ONTO_REFERENCE

    def _in_place(self) -> bool:
        return self.destination.in_place()

    def _anchor_used(self) -> bool:
        """Whether "Align on" applies: always to conformers, to some methods onto a reference."""
        return not self._onto_reference() or self.method.currentData() in sp.ANCHORED

    def output_column(self) -> str:
        """The new column's name: the one typed, else "<column> superposed"."""
        return self.destination.name()

    def _update(self) -> None:
        onto = self._onto_reference()
        method = self.method.currentData()
        row = self.reference.currentData() == CURRENT_ROW
        inputs = self.inputs
        inputs.set_row_visible(self.reference, onto)
        inputs.set_row_visible(self.reference_column, onto and row)
        self.method_section.set_row_visible(self.method, onto)
        self.method_section.set_row_visible(self.core_row, onto and method == sp.CORE)
        self.method_section.set_row_visible(self.anchor_row, self._anchor_used())
        self.destination.update()
        self.output.set_row_visible(self.keep, onto and not self._in_place())
        more = self.more
        for option in self.mcs_options:
            more.set_row_visible(option, onto and method == sp.MCS)
        more.set_row_visible(self.typing, onto and method == sp.O3A)
        more.set_row_visible(self.color_weight, onto and method == sp.COLOR)
        more.set_row_visible(self.charges, onto and method == sp.FIELD)
        more.set_row_visible(self.field_weight, onto and method == sp.FIELD)
        more.set_row_visible(self.conformers, onto)
        more.set_row_visible(self.heavy_only, not onto)
        self.refresh()

    # -- the reference ------------------------------------------------------------------------
    def _reference_key(self) -> tuple:
        choice = self.reference.currentData()
        if not isinstance(choice, int):
            return (CURRENT_ROW, self.reference_column.currentText(), self.ctx.current_oid())
        return ("ligand", choice)

    def reference_mol(self) -> Chem.Mol | None:
        """The chosen reference as it is now (cached until the choice changes)."""
        key = self._reference_key()
        if self._reference_cache is not None and self._reference_cache[0] == key:
            return self._reference_cache[1]
        if key[0] == CURRENT_ROW:
            _kind, column, oid = key
            mol = None
            if column and oid is not None:
                mol = mol_of_cell(self.ctx.structure_inputs(column, [oid])[0])
        else:
            mol = ligand_refs.ligand_mol(self.ctx, self._refs[key[1]])
        self._reference_cache = (key, mol)
        return mol

    def _reference_asset(self, mol: Chem.Mol, settings: sp.Settings) -> Asset:
        key = self._reference_key()
        if key[0] == CURRENT_ROW:
            _kind, column, oid = key
            position = int(np.flatnonzero(self.ctx.table.oids == oid)[0]) + 1
            name = f"Row {position} ({column})"
            meta = {"source": "row", "oid": str(oid), "column": column}
        else:
            ref = self._refs[key[1]]
            name = ref.title
            meta = {"source": "protein", "protein": ref.protein, "ligand": ref.label}
        meta["method"] = settings.method
        if settings.anchored:
            meta["anchor"] = settings.anchor
        return reference_asset(new_reference_id(self.ctx), name, mol, meta)

    def draw_into(self, field: QLineEdit, title: str) -> None:
        from chemsuite.apps.table.sketcher import SketcherDialog

        dialog = SketcherDialog(field.text(), title, self)
        if not dialog.exec() or not dialog.molblock:
            return
        mol = Chem.MolFromMolBlock(dialog.molblock)
        if mol is not None:
            field.setText(Chem.MolToSmiles(mol))

    # -- checks -------------------------------------------------------------------------------
    def problem(self) -> str:
        if not self.structure.currentText():
            return "There is no structure column."
        if self.rows.problem():
            return self.rows.problem()
        if not len(self.rows.oids()):
            return "There are no rows to work on."
        anchor = None
        if self._anchor_used() and self.anchor.text().strip():
            anchor = parse_core(self.anchor.text())
            if anchor is None:
                return "“Align on” is not a valid SMILES or SMARTS."
            if anchor.GetNumAtoms() < MIN_ATOMS:
                return f"“Align on” needs at least {MIN_ATOMS} atoms."
        if not self._onto_reference():
            return ""
        if self.reference.currentData() == CURRENT_ROW and self.ctx.current_oid() is None:
            return "There is no current row: click the reference row in the table."
        mol = self.reference_mol()
        if mol is None:
            return "The reference could not be read."
        if not sp.has_3d(mol):
            column = self.reference_column.currentText()
            return f"The reference row has no 3D structure in “{column}”."
        if self.method.currentData() == sp.CORE:
            core = parse_core(self.core.text())
            if core is None:
                return "Enter or draw the core (SMILES or SMARTS)."
            if not mol.HasSubstructMatch(core):
                return "The core is not in the reference."
        if anchor is not None and not mol.HasSubstructMatch(anchor):
            return "The “Align on” substructure is not in the reference."
        return ""

    def verb(self) -> str:
        return f"Superpose {len(self.rows.oids()):,} Rows"

    # -- running ------------------------------------------------------------------------------
    def run(self):
        settings = self.settings()
        if self._onto_reference():
            return self.superpose(settings)
        return self.align_conformers(settings)

    def keep_settings(self) -> None:
        global _last
        _last = (self.mode.currentData(), self.settings())

    def _target(self) -> tuple[str, bool]:
        """The column written and whether it is the input (then a failed row keeps its own)."""
        source = self.structure.currentText()
        return self.destination.target(source), self._in_place()

    def superpose(self, settings: sp.Settings):
        ctx = self.ctx
        name = self.structure.currentText()
        oids = self.rows.oids()
        cells = ctx.structure_inputs(name, oids)
        reference = self.reference_mol()
        asset = self._reference_asset(reference, settings)
        target, in_place = self._target()

        def work(job):
            return superpose_rows(
                cells,
                reference,
                asset.id,
                settings,
                executor=ctx.workers_for(len(cells), POOL_MIN_ROWS),
                progress=job.report,
                cancel=job.cancel_token,
            )

        def done(batch) -> None:
            done_oids = oids[: len(batch.blobs)]  # after a cancel: only the first rows
            results = {
                target: structure_results(done_oids, batch.blobs, batch.displays, in_place),
                BEST_CONFORMER: (done_oids, NumberColumn.from_floats(batch.conformers, 0)),
            }
            if np.isfinite(batch.delta_e).any():
                results[DELTA_E] = (done_oids, NumberColumn.from_floats(batch.delta_e, 2))
            for score, values in batch.scores.items():
                decimals = sp.DECIMALS.get(score, 3)
                results[score] = (done_oids, NumberColumn.from_floats(values, decimals))
            names = ctx.apply_results(results, label="Superpose", extra_ops=[put(asset)],
                                      overwrite={target} if in_place else False)  # fmt: skip
            message = (
                f"Superposed {plural(len(done_oids) - batch.failed, 'row')} onto "
                f"{asset.name} in “{names[target]}”"
            )
            if batch.failed:
                message += f"; {plural(batch.failed, 'row')} could not be superposed"
            ctx.show_message(message)

        return ctx.run("Superposing…", work, done, keep_partial=True)

    def align_conformers(self, settings: sp.Settings):
        ctx = self.ctx
        name = self.structure.currentText()
        oids = self.rows.oids()
        cells = ctx.structure_inputs(name, oids)
        target, in_place = self._target()

        def work(job):
            return align_conformers_rows(
                cells,
                settings.heavy_only,
                anchor=settings.anchor,
                executor=ctx.workers_for(len(cells), POOL_MIN_ROWS * 5),
                progress=job.report,
                cancel=job.cancel_token,
            )

        def done(batch) -> None:
            done_oids = oids[: len(batch.blobs)]
            results = {target: structure_results(done_oids, batch.blobs, batch.displays, in_place)}
            for score, values in batch.scores.items():
                results[score] = (done_oids, NumberColumn.from_floats(values, 3))
            names = ctx.apply_results(results, label="Superpose conformers",
                                      overwrite={target} if in_place else False)  # fmt: skip
            message = f"Aligned the conformers of {plural(len(done_oids), 'row')} in "
            ctx.show_message(message + f"“{names[target]}”")

        return ctx.run("Aligning conformers…", work, done, keep_partial=True)
