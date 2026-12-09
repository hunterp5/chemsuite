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

"""Analyze… in the Simulations pane: which run, what to measure, what to make.

The work is :mod:`.md_analysis`'s.
"""

from __future__ import annotations

from PySide6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.widgets.dialogs import ToolDialog
from chemsuite.macromolecule.structure import store

from ..tool import dialog_parent, macromolecule_workspace
from . import md_analysis
from .md_analysis import AnalysisSettings


def _spin(low: float, high: float, step: float, value: float, suffix: str) -> QDoubleSpinBox:
    box = QDoubleSpinBox()
    box.setRange(low, high)
    box.setSingleStep(step)
    box.setDecimals(1)
    box.setSuffix(suffix)
    box.setValue(value)
    return box


class AnalyzeDialog(ToolDialog):
    def __init__(self, ctx: ToolContext, key: str) -> None:
        super().__init__(dialog_parent(ctx), "Analyze Run", guide="analyzing-a-run")
        self.ctx = ctx
        inputs = self._inputs = self.section("Input")
        self.run_box = QComboBox()
        for record in reversed(tuple(macromolecule_workspace(ctx).md_runs)):
            started = record.started[:16].replace("T", " ")
            self.run_box.addItem(f"{record.protein} · {started}" if started else record.protein,
                                 record.key)  # fmt: skip
        self.run_box.setCurrentIndex(max(self.run_box.findData(key), 0))
        inputs.row("Run", self.run_box, help="The run whose frames are measured.")
        self.ligand = QComboBox()
        inputs.row("Ligand", self.ligand,
                   help="The ligand whose RMSD, interactions and poses are followed.")  # fmt: skip
        method = self.section("Method")
        self.skip = method.row(
            "Skip First", _spin(0.0, 1000.0, 0.5, 0.0, " ns"),
            help="Frames in the first part of production are left out, while the complex "
            "settles. RMSD is measured against the first frame kept.",
        )  # fmt: skip
        self.skip.valueChanged.connect(lambda *_: self.refresh())
        more = self.section("More Options", collapsed=True)
        self.cutoff = more.row(
            "Cluster Cutoff", _spin(0.5, 10.0, 0.5, md_analysis.fa.CUTOFF, " Å"),
            help="Ligand poses within this heavy-atom RMSD of a cluster's center (fitted on "
            "the pocket) join it (the GROMOS method).",
        )  # fmt: skip
        output = self.section("Output")
        self.table = output.row("", QCheckBox("Frames Table"),
                                help="A new window with a row per frame (time, RMSDs, cluster "
                                "and each interaction held in at least 5% of frames) and a "
                                "line plot of the ligand's RMSD.")  # fmt: skip
        self.colour = output.row("", QCheckBox("Color by RMSF"),
                                 help="Color each residue of the protein by how far its "
                                 "α-carbon moved about its mean place: blue under 0.75 Å, "
                                 "then 1.25, 2 and 3 Å, red beyond.")  # fmt: skip
        self.clusters = output.row("", QCheckBox("Cluster Rows"),
                                   help="A row in this table per cluster of the ligand's poses, "
                                   "largest first: the representative pose, its frame and "
                                   "the share of frames.")  # fmt: skip
        for box in (self.table, self.colour, self.clusters):
            box.setChecked(True)
            box.toggled.connect(lambda *_: self.refresh())
        self.run_box.currentIndexChanged.connect(lambda *_: self._ligands())
        self._ligands()

    def _ligands(self) -> None:
        self.ligand.clear()
        record = macromolecule_workspace(self.ctx).md_runs.get(self.key)
        asset = self.ctx.table.assets.get(record.protein) if record is not None else None
        if asset is not None:
            for _residue, label in md_analysis.ligand_choices(store.as_structure(asset.payload)):
                self.ligand.addItem(label, label)
        self._inputs.set_row_visible(self.ligand, self.ligand.count() > 1)
        self.refresh()

    @property
    def key(self) -> str:
        key = self.run_box.currentData()
        return key if isinstance(key, str) else ""

    def settings(self) -> AnalysisSettings:
        label = self.ligand.currentData()
        return AnalysisSettings(
            ligand=label if isinstance(label, str) else "",
            skip_ns=float(self.skip.value()),
            cutoff=float(self.cutoff.value()),
            table=self.table.isChecked(),
            colour=self.colour.isChecked(),
            clusters=self.clusters.isChecked(),
        )

    def problem(self) -> str:
        return md_analysis.problem(self.ctx, self.key, self.settings())

    def verb(self) -> str:
        return "Analyze"

    def run(self):
        return md_analysis.analyse_run(self.ctx, self.key, self.settings())


def open_analyze(ctx: ToolContext, key: str):
    return ctx.show_dialog(AnalyzeDialog(ctx, key))
