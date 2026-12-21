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
"""Structure ▸ Superpose Proteins…: proteins moved onto a reference chain by sequence
(:mod:`.superpose`)."""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QComboBox, QDoubleSpinBox, QListWidget, QListWidgetItem, QSpinBox

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.widgets.dialogs import Segmented, ToolDialog
from chemsuite.macromolecule.align import superpose as fitting

from ..prepare.prepare_dialog import proteins, shown_protein, structure_of
from ..tool import dialog_parent, macromolecule_workspace, say
from . import superpose

_ROLE = Qt.ItemDataRole.UserRole


class SuperposeDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(dialog_parent(ctx), "Superpose Proteins", guide="superpose-proteins")
        self.ctx = ctx
        inputs = self.section("Input")
        self.reference = QComboBox()
        for id, name in proteins(ctx):
            self.reference.addItem(name, id)
        chosen = shown_protein(ctx)
        if chosen is not None and self.reference.findData(chosen) >= 0:
            self.reference.setCurrentIndex(self.reference.findData(chosen))
        inputs.row("Reference", self.reference, help="The protein that stays where it is")
        self.chain = QComboBox()
        inputs.row("Chain", self.chain, help="The reference chain the others are fitted onto")
        self.mobile = QListWidget()
        inputs.row("Move", self.mobile,
                   help="The chains to move, one of each protein: each protein moves as a "
                        "whole, with its docked poses and the ligands of its rows")  # fmt: skip

        method = self.section("Method")
        self.scope = Segmented([(superpose.WHOLE, "Whole Chain"), (superpose.POCKET, "Pocket")])
        method.row("Fit On", self.scope,
                   help="Whole Chain fits every aligned Cα pair; Pocket fits only the reference "
                        f"residues within {fitting.POCKET_RADIUS:g} Å of the focused ligand, or "
                        "of the selection in the reference")  # fmt: skip

        more = self.section("More Options", collapsed=True)
        self.cutoff = QDoubleSpinBox()
        self.cutoff.setRange(1.0, 10.0)
        self.cutoff.setSingleStep(0.5)
        self.cutoff.setValue(fitting.CUTOFF)
        self.cutoff.setSuffix(" × RMSD")
        more.row("Outlier Cutoff", self.cutoff,
                 help="After each fit, pairs further apart than this many times the RMSD are "
                      f"left out and the fit is made again (never pairs within "
                      f"{fitting.KEEP_WITHIN:g} Å)")  # fmt: skip
        self.cycles = QSpinBox()
        self.cycles.setRange(0, 20)
        self.cycles.setValue(fitting.CYCLES)
        more.row("Cycles", self.cycles, help="Rounds of outlier rejection (0: fit every pair)")

        self.reference.currentIndexChanged.connect(lambda *_: self._fill())
        self.chain.currentIndexChanged.connect(lambda *_: self.refresh())
        self.mobile.itemChanged.connect(lambda *_: self.refresh())
        self.scope.changed.connect(lambda *_: self.refresh())
        self._fill()

    # -- the lists ----------------------------------------------------------------------------
    def _fill(self) -> None:
        reference = self.reference.currentData()
        self.chain.blockSignals(True)
        self.chain.clear()
        s = structure_of(self.ctx, reference) if isinstance(reference, str) else None
        for label, _ in superpose.protein_chains(s) if s is not None else []:
            self.chain.addItem(label, label)
        self.chain.blockSignals(False)
        self.mobile.blockSignals(True)
        self.mobile.clear()
        for id, name in proteins(self.ctx):
            if id == reference:
                continue
            other = structure_of(self.ctx, id)
            chains = superpose.protein_chains(other) if other is not None else []
            for k, (label, _) in enumerate(chains):
                item = QListWidgetItem(f"{name} · {label}")
                item.setData(_ROLE, (id, label))
                item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                item.setCheckState(Qt.CheckState.Checked if k == 0 else Qt.CheckState.Unchecked)
                self.mobile.addItem(item)
        self.mobile.blockSignals(False)
        self.refresh()

    def mobiles(self) -> list[superpose.Mobile]:
        out = []
        for k in range(self.mobile.count()):
            item = self.mobile.item(k)
            if item.checkState() == Qt.CheckState.Checked:
                protein, label = item.data(_ROLE)
                out.append(superpose.Mobile(protein, label))
        return out

    def pocket(self) -> np.ndarray | None:
        """The reference's pocket residues (by the focused ligand, else the selection in the
        reference), or None when neither is there."""
        reference = self.reference.currentData()
        workspace = macromolecule_workspace(self.ctx)
        if not isinstance(reference, str) or not workspace.started:
            return None
        session = workspace.session()
        shown = session.display(reference)
        if shown is None:
            return None
        s = shown.structure
        focused = session.focused_residue()
        if session.pose is None and focused is not None and focused[0] == reference:
            atoms = (s.residue_of == focused[1]) & shown.active
        else:
            atoms = shown.selected & shown.active
        if not atoms.any():
            return None
        return fitting.pocket(s, s.xyz(shown.model)[atoms], model=shown.model)

    # -- the kit ------------------------------------------------------------------------------
    def problem(self) -> str:
        reference = self.reference.currentData()
        if self.reference.count() < 2:
            return "Superposing needs two proteins in this document"
        if not isinstance(reference, str) or self.chain.currentData() is None:
            return "The reference has no protein chain"
        mobiles = self.mobiles()
        if not mobiles:
            return "Tick a chain to move"
        named = [m.protein for m in mobiles]
        if len(set(named)) < len(named):
            return "Tick one chain of each protein: a protein moves as a whole"
        workspace = macromolecule_workspace(self.ctx)
        for protein in named:
            if workspace.review(protein) is not None:
                return f"{self._name(protein)} has a preparation under review: apply or " \
                       "discard it first"  # fmt: skip
        if self.scope.value() == superpose.POCKET and self.pocket() is None:
            return "Pocket needs a focused ligand, or a selection, in the reference"
        return ""

    def verb(self) -> str:
        count = len(self.mobiles())
        return f"Superpose {count} Protein{'s' if count != 1 else ''}" if count else "Superpose"

    def run(self):
        reference = self.reference.currentData()
        label = self.chain.currentData()
        s = structure_of(self.ctx, reference) if isinstance(reference, str) else None
        if s is None or not isinstance(label, str):
            return None
        mobiles = [(m, structure_of(self.ctx, m.protein)) for m in self.mobiles()]
        found = [(m, ms) for m, ms in mobiles if ms is not None]
        scope = self.pocket() if self.scope.value() == superpose.POCKET else None
        cutoff, cycles = self.cutoff.value(), self.cycles.value()
        workspace = macromolecule_workspace(self.ctx)
        shown = workspace.session().display(reference) if workspace.started else None
        model = shown.model if shown is not None else 0
        name = self._name(reference)
        ctx = self.ctx

        def work(job):
            return superpose.fit_all(s, label, reference, found, scope, cutoff, cycles, model)

        def done(outcomes) -> None:
            say(ctx, superpose.apply(ctx, name, outcomes))

        return ctx.run(f"Superposing onto {name}…", work, done)

    def _name(self, protein: str) -> str:
        asset = self.ctx.table.assets.get(protein)
        return asset.name if asset is not None else protein


def open_superpose(ctx: ToolContext):
    return ctx.show_dialog(SuperposeDialog(ctx))
