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
"""Sequence ▸ Align Sequences…: chains of the document's proteins aligned, pairwise or all
together, and the alignment kept with the document (the Sequence window shows it)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QListWidget,
    QListWidgetItem,
)

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.widgets.dialogs import ToolDialog
from chemsuite.core.jobs import CancelToken
from chemsuite.macromolecule.align import matrices, msa, pairwise
from chemsuite.macromolecule.align import superpose as fitting
from chemsuite.macromolecule.align.model import MSA, PAIRWISE, AlignedRow, Alignment
from chemsuite.macromolecule.structure.model import Structure

from ..prepare.prepare_dialog import proteins, structure_of
from ..tool import dialog_parent, macromolecule_workspace, say
from .superpose import chain_named, protein_chains

_ROLE = Qt.ItemDataRole.UserRole
#: the methods, as the dialog lists them
METHODS = (("Multiple", MSA), ("Pairwise, Free End Gaps", pairwise.ENDS_FREE),
           ("Pairwise, Global", pairwise.GLOBAL), ("Pairwise, Local", pairwise.LOCAL))  # fmt: skip


@dataclass(frozen=True)
class Chosen:
    protein: str
    chain: str  # its label
    name: str  # what the user sees: "1ATP · E"


def align_chains(
    chosen: list[tuple[Chosen, Structure, int]], method: str, matrix: str, gap_open: float,
    gap_extend: float, structures: bool, cancel: CancelToken | None = None,
) -> Alignment:  # fmt: skip
    """The alignment of the chosen chains (each with its structure and the model shown): no
    Qt, no table, so it runs in a job."""
    chains = []
    for item, s, _ in chosen:
        found = chain_named(s, item.chain)
        if found is None:
            raise ValueError(f"{item.name} is gone")
        chains.append(found)
    letters = [c.letters for c in chains]
    parameters = {"method": method, "matrix": matrix, "gap_open": gap_open,
                  "gap_extend": gap_extend}  # fmt: skip
    if method == MSA:
        anchors = None
        if structures:
            anchors = [fitting.anchors(s, c, model) if _has_coordinates(s, c) else None
                       for (_, s, model), c in zip(chosen, chains, strict=True)]  # fmt: skip
            parameters["structures"] = sum(a is not None for a in anchors)
        positions = msa.align(letters, matrix=matrix, gap_open=gap_open, gap_extend=gap_extend,
                              anchors=anchors, cancel=cancel)  # fmt: skip
        kind = MSA
    else:
        pair = pairwise.align(letters[0], letters[1], mode=method, matrix=matrix,
                              gap_open=gap_open, gap_extend=gap_extend)  # fmt: skip
        positions = np.stack([pair.a, pair.b]).astype(np.int32)
        parameters["identity"] = round(pair.identity, 4)
        kind = PAIRWISE
    rows = tuple(AlignedRow(item.protein, item.chain, positions[k].astype(np.int32), letters[k])
                 for k, (item, _, _) in enumerate(chosen))  # fmt: skip
    title = " · ".join(item.name for item, _, _ in chosen[:3])
    if len(chosen) > 3:
        title += f" and {len(chosen) - 3} more"
    return Alignment(rows, kind, parameters, title)


def _has_coordinates(s: Structure, chain) -> bool:
    return int((chain.residue_at >= 0).sum()) >= fitting.MIN_PAIRS and s.n_atoms > 0


class AlignDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(dialog_parent(ctx), "Align Sequences", guide="align-sequences")
        self.ctx = ctx
        inputs = self.section("Input")
        self.chains = QListWidget()
        for id, name in proteins(ctx):
            s = structure_of(ctx, id)
            for k, (label, _) in enumerate(protein_chains(s) if s is not None else []):
                item = QListWidgetItem(f"{name} · {label}")
                item.setData(_ROLE, Chosen(id, label, f"{name} · {label}"))
                item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                item.setCheckState(Qt.CheckState.Checked if k == 0 else Qt.CheckState.Unchecked)
                self.chains.addItem(item)
        inputs.row("Chains", self.chains, help="The chains to align, from any of the proteins")

        method = self.section("Method")
        self.method = QComboBox()
        for title, key in METHODS:
            self.method.addItem(title, key)
        method.row("Method", self.method,
                   help="Multiple aligns every chain at once (progressive, with consistency); "
                        "the pairwise methods align exactly two")  # fmt: skip
        self.structures = QCheckBox("Use coordinates")
        self.structures.setChecked(True)
        method.row("Structures", self.structures,
                   help="Chains with coordinates are also matched by superposing them, which "
                        "lines up distant homologs that sequence alone cannot")  # fmt: skip

        more = self.section("More Options", collapsed=True)
        self.matrix = QComboBox()
        for name in matrices.NAMES:
            self.matrix.addItem(name, name)
        self.matrix.setCurrentIndex(self.matrix.findData(msa.MATRIX))
        more.row("Matrix", self.matrix, help="The substitution scores")
        self.gap_open = _number(0.0, 50.0)
        more.row("Gap Open", self.gap_open, help="What opening a gap costs")
        self.gap_extend = _number(0.0, 10.0)
        more.row("Gap Extend", self.gap_extend, help="What each residue in a gap costs")

        self.chains.itemChanged.connect(lambda *_: self.refresh())
        self.method.currentIndexChanged.connect(lambda *_: self._defaults())
        self.matrix.currentIndexChanged.connect(lambda *_: self._defaults())
        self._defaults()

    def _defaults(self) -> None:
        """Each method's gap costs for the matrix: the multiple aligner's own, BLAST's for a
        pair."""
        matrix = self.matrix.currentData()
        if self.method.currentData() == MSA and matrix == msa.MATRIX:
            costs = (msa.GAP_OPEN, msa.GAP_EXTEND)
        else:
            costs = matrices.GAPS[matrix]
        self.gap_open.setValue(costs[0])
        self.gap_extend.setValue(costs[1])
        self.structures.setEnabled(self.method.currentData() == MSA)
        self.refresh()

    def chosen(self) -> list[Chosen]:
        return [self.chains.item(k).data(_ROLE) for k in range(self.chains.count())
                if self.chains.item(k).checkState() == Qt.CheckState.Checked]  # fmt: skip

    def problem(self) -> str:
        count = len(self.chosen())
        if self.chains.count() < 2:
            return "Aligning needs two protein chains in this document"
        if count < 2:
            return "Tick two chains or more"
        if self.method.currentData() != MSA and count != 2:
            return "A pairwise alignment takes exactly two chains"
        return ""

    def verb(self) -> str:
        count = len(self.chosen())
        return f"Align {count} Chains" if count >= 2 else "Align"

    def run(self):
        workspace = macromolecule_workspace(self.ctx)
        chosen = []
        for item in self.chosen():
            s = structure_of(self.ctx, item.protein)
            if s is None:
                continue
            shown = workspace.session().display(item.protein) if workspace.started else None
            chosen.append((item, s, shown.model if shown is not None else 0))
        method, matrix = self.method.currentData(), self.matrix.currentData()
        gap_open, gap_extend = self.gap_open.value(), self.gap_extend.value()
        structures = self.structures.isChecked()
        ctx = self.ctx

        def work(job):
            try:
                return align_chains(chosen, method, matrix, gap_open, gap_extend, structures,
                                    job.cancel_token), ""  # fmt: skip
            except ValueError as err:
                return None, str(err)

        def done(result) -> None:
            alignment, error = result
            if alignment is None:
                say(ctx, f"Could not align: {error}")
                return
            kept = macromolecule_workspace(ctx).alignments.add(alignment)
            show_alignment(ctx, kept.id)
            say(ctx, f"Aligned {len(kept.rows)} chains ({kept.width} columns)")

        return ctx.run(f"Aligning {len(chosen)} chains…", work, done)


def show_alignment(ctx: ToolContext, id: str) -> None:
    """Show kept alignment *id* in the viewer's Sequence window, when the viewer is open."""
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    from ..tool import TOOL_ID

    panel = ctx.find_panel(TOOL_ID)
    if isinstance(panel, MacromoleculePanel):
        panel.show_alignment(id)


def _number(low: float, high: float) -> QDoubleSpinBox:
    field = QDoubleSpinBox()
    field.setRange(low, high)
    field.setDecimals(1)
    field.setSingleStep(0.5)
    return field


def open_align(ctx: ToolContext):
    return ctx.show_dialog(AlignDialog(ctx))
