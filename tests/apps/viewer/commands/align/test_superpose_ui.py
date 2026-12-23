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
"""Superpose Proteins…: the mobile protein, its rows' ligands and its docking runs move in one
step, and one Undo puts all three back."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.align.superpose import transformed
from chemsuite.apps.viewer.commands import structures
from chemsuite.apps.viewer.commands.align import superpose
from chemsuite.apps.viewer.commands.context import ViewerContext
from chemsuite.apps.viewer.commands.window import TOOL_ID, macromolecule_workspace
from chemsuite.apps.viewer.structure import store
from chemsuite.apps.viewer.workspace.poses import DockedPoses, Pose
from chemsuite.bridge.columns import LIGAND_COLUMN, PROTEIN_COLUMN, mol_of
from tests.both_apps import viewer_context
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[4] / "data" / "protein"


def _turn() -> np.ndarray:
    c, s = np.cos(1.1), np.sin(1.1)
    out = np.eye(4)
    out[:3, :3] = [[c, 0, s], [0, 1, 0], [-s, 0, c]]
    out[:3, 3] = [20.0, -8.0, 4.0]
    return out


@pytest.fixture
def two(window, qtbot, monkeypatch):
    """Crambin, and a copy turned away from it with a linked 3D ligand row and a docked run."""
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = viewer_context(window)
    job = structures.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    crambin = store.as_structure(viewer_context(window).store.assets["1CRN"].payload)
    copy = structures.add_protein(ctx, transformed(crambin, _turn()), "COPY", "test")
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    ctx.bridge.add_rows({"Name": ["ethanol"], PROTEIN_COLUMN: [copy],
                  LIGAND_COLUMN: [Chem.MolToMolBlock(mol)]}, "Add",
                 structures=(LIGAND_COLUMN,))  # fmt: skip
    pose = Pose("ethanol", 1, -6.0, 0.0, 0.0, Chem.MolToMolBlock(mol))
    macromolecule_workspace(ctx).add_docked(DockedPoses(copy, (pose,)))
    return ctx, crambin, copy


def _ligand(ctx: ViewerContext) -> np.ndarray:
    row = ctx.bridge.row(int(ctx.bridge.ids("all")[-1]))
    return mol_of(row.ligand).GetConformer().GetPositions()


def _run(ctx: ViewerContext, copy: str) -> np.ndarray:
    block = macromolecule_workspace(ctx).runs(copy)[0].poses[0].molblock
    return Chem.MolFromMolBlock(block, removeHs=False).GetConformer().GetPositions()


def test_superposing_moves_protein_rows_and_runs_and_each_side_undoes_its_own(two, window) -> None:
    ctx, crambin, copy = two
    table = ctx.store
    was = (store.as_structure(table.assets[copy].payload).xyz(), _ligand(ctx), _run(ctx, copy))
    mobile = superpose.Mobile(copy, "A")
    mobiles = [(mobile, store.as_structure(table.assets[copy].payload))]
    fitting = superpose.fitting
    outcomes = superpose.fit_all(crambin, "A", "1CRN", mobiles, None, fitting.CUTOFF,
                                 fitting.CYCLES)  # fmt: skip
    said = superpose.apply(ctx, "1CRN", outcomes)
    assert "RMSD 0.00 Å over 46 of 46 Cα" in said
    back = np.linalg.inv(_turn())
    moved = store.as_structure(table.assets[copy].payload).xyz()
    assert np.allclose(moved, crambin.xyz(), atol=1e-2)
    assert np.allclose(_ligand(ctx), was[1] @ back[:3, :3].T + back[:3, 3], atol=1e-2)
    assert np.allclose(_run(ctx, copy), was[2] @ back[:3, :3].T + back[:3, 3], atol=1e-2)
    alignments = list(macromolecule_workspace(ctx).alignments)
    assert [a.title for a in alignments] == ["COPY onto 1CRN"]

    assert table.undo() == "Superpose COPY onto 1CRN"  # the protein and its runs
    assert np.allclose(store.as_structure(table.assets[copy].payload).xyz(), was[0])
    assert not np.allclose(_ligand(ctx), was[1])
    assert window.workspace.table.undo() == "Superpose COPY onto 1CRN"  # the rows' ligands
    assert np.allclose(_ligand(ctx), was[1])
    assert np.allclose(_run(ctx, copy), was[2])
    table.redo()
    assert np.allclose(store.as_structure(table.assets[copy].payload).xyz(), moved)
    assert np.allclose(_run(ctx, copy), was[2] @ back[:3, :3].T + back[:3, 3], atol=1e-2)


def test_a_chain_with_too_few_pairs_says_so(two) -> None:
    ctx, crambin, copy = two
    table = ctx.store
    pocket = np.zeros(crambin.n_residues, bool)
    pocket[:2] = True
    outcomes = superpose.fit_all(crambin, "A", "1CRN",
                                 [(superpose.Mobile(copy, "A"),
                                   store.as_structure(table.assets[copy].payload))],
                                 pocket, 2.0, 5)  # fmt: skip
    assert outcomes[0].fit is None and "at least 3" in outcomes[0].error


def test_the_superpose_dialog_moves_the_ticked_protein(two, qtbot) -> None:
    from chemsuite.apps.viewer.commands.align.superpose_dialog import SuperposeDialog

    ctx, crambin, copy = two
    dialog = SuperposeDialog(ctx)
    dialog.reference.setCurrentIndex(dialog.reference.findData("1CRN"))
    assert dialog.problem() == ""
    assert dialog.verb() == "Superpose 1 Protein"
    dialog.scope.set_value(superpose.POCKET)
    assert "focused ligand" in dialog.problem()
    dialog.scope.set_value(superpose.WHOLE)
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    moved = store.as_structure(ctx.store.assets[copy].payload).xyz()
    assert np.allclose(moved, crambin.xyz(), atol=1e-2)
    dialog.close()


def test_a_protein_under_review_is_not_moved(two) -> None:
    from chemsuite.apps.viewer.commands.align.superpose_dialog import SuperposeDialog
    from chemsuite.apps.viewer.workspace.reviews import Review

    ctx, _, copy = two
    macromolecule_workspace(ctx).set_review(Review(copy))
    dialog = SuperposeDialog(ctx)
    dialog.reference.setCurrentIndex(dialog.reference.findData("1CRN"))
    assert "under review" in dialog.problem()
    dialog.close()


def test_the_align_dialog_keeps_the_alignment(two, qtbot) -> None:
    from chemsuite.apps.viewer.align.model import MSA
    from chemsuite.apps.viewer.commands.align.align_dialog import AlignDialog

    ctx, _, copy = two
    dialog = AlignDialog(ctx)
    assert dialog.problem() == "" and dialog.verb() == "Align 2 Chains"
    job = dialog.run()
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    (kept,) = macromolecule_workspace(ctx).alignments
    assert kept.kind == MSA and [r.protein for r in kept.rows] == ["1CRN", copy]
    assert (kept.rows[0].positions == kept.rows[1].positions).all()  # the same sequence
    assert kept.parameters["structures"] == 2
    assert ctx.find_panel(TOOL_ID).sequence_alignment() == kept.id  # shown at once
    dialog.method.setCurrentIndex(dialog.method.findData("global"))
    assert dialog.problem() == ""
    dialog.chains.item(0).setCheckState(dialog.chains.item(0).checkState().Unchecked)
    assert dialog.problem() == "Tick two chains or more"
    dialog.close()


def test_the_dialogs_say_what_is_missing_in_an_empty_document(window) -> None:
    from chemsuite.apps.viewer.commands.align.align_dialog import AlignDialog
    from chemsuite.apps.viewer.commands.align.superpose_dialog import SuperposeDialog

    ctx = viewer_context(window)
    for made in (AlignDialog(ctx), SuperposeDialog(ctx)):
        assert "needs two" in made.problem()
        made.close()
