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

from chemsuite.app.document.tools import ToolContext
from chemsuite.macromolecule.align.superpose import transformed
from chemsuite.macromolecule.structure import store
from chemsuite.macromolecule.workspace.poses import DockedPoses, Pose
from chemsuite.tools.macromolecule import superpose, tool
from chemsuite.tools.macromolecule.rows import LIGAND_COLUMN, PROTEIN_COLUMN, mol_of
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[2] / "data" / "protein"


def _turn() -> np.ndarray:
    c, s = np.cos(1.1), np.sin(1.1)
    out = np.eye(4)
    out[:3, :3] = [[c, 0, s], [0, 1, 0], [-s, 0, c]]
    out[:3, 3] = [20.0, -8.0, 4.0]
    return out


@pytest.fixture
def two(window, qtbot, monkeypatch):
    """Crambin, and a copy turned away from it with a linked 3D ligand row and a docked run."""
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = ToolContext(window)
    job = tool.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    crambin = store.as_structure(window.workspace.table.assets["1CRN"].payload)
    copy = tool.add_protein(ctx, transformed(crambin, _turn()), "COPY", "test")
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    ctx.add_rows({"Name": ["ethanol"], PROTEIN_COLUMN: [copy],
                  LIGAND_COLUMN: [Chem.MolToMolBlock(mol)]}, "Add",
                 structures=(LIGAND_COLUMN,))  # fmt: skip
    pose = Pose("ethanol", 1, -6.0, 0.0, 0.0, Chem.MolToMolBlock(mol))
    tool.macromolecule_workspace(ctx).add_docked(DockedPoses(copy, (pose,)))
    return ctx, crambin, copy


def _ligand(ctx: ToolContext) -> np.ndarray:
    (given,) = ctx.structure_inputs(LIGAND_COLUMN, ctx.table.oids[-1:])
    return mol_of(given).GetConformer().GetPositions()


def _run(ctx: ToolContext, copy: str) -> np.ndarray:
    block = tool.macromolecule_workspace(ctx).runs(copy)[0].poses[0].molblock
    return Chem.MolFromMolBlock(block, removeHs=False).GetConformer().GetPositions()


def test_superposing_moves_protein_rows_and_runs_and_one_undo_restores_them(two) -> None:
    ctx, crambin, copy = two
    table = ctx.table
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
    alignments = list(tool.macromolecule_workspace(ctx).alignments)
    assert [a.title for a in alignments] == ["COPY onto 1CRN"]

    table.undo()  # one step takes it all back
    assert np.allclose(store.as_structure(table.assets[copy].payload).xyz(), was[0])
    assert np.allclose(_ligand(ctx), was[1])
    assert np.allclose(_run(ctx, copy), was[2])
    table.redo()
    assert np.allclose(store.as_structure(table.assets[copy].payload).xyz(), moved)
    assert np.allclose(_run(ctx, copy), was[2] @ back[:3, :3].T + back[:3, 3], atol=1e-2)


def test_a_chain_with_too_few_pairs_says_so(two) -> None:
    ctx, crambin, copy = two
    table = ctx.table
    pocket = np.zeros(crambin.n_residues, bool)
    pocket[:2] = True
    outcomes = superpose.fit_all(crambin, "A", "1CRN",
                                 [(superpose.Mobile(copy, "A"),
                                   store.as_structure(table.assets[copy].payload))],
                                 pocket, 2.0, 5)  # fmt: skip
    assert outcomes[0].fit is None and "at least 3" in outcomes[0].error
