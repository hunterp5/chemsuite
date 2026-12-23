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
"""Superpose, in the table, offers the ligands of the proteins open in the viewer."""

from __future__ import annotations

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolAlign

from chemsuite.apps.table.superpose.model import COLOR, COMBO, Settings
from chemsuite.apps.table.superpose.run import prepare_reference, superpose_one
from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.structure import io
from chemsuite.core.assets import Asset, PutAsset
from tests.apps.table.tools.superpose.test_superpose_ui import _install
from tests.both_apps import viewer_context
from tests.gui import gui

pytestmark = gui

DATA = Path(__file__).resolve().parents[1] / "data" / "protein"
ATP = "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O"


def test_offers_the_ligands_of_the_document_s_proteins(window) -> None:
    chem = _install(window)
    structure = io.read(DATA / "1atp.cif.gz")
    asset = Asset("1atp", "protein", "1ATP", structure)
    viewer_context(chem).store.edit("Add protein", [PutAsset("1atp", None, asset)])
    dialog = chem.open_tool("superpose")
    titles = [dialog.reference.itemText(i) for i in range(dialog.reference.count())]
    assert "1ATP ▸ E/ATP 355" in titles
    dialog.reference.setCurrentText("1ATP ▸ E/ATP 355")
    assert not dialog.inputs.is_row_visible(dialog.reference_column)
    assert dialog.problem() == ""
    mol = dialog.reference_mol()
    assert mol.GetNumAtoms() == 31 and mol.GetConformer().Is3D()


def test_superposes_onto_a_protein_s_ligand() -> None:
    structure = io.read(DATA / "1atp.cif.gz")
    residue = next(int(r) for r in molecules.ligand_residues(structure)
                   if str(structure.res_name[r]) == "ATP")  # fmt: skip
    crystal = molecules.to_mol(structure, residue, smiles=ATP).mol
    out, fit = superpose_one(Chem.MolFromSmiles(ATP), prepare_reference(crystal),
                             Settings(method=COLOR, conformers=30))  # fmt: skip
    assert fit.scores[COMBO] > 0.9  # ATP is very flexible: 1.07 measured with 30 conformers
    assert rdMolAlign.CalcRMS(Chem.RemoveHs(out), crystal) < 2.0  # in place, not refitted
