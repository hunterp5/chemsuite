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

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from tests.gui import gui, viewer_context

pytestmark = gui

DATA = Path(__file__).resolve().parents[4] / "data" / "protein"
SMILES = ["Cc1ccc(cc1)S(=O)(=O)Nc1ncccn1", "Cc1ccc(cc1)S(=O)(=O)Nc1ccccn1", "CCO"]


@pytest.fixture(autouse=True)
def _fresh_dialog_memory(monkeypatch):
    """Each test starts from the dialog's defaults, not the last test's choices."""
    from chemsuite.apps.table.tools.superpose import dialog

    monkeypatch.setattr(dialog, "_last", None)


def molblock(smiles: str, count: int = 1, seed: int = 7) -> str:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMultipleConfs(mol, count, randomSeed=seed)
    return Chem.MolToMolBlock(mol)


def _install(window, three_d: bool = True):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    cells = {"ID": ["A", "B", "C"], "SMILES": SMILES}
    if three_d:
        cells["Mol 3D"] = [molblock(s) for s in SMILES]
    table.add_rows(cells, undoable=False)
    table.convert_column("SMILES", "structure")
    if three_d:
        table.convert_column("Mol 3D", "structure")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def _ctx(window):
    from chemsuite.apps.table.document.tools import ToolContext

    return ToolContext(window)


def test_superposes_onto_the_current_row_in_one_undo_step(window, qtbot) -> None:
    from chemsuite.apps.table.superpose.model import SHAPE, reference_id_of

    chem = _install(window)
    table = chem.workspace.table
    _ctx(chem).set_current_oid(int(table.oids[0]))
    dialog = chem.open_tool("superpose")
    assert dialog.structure.currentText() == "Mol 3D"  # the 3D column, not the 2D one
    assert dialog.reference.currentText() == "Current row"
    dialog.method.setCurrentIndex(dialog.method.findData(SHAPE))
    assert dialog.problem() == ""
    dialog.accept()
    qtbot.waitUntil(lambda: "Mol 3D superposed" in table, timeout=30_000)
    assert table.history.undo_label == "Superpose"
    scores = [table.cell("Shape Tanimoto", o) for o in table.oids]
    assert float(scores[0]) > 0.99 and all(scores)
    assert table.cell("Best Conformer", table.oids[0]) == "1"
    assert "Pose ΔE (kcal/mol)" not in table  # molfile conformers carry no energies
    mol = table.column("Mol 3D superposed").mol(0)
    asset = table.assets[reference_id_of(mol)]
    assert asset.kind == "superpose-reference" and asset.name == "Row 1 (Mol 3D)"
    table.undo()
    assert "Mol 3D superposed" not in table and "Shape Tanimoto" not in table
    assert not table.assets


def test_2d_rows_get_the_pose_s_energy_above_its_lowest_conformer(window, qtbot) -> None:
    from chemsuite.apps.table.superpose.model import SHAPE
    from chemsuite.chem.conformers import energies

    chem = _install(window)
    table = chem.workspace.table
    _ctx(chem).set_current_oid(int(table.oids[0]))
    dialog = chem.open_tool("superpose")
    dialog.structure.setCurrentText("SMILES")  # 2D: conformers are made, with energies
    dialog.reference_column.setCurrentText("Mol 3D")
    dialog.method.setCurrentIndex(dialog.method.findData(SHAPE))
    assert dialog.problem() == ""
    dialog.accept()
    qtbot.waitUntil(lambda: "SMILES superposed" in table, timeout=60_000)
    column = table.column("SMILES superposed")
    for slot, oid in enumerate(table.oids):
        stored = energies.delta_of(column.mol(slot))
        assert stored >= 0
        assert float(table.cell("Pose ΔE (kcal/mol)", oid)) == pytest.approx(stored, abs=0.01)


def test_the_reference_survives_save_rename_and_reopen(window, qtbot, tmp_path) -> None:
    from chemsuite.apps.table.model.csd import load_document, save_document
    from chemsuite.apps.table.superpose.model import reference_id_of

    chem = _install(window)
    table = chem.workspace.table
    _ctx(chem).set_current_oid(int(table.oids[1]))
    chem.open_tool("superpose").accept()
    qtbot.waitUntil(lambda: "Mol 3D superposed" in table, timeout=30_000)
    table.rename_column("Mol 3D superposed", "Aligned")
    table.duplicate_column("Aligned", "Copy")
    save_document(table, tmp_path / "doc.chemsuite")
    reopened, _extras = load_document(tmp_path / "doc.chemsuite")
    for name in ("Aligned", "Copy"):
        found = reference_id_of(reopened.column(name).mol(0))
        assert reopened.assets[found].kind == "superpose-reference"


def test_problems_block_running(window) -> None:
    from chemsuite.apps.table.superpose.model import CORE, SHAPE

    chem = _install(window)
    table = chem.workspace.table
    dialog = chem.open_tool("superpose")
    if _ctx(chem).current_oid() is None:
        assert "current row" in dialog.problem()
    _ctx(chem).set_current_oid(int(table.oids[0]))
    dialog.reference_column.setCurrentText("SMILES")
    assert dialog.problem() == "The reference row has no 3D structure in “SMILES”."
    dialog.reference_column.setCurrentText("Mol 3D")
    dialog.method.setCurrentIndex(dialog.method.findData(CORE))
    assert "core" in dialog.problem()
    dialog.core.setText("C1CCCCC1Br")
    assert dialog.problem() == "The core is not in the reference."
    dialog.core.setText("c1ccccc1")
    assert dialog.problem() == ""
    dialog.method.setCurrentIndex(dialog.method.findData(SHAPE))
    assert dialog.problem() == ""  # the anchor is optional
    dialog.anchor.setText("C1CCCCC1Br")
    assert dialog.problem() == "The “Align on” substructure is not in the reference."
    dialog.anchor.setText("CC")
    assert dialog.problem() == "“Align on” needs at least 3 atoms."
    dialog.anchor.setText("c1ccccc1")
    assert dialog.problem() == "" and dialog.settings().anchored


def test_offers_the_ligands_of_the_document_s_proteins(window) -> None:
    from chemsuite.apps.viewer.structure import io
    from chemsuite.core.assets import Asset, PutAsset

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


def test_each_row_s_conformers_onto_its_first(window, qtbot) -> None:
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.core.mols import mol_to_blob

    mol = Chem.MolFromMolBlock(molblock("CCCCCC(=O)NCCc1ccccc1"), removeHs=False)
    AllChem.EmbedMultipleConfs(mol, 4, randomSeed=5)
    table = Table()
    column = StructureColumn.from_parsed([mol_to_blob(mol)], ["CCCCCC(=O)NCCc1ccccc1"])
    table.add_rows({"Mol": column}, undoable=False)
    window._install(Workspace(table))
    dialog = window.open_tool("superpose")
    dialog.mode.setCurrentIndex(dialog.mode.findData("conformers"))
    section = dialog.method_section
    assert not section.is_row_visible(dialog.method)
    assert section.is_row_visible(dialog.anchor_row)  # "Align on" serves conformers too
    assert not dialog.output.is_row_visible(dialog.keep)
    dialog.anchor.setText("CC")
    assert dialog.problem() == "“Align on” needs at least 3 atoms."
    dialog.anchor.setText("")
    assert dialog.problem() == ""
    dialog.accept()
    qtbot.waitUntil(lambda: "Mol superposed" in table, timeout=30_000)
    assert float(table.cell("Max Conformer RMSD (Å)", table.oids[0])) >= 0


def _ensembles(window):
    """Rows A and B (sulfonamides) and C (ethanol), each with three stored conformers."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.core.mols import mol_to_blob

    mols = []
    for smiles in SMILES:
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        AllChem.EmbedMultipleConfs(mol, 3, randomSeed=11)
        mols.append(mol)
    table = Table()
    column = StructureColumn.from_parsed([mol_to_blob(m) for m in mols], SMILES)
    table.add_rows({"ID": ["A", "B", "C"], "Confs": column}, undoable=False)
    table.history.mark_clean()
    window._install(Workspace(table))
    return window, mols


def test_writing_to_source_moves_every_conformer_where_it_is(window, qtbot) -> None:
    import numpy as np

    from chemsuite.apps.table.superpose.model import CORE, reference_id_of

    chem, mols = _ensembles(window)
    table = chem.workspace.table
    _ctx(chem).set_current_oid(int(table.oids[0]))
    dialog = chem.open_tool("superpose")
    dialog.reference_column.setCurrentText("Confs")
    dialog.method.setCurrentIndex(dialog.method.findData(CORE))
    dialog.core.setText("c1ccccc1")
    dialog.destination.set_in_place(True)
    assert not dialog.output.is_row_visible(dialog.destination.name_field)
    assert not dialog.output.is_row_visible(dialog.keep)  # Source keeps every conformer
    assert dialog.settings().keeps_all
    assert dialog.problem() == ""
    dialog.accept()
    qtbot.waitUntil(lambda: "Core RMSD (Å)" in table, timeout=30_000)
    assert _ctx(chem).structure_columns() == ["Confs"]  # no new column
    column = table.column("Confs")
    moved = column.mol(1)
    assert moved.GetNumConformers() == 3 and reference_id_of(moved)
    assert not np.allclose(moved.GetConformer().GetPositions(),
                           mols[1].GetConformer().GetPositions())  # fmt: skip
    ethanol = column.mol(2)  # no benzene ring: not superposed, so left as it was
    assert reference_id_of(ethanol) is None and ethanol.GetNumConformers() == 3
    assert table.cell("Core RMSD (Å)", table.oids[2]) in ("", None)
    table.undo()
    assert reference_id_of(table.column("Confs").mol(1)) is None


def test_a_named_column_keeps_all_conformers(window, qtbot) -> None:
    from chemsuite.apps.table.superpose.model import SHAPE

    chem, _mols = _ensembles(window)
    table = chem.workspace.table
    _ctx(chem).set_current_oid(int(table.oids[0]))
    dialog = chem.open_tool("superpose")
    assert dialog.destination.name_field.placeholderText() == "Confs superposed"
    dialog.reference_column.setCurrentText("Confs")
    dialog.method.setCurrentIndex(dialog.method.findData(SHAPE))
    dialog.destination.set_name("Overlay")
    dialog.keep.set_value("all")
    dialog.accept()
    qtbot.waitUntil(lambda: "Overlay" in table, timeout=30_000)
    for slot in range(3):
        assert table.column("Overlay").mol(slot).GetNumConformers() == 3
    assert table.column("Confs").mol(0).GetNumConformers() == 3


def test_conformers_align_on_a_substructure_in_place(window, qtbot) -> None:
    chem, mols = _ensembles(window)
    table = chem.workspace.table
    dialog = chem.open_tool("superpose")
    dialog.mode.setCurrentIndex(dialog.mode.findData("conformers"))
    dialog.anchor.setText("c1ncccn1")
    dialog.destination.set_in_place(True)
    assert dialog.problem() == ""
    dialog.accept()
    qtbot.waitUntil(lambda: "Max Conformer RMSD (Å)" in table, timeout=30_000)
    assert _ctx(chem).structure_columns() == ["Confs"]
    for oid in table.oids[:2]:  # over the heavy atoms, whether fitted on the ring or not
        assert float(table.cell("Max Conformer RMSD (Å)", oid)) > 0.1


def test_writing_to_source_with_no_row_superposed_leaves_it_alone(window, qtbot) -> None:
    from chemsuite.apps.table.superpose.model import SHAPE

    chem = _install(window)
    table = chem.workspace.table
    _ctx(chem).set_current_oid(int(table.oids[0]))
    dialog = chem.open_tool("superpose")
    dialog.structure.setCurrentText("SMILES")  # 2D only: nothing to move in place
    dialog.reference_column.setCurrentText("Mol 3D")
    dialog.method.setCurrentIndex(dialog.method.findData(SHAPE))
    dialog.destination.set_in_place(True)
    before = [table.cell("SMILES", o) for o in table.oids]
    dialog.accept()
    qtbot.waitUntil(lambda: "Shape Tanimoto" in table, timeout=30_000)
    assert [table.cell("SMILES", o) for o in table.oids] == before
    assert not table.column("SMILES").mol(0).GetNumConformers() or not (
        table.column("SMILES").mol(0).GetConformer().Is3D()
    )


def test_with_the_viewer_closed_its_ligands_are_offered_by_opening_it(
    window, monkeypatch, tmp_path
) -> None:
    from chemsuite.apps.table.document.tools import ToolContext
    from chemsuite.apps.table.tools.protein.table_host import linked_session
    from chemsuite.apps.table.tools.superpose.dialog import SuperposeDialog

    ctx = ToolContext(window)
    dialog = SuperposeDialog(ctx)
    assert dialog.reference.count() == 1  # no session: no viewer to open
    dialog.close()
    session = linked_session(ctx)
    session._link = str(tmp_path / "kinase.cspx")
    shown = []
    monkeypatch.setattr(session, "show", lambda: shown.append(True))
    dialog = SuperposeDialog(ctx)
    assert dialog.reference.itemText(1) == "Open Protein Viewer"
    dialog.reference.setCurrentIndex(1)
    dialog.reference.activated.emit(1)
    assert shown == [True] and dialog.reference.currentIndex() == 0
    dialog.close()
