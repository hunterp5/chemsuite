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

"""Chemistry ▸ Similarity ▸ Pharmacophore ▸ 3D Screen… (H9)."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from tests.gui import gui

pytestmark = gui

LIGAND = "CC(=O)Nc1ccc(O)cc1"
SMILES = [LIGAND, "CCO", "c1ccccc1", ""]


@pytest.fixture(autouse=True)
def fresh_settings(monkeypatch):
    from chemsuite.apps.table.tools.similarity import pharm3d

    monkeypatch.setattr(pharm3d, "_last", {})


@pytest.fixture
def chem(window):
    """A table whose first row is the molecule the test hypothesis was made of, in 3D."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.core.mols import mol_to_blob

    blobs = [mol_to_blob(embedded(LIGAND))] + [b"" for _ in SMILES[1:]]
    structures = StructureColumn.from_parsed(blobs, list(SMILES))
    table = Table()
    table.add_rows(
        {"ID": [f"C{i}" for i in range(len(SMILES))], "SMILES": structures}, undoable=False
    )
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def embedded(smiles: str) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert len(AllChem.EmbedMultipleConfs(mol, numConfs=1, randomSeed=0xF00D))
    return mol


@pytest.fixture
def ph4(tmp_path):
    """The first row's own pharmacophore, written out as a .ph4, asking for four of its
    features so a conformer other than the one it was made of can still meet it."""
    from dataclasses import replace

    from chemsuite.chem.pharmacophore import formats, perceive

    hypothesis = replace(perceive.hypothesis(embedded(LIGAND), name="Test"), required=4)
    path = tmp_path / "test.ph4"
    formats.write(path, hypothesis)
    return path


def _cells(table, name):
    return [table.cell(name, int(o)) for o in table.oids]


def _run(dialog, qtbot) -> None:
    assert dialog.problem() == "", dialog.problem()
    dialog.accept()
    qtbot.waitUntil(lambda: not dialog.job.running, timeout=60_000)


def test_it_will_not_run_without_a_pharmacophore(chem) -> None:
    """The only text the dialog shows is what blocks it."""
    dialog = chem.open_tool("similarity_pharm3d")
    assert "pharmacophore" in dialog.problem().lower()
    assert dialog.primary.text() == "Screen 4 Rows"


def test_the_viewer_side_says_so_when_the_viewer_has_none(chem) -> None:
    dialog = chem.open_tool("similarity_pharm3d")
    dialog.where.set_value("viewer")
    assert "Protein Viewer has no pharmacophore" in dialog.problem()
    assert not dialog.source.is_row_visible(dialog.file_field)


def test_a_file_that_is_not_a_pharmacophore_is_refused(chem, tmp_path) -> None:
    dialog = chem.open_tool("similarity_pharm3d")
    dialog.where.set_value("file")
    dialog.path.setText(str(tmp_path / "nothing.ph4"))
    assert dialog.problem() == "The file was not found."
    other = tmp_path / "notes.txt"
    other.write_text("not a pharmacophore\n")
    dialog.path.setText(str(other))
    assert "neither a .ph4 nor a .pml" in dialog.problem()


def test_screening_by_a_file_writes_the_columns(chem, qtbot, ph4) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("similarity_pharm3d")
    dialog.where.set_value("file")
    dialog.path.setText(str(ph4))
    assert dialog.problem() == ""
    dialog.select.setChecked(True)
    dialog.threshold.setValue(0.5)
    dialog.conformers.setValue(5)
    _run(dialog, qtbot)
    fit = _cells(table, "Pharmacophore Fit")
    assert fit[0] and fit[0] != ""  # the molecule it was made of matched
    assert fit[-1] == ""  # the blank row did not
    assert _cells(table, "Features Matched")[0]
    assert "Pharmacophore RMSD (Å)" in table.column_names
    assert len(chem.workspace.selection.as_array()) >= 1


def test_the_poses_and_the_hypothesis_are_one_undo_step(chem, qtbot, ph4) -> None:
    """A pose names the pharmacophore it was fitted to, which the document keeps as an asset; one
    Undo takes the whole screen back."""
    from chemsuite.apps.table.similarity.pharm3d import PHARMACOPHORE_KIND
    from chemsuite.apps.table.superpose.model import reference_id_of
    from chemsuite.core.mols import mol_from_blob

    table = chem.workspace.table
    before = list(table.column_names)
    dialog = chem.open_tool("similarity_pharm3d")
    dialog.where.set_value("file")
    dialog.path.setText(str(ph4))
    dialog.poses.setChecked(True)
    dialog.conformers.setValue(5)
    _run(dialog, qtbot)

    kept = [a for a in table.assets.values() if a.kind == PHARMACOPHORE_KIND]
    assert len(kept) == 1
    poses = _cells(table, dialog.pose_column.name())
    blob = table.column(dialog.pose_column.name()).worker_inputs(table.slots_of(table.oids))[0]
    assert reference_id_of(mol_from_blob(blob)) == kept[0].id
    assert poses[-1] == ""

    assert table.history.undo_label == dialog.label
    table.undo()
    assert list(table.column_names) == before
    assert not [a for a in table.assets.values() if a.kind == PHARMACOPHORE_KIND]


# -- screening a library file (H10) --------------------------------------------------------------


@pytest.fixture
def catalog(tmp_path):
    """A small vendor-style file: the molecule the hypothesis is made of, and others."""
    path = tmp_path / "catalog.sdf"
    writer = Chem.SDWriter(str(path))
    for name, smiles in (
        ("hit", LIGAND),
        ("near", "CC(=O)Nc1ccccc1"),
        ("water", "O"),
        ("hexane", "CCCCCC"),
    ):
        mol = embedded(smiles)
        mol.SetProp("_Name", name)
        writer.write(mol)
    writer.close()
    return path


def _library(chem, ph4, catalog):
    dialog = chem.open_tool("similarity_pharm3d")
    dialog.where.set_value("file")
    dialog.path.setText(str(ph4))
    dialog.screen.set_value("library")
    dialog.library.setText(str(catalog))
    dialog.conformers.setValue(5)
    return dialog


def test_the_file_rows_show_only_when_a_file_is_screened(chem, ph4) -> None:
    dialog = chem.open_tool("similarity_pharm3d")
    dialog.where.set_value("file")
    dialog.path.setText(str(ph4))
    assert dialog.inputs.is_row_visible(dialog.rows)
    assert not dialog.inputs.is_row_visible(dialog.library_field)
    assert not dialog.output.is_row_visible(dialog.top)
    dialog.screen.set_value("library")
    assert not dialog.inputs.is_row_visible(dialog.rows)
    assert dialog.inputs.is_row_visible(dialog.library_field)
    assert dialog.output.is_row_visible(dialog.top)
    assert not dialog.output.is_row_visible(dialog.sort)  # a file's hits come best first


def test_a_library_that_is_not_there_blocks_the_run(chem, ph4, tmp_path) -> None:
    dialog = chem.open_tool("similarity_pharm3d")
    dialog.where.set_value("file")
    dialog.path.setText(str(ph4))
    dialog.screen.set_value("library")
    assert dialog.problem() == "Choose a library file to screen."
    dialog.library.setText(str(tmp_path / "nothing.sdf"))
    assert dialog.problem() == "That library file was not found."


def test_screening_a_library_opens_the_hits_as_a_document(chem, qtbot, ph4, catalog) -> None:
    opened: list = []
    dialog = _library(chem, ph4, catalog)
    assert dialog.problem() == ""
    assert dialog.primary.text() == "Screen catalog.sdf"
    dialog.ctx.open_table = lambda table, title: opened.append((table, title))
    dialog.accept()
    qtbot.waitUntil(lambda: not dialog.job.running, timeout=60_000)
    assert opened, "the hits opened as their own document"
    table, title = opened[0]
    assert "hit" in title and "catalog.sdf" in title
    assert "Pharmacophore Fit" in table.column_names
    assert len(table) >= 1
