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
"""Chemistry ▸ 3D ▸ Torsion Strain: the dialog and the columns it writes."""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from tests.gui import gui

pytestmark = gui


def _butane(*angles: float) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCCC"))
    AllChem.EmbedMultipleConfs(mol, len(angles), randomSeed=2)
    for conf, angle in zip(mol.GetConformers(), angles, strict=True):
        rdMolTransforms.SetDihedralDeg(conf, 0, 1, 2, 3, angle)
    return mol


@pytest.fixture
def chem(window):
    """Rows: butane anti, butane eclipsed then anti, and one with no 3D; SMILES and a 3D column."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.core.mols import mol_to_blob

    smiles = ["CCCC", "CCCC", "CCO"]
    table = Table()
    table.add_rows({"ID": ["anti", "eclipsed", "flat"], "SMILES": smiles}, undoable=False)
    table.convert_column("SMILES", "structure")
    blobs = [mol_to_blob(_butane(180.0)), mol_to_blob(_butane(0.0, 180.0)), b""]
    table.add_column("Poses", StructureColumn.from_parsed(blobs, smiles))
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def test_the_dialog_opens_on_the_3d_column(chem) -> None:
    dialog = chem.open_tool("torsion_strain")
    assert dialog.structure.currentText() == "Poses"
    assert dialog.primary.text() == "Grade 3 Rows"
    assert dialog.chosen() == ["strain", "counts", "worst"]
    assert not dialog.outputs["conformer"].isEnabled()  # only with the least-strained


def test_a_run_needs_a_column_to_write(chem) -> None:
    dialog = chem.open_tool("torsion_strain")
    for box in dialog.outputs.values():
        box.setChecked(False)
    assert "at least one kind of column" in dialog.status.text()
    assert not dialog.primary.isEnabled()


def test_a_column_without_3d_writes_nothing(chem) -> None:
    from chemsuite.apps.table.tools.torsions.dialog import finish
    from chemsuite.chem.torsions.batch import grade_cells

    table = chem.workspace.table
    dialog = chem.open_tool("torsion_strain")
    oids = table.oids.copy()
    results = grade_cells(dialog.ctx.structure_inputs("SMILES", oids))
    said: list[str] = []
    dialog.ctx.show_message = said.append
    before = list(table.column_names)
    assert finish(dialog.ctx, oids, results, dialog.chosen()) == {}
    assert table.column_names == before
    assert "No row had a 3D structure" in said[0]


@pytest.mark.parametrize(("mode", "red", "conformer"), [(0, "1", None), (1, "0", "2")])
def test_it_writes_the_columns(chem, qtbot, mode: int, red: str, conformer) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("torsion_strain")
    dialog.mode.setCurrentIndex(mode)
    dialog.outputs["conformer"].setChecked(True)
    dialog.run()
    qtbot.waitUntil(lambda: "Torsion Strain" in table.column_names, timeout=60_000)
    anti, eclipsed, flat = (int(oid) for oid in table.oids)
    assert table.cell("Red Bonds", anti) == "0"
    assert table.cell("Red Bonds", eclipsed) == red
    assert table.cell("Worst Bond", anti) == ""
    assert table.cell("Torsion Strain", flat) == ""  # no 3D: left blank
    assert ("Least-Strained Conformer" in table.column_names) == (conformer is not None)
    if conformer is not None:
        assert table.cell("Least-Strained Conformer", eclipsed) == conformer
    else:
        assert table.cell("Worst Bond", eclipsed).endswith(" 0°")
