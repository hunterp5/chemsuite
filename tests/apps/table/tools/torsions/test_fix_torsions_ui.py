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
"""Chemistry ▸ 3D ▸ Fix Bad Torsions: the dialog and what it writes."""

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


def _mol(table, column: str, oid: int):
    return table.column(column).mol(table.slots_of([oid])[0])


def _reds(table, column: str, oid: int) -> int:
    from chemsuite.chem.torsions.library import shipped
    from chemsuite.chem.torsions.score import RED, score

    mol = _mol(table, column, oid)
    return sum(
        s.grade == RED
        for conformer in mol.GetConformers()
        for s in score(mol, shipped(), conformer.GetId())
    )


@pytest.fixture
def chem(window):
    """Rows: butane anti (nothing red), butane eclipsed then anti (one red), and one with no
    3D structure."""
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
    dialog = chem.open_tool("fix_torsions")
    assert dialog.structure.currentText() == "Poses"
    assert dialog.primary.text() == "Fix 3 Rows"
    assert dialog.destination.name() == "Poses Fixed"
    assert dialog.turned.isChecked()


def test_it_writes_the_fixed_structures_and_the_count(chem, qtbot) -> None:
    table = chem.workspace.table
    anti, eclipsed, flat = (int(oid) for oid in table.oids)
    assert _reds(table, "Poses", eclipsed) == 1
    dialog = chem.open_tool("fix_torsions")
    said: list[str] = []
    dialog.ctx.show_message = said.append
    dialog.run()
    qtbot.waitUntil(lambda: "Poses Fixed" in table.column_names, timeout=60_000)

    assert _reds(table, "Poses Fixed", eclipsed) == 0
    assert _reds(table, "Poses", eclipsed) == 1  # the column it came from is untouched
    assert table.cell("Bonds Fixed", eclipsed) == "1"
    assert table.cell("Bonds Fixed", anti) == "0"  # nothing red: written back as it was
    fixed, given = _mol(table, "Poses Fixed", anti), _mol(table, "Poses", anti)
    assert fixed.GetConformer().GetPositions() == pytest.approx(given.GetConformer().GetPositions())
    assert table.cell("Bonds Fixed", flat) == ""  # no 3D: left blank
    assert _mol(table, "Poses Fixed", flat) is None
    assert "Turned 1 bond in 1 row" in said[0]


def test_it_can_write_back_into_the_column_it_read(chem, qtbot) -> None:
    table = chem.workspace.table
    eclipsed = int(table.oids[1])
    dialog = chem.open_tool("fix_torsions")
    dialog.destination.set_in_place(True)
    dialog.turned.setChecked(False)
    assert dialog.destination.target("Poses") == "Poses"
    dialog.run()
    qtbot.waitUntil(lambda: _reds(table, "Poses", eclipsed) == 0, timeout=60_000)
    assert "Bonds Fixed" not in table.column_names
    assert "Poses Fixed" not in table.column_names


def test_a_column_without_3d_writes_nothing(chem) -> None:
    from chemsuite.apps.table.tools.torsions.fix_dialog import finish
    from chemsuite.chem.torsions.batch import fix_cells

    table = chem.workspace.table
    dialog = chem.open_tool("fix_torsions")
    oids = table.oids.copy()
    results = fix_cells(dialog.ctx.structure_inputs("SMILES", oids))
    said: list[str] = []
    dialog.ctx.show_message = said.append
    before = list(table.column_names)
    assert finish(dialog.ctx, oids, results, "Fixed", False, True) == {}
    assert table.column_names == before
    assert "No row had a 3D structure" in said[0]


def test_a_run_needs_rows(chem) -> None:
    dialog = chem.open_tool("fix_torsions")
    table = chem.workspace.table
    table.remove_rows(table.oids)
    dialog.refresh()
    assert "no rows to fix" in dialog.status.text()
    assert not dialog.primary.isEnabled()
