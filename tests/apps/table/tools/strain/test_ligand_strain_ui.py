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
"""Chemistry ▸ 3D ▸ Ligand Strain: the dialog and the columns it writes.

The strain itself is the engine's (``tests/chem/qm/``); these are the bridge — that the dialog
opens on the 3D column, that it says where xtb is set up instead of starting a job it cannot
finish, and that the numbers land in the columns asked for.
"""

from __future__ import annotations

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from tests.chem.qm.conftest import BANNER, fake_xtb
from tests.gui import gui

pytestmark = gui

#: what the stand-in below answers for every molecule (0.1 Eh between the two energies)
STRAIN_KCAL = 62.75


def _pose(smiles: str) -> bytes:
    from chemsuite.core.mols import mol_to_blob

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=9) == 0
    return mol_to_blob(mol)


@pytest.fixture
def chem(window):
    """Rows: two 3D poses and one with no 3D; a SMILES column and a Poses column."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.model.table.columns import StructureColumn

    smiles = ["CCO", "CCC", "CCCO"]
    table = Table()
    table.add_rows({"ID": ["one", "two", "flat"], "SMILES": smiles}, undoable=False)
    table.convert_column("SMILES", "structure")
    blobs = [_pose("CCO"), _pose("CCC"), b""]
    table.add_column("Poses", StructureColumn.from_parsed(blobs, smiles))
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


@pytest.fixture
def xtb(tmp_path, monkeypatch):
    """A stand-in xtb, installed as the one the tool runs."""
    from chemsuite.apps.table.tools.strain import dialog as tool

    program = fake_xtb(
        tmp_path,
        f"""
        held = "--input" in sys.argv
        if "--opt" in sys.argv:
            Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
            print({BANNER!r}.format(energy=-42.0 if held else -42.1))
        else:
            print({BANNER!r}.format(energy=-42.0))
        """,
    )
    monkeypatch.setattr(tool, "program", lambda _ctx, threads=1: program)
    return program


def test_the_dialog_opens_on_the_3d_column(chem, xtb) -> None:
    dialog = chem.open_tool("ligand_strain")
    assert dialog.structure.currentText() == "Poses"
    assert dialog.primary.text() == "Measure 3 Rows"
    assert dialog.chosen() == ["strain"]  # the geometry columns are off by default
    assert dialog.problem() == ""


def test_it_says_where_xtb_is_set_up_rather_than_starting_a_job(chem, monkeypatch) -> None:
    """A dialog that cannot run says so; it does not start a job that fails."""
    from chemsuite.apps.table.tools.strain import dialog as tool
    from chemsuite.chem.qm.errors import NotInstalled

    def absent(_ctx, threads=1):
        raise NotInstalled("xtb was not found.")

    monkeypatch.setattr(tool, "program", absent)
    dialog = chem.open_tool("ligand_strain")
    assert "Settings ▸ External" in dialog.status.text()
    assert not dialog.primary.isEnabled()
    assert dialog.run() is None


def test_a_run_needs_a_column_to_write(chem, xtb) -> None:
    dialog = chem.open_tool("ligand_strain")
    for box in dialog.outputs.values():
        box.setChecked(False)
    assert "at least one kind of column" in dialog.status.text()
    assert not dialog.primary.isEnabled()


def test_it_writes_the_strain_column(chem, xtb, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("ligand_strain")
    dialog.run()
    qtbot.waitUntil(lambda: "Ligand Strain" in table.column_names, timeout=60_000)
    one, two, flat = (int(oid) for oid in table.oids)
    assert table.cell("Ligand Strain", one) == f"{STRAIN_KCAL:.1f}"
    assert table.cell("Ligand Strain", two) == f"{STRAIN_KCAL:.1f}"
    assert table.cell("Ligand Strain", flat) == ""  # no 3D: left blank
    assert "Strain Moved" not in table.column_names


def test_the_geometry_columns_are_written_when_asked_for(chem, xtb, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("ligand_strain")
    dialog.outputs["geometry"].setChecked(True)
    dialog.run()
    qtbot.waitUntil(lambda: "Strain Settled" in table.column_names, timeout=60_000)
    assert "Strain Moved" in table.column_names
    one = int(table.oids[0])
    assert table.cell("Strain Moved", one) != ""


def test_running_again_numbers_the_column_rather_than_overwriting(chem, xtb, qtbot) -> None:
    table = chem.workspace.table
    chem.open_tool("ligand_strain").run()
    qtbot.waitUntil(lambda: "Ligand Strain" in table.column_names, timeout=60_000)
    chem.open_tool("ligand_strain").run()
    qtbot.waitUntil(lambda: "Ligand Strain (2)" in table.column_names, timeout=60_000)
    one = int(table.oids[0])
    assert table.cell("Ligand Strain", one) == table.cell("Ligand Strain (2)", one)


def test_a_column_with_no_3d_writes_nothing(chem, xtb) -> None:
    """Nothing to measure is said, not written: an all-blank column helps nobody."""
    from chemsuite.apps.table.tools.strain.dialog import finish
    from chemsuite.chem.qm.batch import strain_cells

    table = chem.workspace.table
    dialog = chem.open_tool("ligand_strain")
    oids = table.oids.copy()
    results = strain_cells(dialog.ctx.structure_inputs("SMILES", oids), xtb, workers=1)
    said: list[str] = []
    dialog.ctx.show_message = said.append
    before = list(table.column_names)
    assert finish(dialog.ctx, oids, results, dialog.chosen()) == {}
    assert table.column_names == before
    assert "No row's strain could be measured" in said[0]
    assert "had no 3D structure" in said[0]


def test_the_message_counts_what_the_column_does_not_show(chem, xtb) -> None:
    """Rows without 3D, rows xtb could not do, and hydrogens chemsuite placed are all said."""
    from chemsuite.apps.table.tools.strain.dialog import summary
    from chemsuite.chem.qm.batch import StrainResults

    results = StrainResults(kcal=[12.0], moved=[0.2], settled=[0.1])
    results.not_3d, results.hydrogens_added = 2, 1
    results.refused.append((3, "it has 1 unpaired electron"))
    said = summary(results)
    assert "Measured the strain of 1 row" in said
    assert "worst 12.0 kcal/mol" in said
    assert "2 rows had no 3D structure" in said
    assert "1 row xtb could not do" in said
    assert "hydrogens added to 1 row" in said
