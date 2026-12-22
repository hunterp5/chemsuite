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

"""The table as the viewer's bridge gives it: plain values, read from the open document."""

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.app.widgets.dialogs import ToolDialog
from chemsuite.tools.macromolecule.bridge import MoveLinked, RowCounts
from chemsuite.tools.macromolecule.columns import (
    FRAME_COLUMN,
    LIGAND_COLUMN,
    LIGAND_ID_COLUMN,
    PROTEIN_COLUMN,
    RUN_COLUMN,
    mol_of,
)
from chemsuite.tools.macromolecule.row_scope import LinkedRowsChoice
from tests.gui import viewer_context


def _block(smiles: str) -> str:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    return Chem.MolToMolBlock(mol)


def _linked(window):
    """A document with three ligand rows, two of protein P and one of Q."""
    bridge = viewer_context(window).bridge
    bridge.add_rows(
        {
            "Name": ["one", "two", ""],
            PROTEIN_COLUMN: ["P", "P", "Q"],
            LIGAND_ID_COLUMN: ["A/LIG 1", "A/LIG 2", "A/LIG 1"],
            LIGAND_COLUMN: [_block("CCO"), "CCN", _block("CCC")],
            RUN_COLUMN: ["", "run", ""],
            FRAME_COLUMN: ["", "3", ""],
        },
        "Add",
        structures=(LIGAND_COLUMN,),
    )
    table = window.workspace.table
    return bridge, table, [int(o) for o in table.oids[-3:]]


def test_a_table_without_links_says_so(window) -> None:
    bridge = viewer_context(window).bridge
    bridge.add_rows({"Name": ["one"]}, "Add")
    (oid,) = window.workspace.table.oids[-1:]
    assert not bridge.has_links() and bridge.linked_proteins() == set()
    assert bridge.linked_count(["P"]) == 0 and not bridge.has_ligand("P", "A/LIG 1")
    assert bridge.chosen({"P"}) == [] and bridge.naming("P", ["A/LIG 1"]) == 0
    row = bridge.row(int(oid))
    assert row is not None and row.protein is None and row.ligand is None
    assert bridge.row(10**9) is None


def test_a_row_is_read_as_plain_values(window) -> None:
    bridge, _table, (one, two, _three) = _linked(window)
    row = bridge.row(two)
    assert (row.protein, row.label, row.run, row.frame) == ("P", "A/LIG 2", "run", 2)
    assert Chem.MolToSmiles(mol_of(row.ligand)) == "CCN" and row.smiles == "CCN"
    assert bridge.row(one).frame is None
    assert bridge.linked_count(["P"]) == 2 and bridge.linked_count(["P", "Q"]) == 3
    assert bridge.has_ligand("Q", "A/LIG 1") and not bridge.has_ligand("Q", "A/LIG 2")


def test_the_selected_rows_are_the_chosen_ones(window) -> None:
    bridge, _table, (one, two, three) = _linked(window)
    assert [row.id for row in bridge.chosen({"P"})] == [one, two]
    window.workspace.selection.set([two, three], "test")
    assert [row.id for row in bridge.chosen({"P"})] == [two]


def test_a_ligand_to_dock_is_called_by_its_name_or_its_row(window) -> None:
    bridge, _table, oids = _linked(window)
    names = [name for name, _cell in bridge.ligands(LIGAND_COLUMN, np.array(oids))]
    assert names == ["one", "two", str(oids[2])]


def test_moving_proteins_moves_each_ones_3d_ligands_in_one_step(window) -> None:
    ctx = viewer_context(window)
    bridge, table, oids = _linked(window)
    from chemsuite.core.assets import Asset, PutAsset

    def places():
        mols = [mol_of(bridge.row(oid).ligand) for oid in oids]
        return [m.GetConformer().GetPositions() if m.GetNumConformers() else None for m in mols]

    up, along = np.eye(4), np.eye(4)
    up[2, 3], along[0, 3] = 5.0, 2.0
    was = places()
    ctx.edit("Move", [PutAsset("x", None, Asset("x", "note", "x", b""))],
             rows=MoveLinked((("P", up), ("Q", along))))  # fmt: skip
    assert "x" in ctx.store.assets
    now = places()
    assert np.allclose(now[0] - was[0], [0, 0, 5], atol=1e-3)
    assert now[1] is None  # a flat ligand has no pose to move
    assert np.allclose(now[2] - was[2], [2, 0, 0], atol=1e-3)
    assert ctx.store.undo() == "Move" and np.allclose(places()[0], now[0])
    assert table.undo() == "Move"
    assert np.allclose(places()[0], was[0], atol=1e-3)


def test_a_dialogs_row_choice_follows_the_table_until_it_closes(window, qtbot) -> None:
    bridge, _table, (one, two, _three) = _linked(window)
    total = bridge.counts().all
    dialog = ToolDialog(window, "Rows")
    qtbot.addWidget(dialog)
    choice = dialog.section("Input").row("Rows", LinkedRowsChoice(bridge))
    assert choice.value() == "all" and choice.count() == total == len(choice.oids())
    heard = []
    choice.changed.connect(heard.append)
    choice.set_value("selected")
    assert choice.problem()  # nothing is selected yet
    window.workspace.selection.set([one, two], "test")
    assert bridge.counts() == RowCounts(total, total, 2) and not choice.problem()
    assert choice.count() == 2 and choice.oids().tolist() == [one, two] and heard
    dialog.reject()
    heard.clear()
    window.workspace.selection.set([one], "test")
    assert not heard


def test_a_protein_named_by_a_number_keeps_its_rows(window) -> None:
    """A column of such names holds numbers, whose text is the name and whose value is not."""
    ctx = viewer_context(window)
    ctx.bridge.add_rows({PROTEIN_COLUMN: ["1234"], LIGAND_ID_COLUMN: ["7"]}, "Add")
    assert ctx.bridge.linked_proteins() == {"1234"} and ctx.bridge.linked_count(["1234"]) == 1
    assert ctx.bridge.has_ligand("1234", "7")
    assert [row.protein for row in ctx.bridge.chosen({"1234"})] == ["1234"]
