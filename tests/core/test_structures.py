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

import numpy as np
import pytest
from rdkit import Chem

from chemsuite.apps.table.model.table import TEXT, Table
from chemsuite.apps.table.model.table import events as ev
from chemsuite.apps.table.model.table.columns import (
    STRUCTURE,
    NumberColumn,
    StructureColumn,
    TextColumn,
    concat_columns,
    contents_hash,
    flat_inputs,
)
from chemsuite.core.mols import mol_from_text, parse_structure, parse_structures

from .conftest import DRUGS, molblock


def test_text_parsing_accepts_smiles_inchi_and_molfile() -> None:
    assert mol_from_text("c1ccccc1").GetNumAtoms() == 6
    inchi = Chem.MolToInchi(Chem.MolFromSmiles("CCO"))
    assert Chem.MolToSmiles(mol_from_text(inchi)) == "CCO"
    assert mol_from_text(molblock("CCO")).GetNumAtoms() == 3
    assert mol_from_text("C1CC") is None
    assert mol_from_text("not a molecule") is None
    assert mol_from_text("") is None


def test_molfile_with_empty_title_line_parses() -> None:
    block = molblock("CCO", title="")
    assert block.startswith("\n")
    assert mol_from_text(block) is not None


def test_parse_structure_keeps_typed_smiles_and_flags_invalid() -> None:
    blob, text = parse_structure(" CCO ")
    assert blob and text == "CCO"
    blob, text = parse_structure(molblock("OCC"))
    assert blob and text == "CCO"  # molfiles display as canonical SMILES
    assert parse_structure("C1CC") == (b"", "C1CC")
    assert parse_structures(["CCO", "", "xx"])[1:] == [b"", b""]


def test_blob_keeps_coordinates_and_stereo_but_not_properties() -> None:
    mol = Chem.MolFromMolBlock(molblock(DRUGS["alanine"]))
    mol.SetProp("pIC50", "7")
    column = StructureColumn.from_parsed([parse_structure(Chem.MolToMolBlock(mol))[0]], ["x"])
    back = column.mol(0)
    assert back.GetNumConformers() == 1
    assert Chem.MolToSmiles(back) == "C[C@H](N)C(=O)O"
    assert not back.HasProp("pIC50")


def test_cell_states() -> None:
    column = StructureColumn.from_texts(["CCO", "", "C1CC"])
    assert column.pending_mask().tolist() == [True, False, True]
    assert column.blank_mask().tolist() == [False, True, False]
    assert column.mol(0).GetNumAtoms() == 3  # parsed on first use
    assert column.mol(2) is None
    assert column.mol(1) is None
    assert column.pending_mask().tolist() == [False, False, False]
    assert column.invalid_mask().tolist() == [False, False, True]
    assert column.displays(np.arange(3)) == ["CCO", "", "C1CC"]


def test_drawing_a_cell_leaves_its_contents_hash_but_an_edit_changes_it() -> None:
    table = Table()
    table.add_rows({"Structure": StructureColumn.from_texts(["CCO", "CCN", ""])})
    slots = np.arange(3)
    before = contents_hash(table.column("Structure"), slots)
    cells = flat_inputs(table.column("Structure"), slots)
    table.column("Structure").mol(0)  # parsed (its blob kept), as drawing it does
    assert flat_inputs(table.column("Structure"), slots) != cells  # the blob is handed over
    assert contents_hash(table.column("Structure"), slots) == before  # but it is the same
    table.set_cells("Structure", [1], ["c1ccccc1"])
    assert contents_hash(table.column("Structure"), slots) != before
    with pytest.raises(TypeError):
        contents_hash(TextColumn.from_texts(["a"]), np.arange(1))


def test_molecules_are_cached() -> None:
    column = StructureColumn.from_texts(["c1ccccc1"])
    assert column.mol(0) is column.mol(0)


def test_typing_smiles_into_a_structure_cell_is_undoable() -> None:
    table = Table()
    table.add_rows({"Structure": StructureColumn.from_texts(["CCO", "CCN"])})
    table.set_cells("Structure", [1], ["c1ccccc1"])
    column = table.column("Structure")
    assert table.kind("Structure") == STRUCTURE
    assert column.mol(0).GetNumAtoms() == 6
    table.undo()
    assert table.cell("Structure", 1) == "CCO"
    assert table.column("Structure").mol(0).GetNumAtoms() == 3


def test_structure_columns_cannot_be_sorted_but_can_be_filtered() -> None:
    from chemsuite.apps.table.model.table import TextFilter

    table = Table()
    table.add_rows({"S": StructureColumn.from_texts(["CCO", "c1ccccc1"])})
    with pytest.raises(ValueError):
        table.set_sort([("S", True)])
    table.set_filter("f", TextFilter("S", "c1"))
    assert table.visible_oids().tolist() == [2]


def test_fill_structures_is_not_an_edit_but_notifies() -> None:
    table = Table()
    table.add_rows({"S": StructureColumn.from_texts(["CCO", "xx"])}, undoable=False)
    seen: list[object] = []
    table.subscribe(seen.append)
    table.fill_structures("S", np.array([1, 2]), parse_structures(["CCO", "xx"]))
    assert not table.history.can_undo
    assert isinstance(seen[-1], ev.Changed) and not seen[-1].structural
    assert table.column("S").invalid_mask().tolist() == [False, True]


def test_results_can_create_structure_columns() -> None:
    table = Table()
    table.add_rows({"ID": ["a", "b"]})
    names = table.apply_results({"Core": ([2], StructureColumn.from_texts(["c1ccccc1"]))})
    assert names == {"Core": "Core"}
    assert table.kind("Core") == STRUCTURE
    assert table.column("Core").displays(np.arange(2)) == ["", "c1ccccc1"]


def test_concat_reconciles_kinds() -> None:
    numbers = NumberColumn.from_floats(np.array([1.0, 2.0]))
    blank_text = TextColumn.blanks(2)
    text = TextColumn.from_texts(["x", "y"])
    assert concat_columns([numbers, blank_text]).kind == "number"
    mixed = concat_columns([numbers, text])
    assert mixed.kind == TEXT
    assert mixed.displays(np.arange(4)) == ["1", "2", "x", "y"]
    structures = concat_columns([StructureColumn.from_texts(["C"]), TextColumn.from_texts(["N"])])
    assert structures.kind == STRUCTURE and structures.displays(np.arange(2)) == ["C", "N"]


def test_worker_inputs_send_blobs_unparsed_text_or_none() -> None:
    from chemsuite.core.mols import mol_to_blob

    blob = mol_to_blob(Chem.MolFromSmiles("CCO"))
    column = StructureColumn.from_parsed([blob, None, None], ["CCO", "c1ccccc1", ""])
    assert column.worker_inputs(np.array([2, 0, 1])) == [None, blob, "c1ccccc1"]


def test_loaded_molecules_are_kept_to_a_size_as_well_as_a_count() -> None:
    from chemsuite.apps.table.model.table.columns import LoadedCache

    cache = LoadedCache(items=3, size=100)
    for name in (b"a" * 10, b"b" * 10, b"c" * 10, b"d" * 10):
        cache.put(name, name.decode()[0])
    assert len(cache) == 3 and cache.get(b"a" * 10) is None  # the count binds
    cache.get(b"b" * 10)  # used: kept over "c"
    cache.put(b"e" * 80, "e")  # 110 bytes: the oldest go until it fits
    assert cache.get(b"c" * 10) is None and cache.get(b"b" * 10) == "b"
    assert cache.bytes <= 100
    cache.put(b"f" * 500, "f")  # alone over the size: kept, as the only one
    assert len(cache) == 1 and cache.get(b"f" * 500) == "f"
    cache.clear()
    assert len(cache) == 0 and cache.bytes == 0


def test_a_column_s_molecules_are_cached_within_its_size() -> None:
    from rdkit.Chem import AllChem

    from chemsuite.core.mols import mol_to_blob

    mol = Chem.AddHs(Chem.MolFromSmiles("CCCCCCO"))
    AllChem.EmbedMultipleConfs(mol, 20, randomSeed=1)
    blobs = []
    for i in range(6):
        copy = Chem.Mol(mol)
        copy.GetConformer(0).SetDoubleProp("n", i)  # six different blobs
        blobs.append(mol_to_blob(copy))
    column = StructureColumn.from_parsed(blobs, ["CCCCCCO"] * 6)
    cache = StructureColumn._cache
    size = cache.size
    try:
        cache.clear()
        cache.size = 3 * len(blobs[0])
        for slot in range(6):
            assert column.mol(slot).GetNumConformers() == 20
        assert len(cache) == 3 and cache.bytes <= cache.size
    finally:
        cache.size = size
        cache.clear()


def test_named_structures_reads_a_pasted_block() -> None:
    """One structure a line, as a `.smi` file's lines are: an optional name after a space, and
    a line that will not parse kept with no molecule so a caller can count it."""
    from chemsuite.core.mols import named_structures

    got = named_structures("CCO ethanol\n# a note\n\n  c1ccccc1  \nnonsense\nInChI=1S/CH4/h1H4 me")
    assert [name for name, _mol in got] == ["ethanol", "c1ccccc1", "nonsense", "me"]
    assert [mol is None for _name, mol in got] == [False, False, True, False]
    assert Chem.MolToSmiles(got[0][1]) == "CCO"
    assert named_structures("") == [] and named_structures("\n  \n# only a note\n") == []


def test_named_structures_reads_a_pasted_molfile_as_one_molecule() -> None:
    """Pasting a molfile into a box asking for SMILES is the obvious mistake to be kind
    about: the whole block is the one molecule it is, named by its title line."""
    from chemsuite.core.mols import named_structures

    block = Chem.MolToMolBlock(Chem.MolFromSmiles("CCO"))
    got = named_structures(block)
    assert len(got) == 1 and got[0][1] is not None
    assert Chem.MolToSmiles(got[0][1]) == "CCO"
    assert got[0][0] == "Molecule"  # an untitled molfile, not RDKit's program line
    titled = "aspirin" + block[block.index("\n") :]
    assert named_structures(titled)[0][0] == "aspirin"
