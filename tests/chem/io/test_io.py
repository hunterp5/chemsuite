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

import gzip
import io
from pathlib import Path

import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.table.model.load import TableBuilder, load_table, parse_pending_structures
from chemsuite.apps.table.model.save import save_table, write_sdf
from chemsuite.apps.table.model.table import NUMBER, TEXT, Table
from chemsuite.apps.table.model.table.columns import STRUCTURE, StructureColumn
from chemsuite.chem.conformers import energies
from chemsuite.chem.io import sdf as sdf_io
from chemsuite.chem.io.formats import UnsupportedFormat, detect_encoding, split_suffix
from chemsuite.core.jobs.parallel import process_pool
from chemsuite.core.mols import mol_to_blob
from tests.core.conftest import DRUGS


def all_cells(table: Table) -> dict[str, list[str]]:
    slots = np.arange(len(table))
    return {name: table.column(name).displays(slots) for name in table.column_names}


# -- formats ------------------------------------------------------------------------------------


def test_suffix_detection() -> None:
    assert split_suffix("a.SDF") == ("sdf", False)
    assert split_suffix("a.sdf.gz") == ("sdf", True)
    assert split_suffix("x.smi") == ("smiles", False)
    with pytest.raises(UnsupportedFormat):
        split_suffix("a.docx")
    with pytest.raises(UnsupportedFormat):
        split_suffix("a.xlsx.gz")


def test_encoding_detection() -> None:
    assert detect_encoding("µM, Å".encode()) == "utf-8"
    assert detect_encoding(b"\xef\xbb\xbfID") == "utf-8-sig"
    assert detect_encoding("µM, Å".encode("cp1252")) == "cp1252"
    assert detect_encoding("ok µ".encode()[:-1]) == "utf-8"  # µ cut at the sample boundary


# -- SDF ----------------------------------------------------------------------------------------


def test_sdf_reads_fields_titles_and_keeps_broken_records(drug_sdf: Path) -> None:
    table = load_table(drug_sdf)
    assert len(table) == 7
    assert table.column_names[:2] == ["Structure", "Title"]
    assert {"ID", "pIC50", "Name", "Note"} <= set(table.column_names)
    assert table.kind("Structure") == STRUCTURE and table.kind("pIC50") == NUMBER
    cells = all_cells(table)
    assert cells["Title"][:2] == ["", "caffeine"]
    assert cells["Note"][1] == "line one\nline two"
    assert cells["Note"][0] == ""
    assert cells["pIC50"][:2] == ["5.00", "5.25"]
    structures = table.column("Structure")
    assert structures.invalid_mask().tolist() == [False] * 6 + [True]
    assert cells["ID"][6] == "CPD-BAD"  # the broken record's data is kept
    assert "Xx" in cells["Structure"][6]  # ...and so is its molfile
    assert cells["Structure"][2] == "CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1"


def test_sdf_gzip_and_windows_line_endings(drug_sdf: Path, tmp_path: Path) -> None:
    raw = drug_sdf.read_bytes().replace(b"\n", b"\r\n")
    gz = tmp_path / "drugs.sdf.gz"
    gz.write_bytes(gzip.compress(raw))
    assert all_cells(load_table(gz)) == all_cells(load_table(drug_sdf))


def test_sdf_parallel_equals_serial(drug_sdf: Path, monkeypatch) -> None:
    monkeypatch.setattr(sdf_io, "BLOCK_BYTES", 2000)  # force many blocks
    serial = load_table(drug_sdf)
    with process_pool(2) as pool:
        parallel = load_table(drug_sdf, executor=pool)
    assert all_cells(parallel) == all_cells(serial)


@given(
    st.lists(st.integers(1, 5), min_size=1, max_size=12),
    st.integers(1, 400),
)
def test_blocks_always_end_on_record_boundaries(sizes, block_bytes) -> None:
    records = [f"title {i}\n" + "x\n" * n + "M  END\n$$$$\n" for i, n in enumerate(sizes)]
    data = "".join(records).encode()
    blocks = list(sdf_io.iter_blocks(io.BytesIO(data), block_bytes))
    assert b"".join(blocks) == data
    assert all(block.endswith(b"$$$$\n") for block in blocks)


def test_sdf_round_trip(drug_sdf: Path, tmp_path: Path) -> None:
    table = load_table(drug_sdf)
    out = tmp_path / "out.sdf"
    save_table(table, out)
    again = load_table(out)
    assert all_cells(again) == all_cells(table)


def _ensemble(smiles: str, count: int) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMultipleConfs(mol, count, randomSeed=7)
    for conformer in mol.GetConformers():
        for prop in (energies.ENERGY, energies.RELATIVE, energies.POPULATION):
            conformer.SetDoubleProp(prop, float(conformer.GetId()))
    return mol


def test_sdf_keeps_the_hydrogens_of_3d_records_and_drops_those_of_2d_ones(tmp_path) -> None:
    three_d = _ensemble("CC(=O)Nc1ccccc1", 1)
    flat = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.Compute2DCoords(flat)
    path = tmp_path / "mixed.sdf"
    path.write_text("".join(Chem.MolToMolBlock(m) + "\n$$$$\n" for m in (three_d, flat)))
    table = load_table(path)
    structures = table.column("Structure")
    assert structures.mol(0).GetNumAtoms() == three_d.GetNumAtoms()  # the pose's hydrogens
    assert structures.mol(1).GetNumAtoms() == 3  # a 2D cell stays hydrogen-free, as before
    assert all_cells(table)["Structure"] == ["CC(=O)Nc1ccccc1", "CCO"]


@pytest.mark.parametrize("hydrogens", [sdf_io.AS_STORED, sdf_io.ADD_H, sdf_io.REMOVE_H])
def test_sdf_export_adds_or_removes_hydrogens_on_every_conformer(tmp_path, hydrogens) -> None:
    full = _ensemble("CC(=O)Nc1ccccc1", 3)
    heavy = Chem.RemoveHs(full)
    table = Table()
    table.add_rows(
        {"Structure": StructureColumn.from_parsed([mol_to_blob(heavy), mol_to_blob(full)],
                                                  ["CC(=O)Nc1ccccc1"] * 2)},
        undoable=False,
    )  # fmt: skip
    out = tmp_path / "out.sdf"
    write_sdf(table, out, all_conformers=True, hydrogens=hydrogens)
    records = list(Chem.SDMolSupplier(str(out), removeHs=False))
    want = {
        sdf_io.AS_STORED: [heavy.GetNumAtoms()] * 3 + [full.GetNumAtoms()] * 3,
        sdf_io.ADD_H: [full.GetNumAtoms()] * 6,
        sdf_io.REMOVE_H: [heavy.GetNumAtoms()] * 6,
    }[hydrogens]
    assert [r.GetNumAtoms() for r in records] == want
    assert [r.GetProp("Conformer") for r in records] == ["1", "2", "3"] * 2
    assert all(r.HasProp("Energy (kcal/mol)") for r in records)
    for record in records:  # each record has its own geometry, not another's coordinates
        assert Chem.MolToSmiles(Chem.RemoveHs(record)) == "CC(=O)Nc1ccccc1"
        xyz = record.GetConformer().GetPositions()
        lengths = [np.linalg.norm(xyz[b.GetBeginAtomIdx()] - xyz[b.GetEndAtomIdx()])
                   for b in record.GetBonds()]  # fmt: skip
        assert min(lengths) > 0.9 and max(lengths) < 1.6


def test_sdf_writes_2d_coordinates_for_smiles_input(tmp_path: Path) -> None:
    table = Table()
    table.add_rows({"Structure": StructureColumn.from_texts(["CCO", ""]), "ID": ["a", "b"]})
    out = tmp_path / "x.sdf"
    save_table(table, out)
    again = load_table(out)
    assert all_cells(again)["Structure"] == ["CCO", ""]
    assert again.column("Structure").mol(0).GetNumConformers() == 1


# -- delimited ----------------------------------------------------------------------------------


@pytest.mark.parametrize("delimiter", [",", "\t", ";", "|"])
def test_delimiter_is_sniffed(tmp_path: Path, delimiter: str) -> None:
    path = tmp_path / "data.txt"
    path.write_text(
        delimiter.join(["SMILES", "ID", "pIC50"])
        + "\n"
        + delimiter.join(["CCO", "A-1", "7.50"])
        + "\n",
        encoding="utf-8",
    )
    table = load_table(path)
    assert table.column_names == ["SMILES", "ID", "pIC50"]
    assert table.kind("SMILES") == STRUCTURE
    assert all_cells(table)["pIC50"] == ["7.50"]


def test_csv_quirks(tmp_path: Path) -> None:
    path = tmp_path / "quirks.csv"
    path.write_bytes(
        "ID,,ID,Value,Unit\r\n"
        '"A,1",x,dup,1.50,µM\r\n'
        '"multi\nline",y\r\n'
        "\r\n"
        "C,z,,007,nM,extra\r\n".encode("cp1252")
    )
    table = load_table(path)
    assert table.column_names == ["ID", "Column 2", "ID (2)", "Value", "Unit", "Column 6"]
    cells = all_cells(table)
    assert cells["ID"] == ["A,1", "multi\nline", "C"]
    assert cells["Unit"] == ["µM", "", "nM"]
    assert cells["Value"] == ["1.50", "", "007"]
    assert table.kind("Value") == TEXT  # "007" must not become 7
    assert cells["Column 6"] == ["", "", "extra"]
    assert "SMILES" not in table  # no structure column guessed


def test_csv_round_trip_is_lossless(tmp_path: Path) -> None:
    table = Table()
    table.add_rows(
        {
            "Structure": StructureColumn.from_texts(["CCO", "C1CC", ""]),
            "ID": ["A,1", 'say "hi"', "multi\nline"],
            "pIC50": ["7.50", "", "-3"],
        }
    )
    out = tmp_path / "out.csv"
    save_table(table, out)
    again = load_table(out, structure_column="Structure")
    assert all_cells(again) == all_cells(table)
    assert again.kind("pIC50") == NUMBER


def test_explicit_structure_column_and_none(tmp_path: Path) -> None:
    path = tmp_path / "x.csv"
    path.write_text("Mol,SMILES\nCCO,CCN\n", encoding="utf-8")
    assert load_table(path).kind("Mol") == STRUCTURE  # auto picks the first match
    assert load_table(path, structure_column="SMILES").kind("Mol") == TEXT
    assert load_table(path, structure_column=None).kind("SMILES") == TEXT
    with pytest.raises(ValueError):
        load_table(path, structure_column="nope")


def test_smiles_file(tmp_path: Path) -> None:
    path = tmp_path / "list.smi"
    path.write_text("SMILES Name\nCCO ethanol\nc1ccccc1\n\nCCN ethyl amine\n", encoding="utf-8")
    table = load_table(path)
    assert all_cells(table) == {
        "Structure": ["CCO", "c1ccccc1", "CCN"],
        "Name": ["ethanol", "", "ethyl amine"],
    }
    out = tmp_path / "out.smi"
    save_table(table, out)
    assert all_cells(load_table(out)) == all_cells(table)


@pytest.mark.parametrize("delimiter", ["\t", ",", ";", "|", " "])
@pytest.mark.parametrize("header", [False, True])
def test_smiles_file_reads_back_with_any_delimiter(tmp_path: Path, delimiter, header) -> None:
    table = Table()
    table.add_rows(
        {
            "SMILES": StructureColumn.from_texts(["CCO", "c1ccccc1", "CCN"]),
            "Title": ["ethanol, dry", "", "ethyl amine"],
        }
    )
    out = tmp_path / "out.smi"
    save_table(table, out, delimiter=delimiter, header=header)
    lines = out.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 3 + header
    assert lines[0].startswith(f"SMILES{delimiter}Title" if header else "CCO")
    assert all_cells(load_table(out)) == {
        "Structure": ["CCO", "c1ccccc1", "CCN"],
        "Name": ["ethanol, dry", "", "ethyl amine"],
    }


def test_smiles_file_quotes_a_name_holding_the_delimiter(tmp_path: Path) -> None:
    table = Table()
    table.add_rows({"SMILES": StructureColumn.from_texts(["CCO"]), "ID": ["a,b"]})
    out = tmp_path / "out.smi"
    save_table(table, out, delimiter=",", name_column="")
    assert out.read_text(encoding="utf-8") == "CCO\n"
    save_table(table, out, delimiter=",", name_column="ID")
    assert out.read_text(encoding="utf-8") == 'CCO,"a,b"\n'


@pytest.mark.parametrize("delimiter", ["\t", ",", ";", "|"])
def test_text_file_takes_a_delimiter_and_an_optional_header(tmp_path: Path, delimiter) -> None:
    table = Table()
    table.add_rows({"ID": ["A", "B"], "pIC50": ["5", "6"]})
    out = tmp_path / "out.txt"
    save_table(table, out, delimiter=delimiter)
    assert out.read_text(encoding="utf-8").splitlines() == [
        f"ID{delimiter}pIC50",
        f"A{delimiter}5",
        f"B{delimiter}6",
    ]
    assert all_cells(load_table(out)) == {"ID": ["A", "B"], "pIC50": ["5", "6"]}
    save_table(table, out, delimiter=delimiter, header=False)
    assert out.read_text(encoding="utf-8").splitlines() == [f"A{delimiter}5", f"B{delimiter}6"]


def test_xlsx_round_trip(tmp_path: Path) -> None:
    table = Table()
    table.add_rows(
        {
            "SMILES": StructureColumn.from_texts(["CCO", ""]),
            "pIC50": [7.5, None],
            "ID": ["A-1", "B-2"],
        }
    )
    out = tmp_path / "out.xlsx"
    save_table(table, out)
    again = load_table(out)
    assert again.kind("SMILES") == STRUCTURE and again.kind("pIC50") == NUMBER
    np.testing.assert_array_equal(again.read(["pIC50"])["pIC50"], [7.5, np.nan])
    assert all_cells(again)["ID"] == ["A-1", "B-2"]


def test_failed_save_keeps_the_previous_file(tmp_path: Path, monkeypatch) -> None:
    out = tmp_path / "keep.csv"
    out.write_text("old\n", encoding="utf-8")
    table = Table()
    table.add_rows({"A": ["1"]})
    from chemsuite.chem.io import delimited

    def boom(*args, **kwargs):
        raise OSError("disk full")

    monkeypatch.setattr(delimited.csv, "writer", boom)
    with pytest.raises(OSError):
        save_table(table, out)
    assert out.read_text(encoding="utf-8") == "old\n"
    assert [p.name for p in tmp_path.iterdir()] == ["keep.csv"]  # no temp file left


# -- assembling and parsing ---------------------------------------------------------------------


def test_builder_handles_columns_that_come_and_go() -> None:
    builder = TableBuilder()
    builder.add({"A": ["1", "2"], "B": ["x", "y"]})
    builder.add({"A": ["oops"], "C": ["3"]})
    builder.add({"B": ["z"]})
    table = builder.build()
    assert table.column_names == ["A", "B", "C"]
    cells = all_cells(table)
    assert cells == {
        "A": ["1", "2", "oops", ""],
        "B": ["x", "y", "", "z"],
        "C": ["", "", "3", ""],
    }
    assert table.kind("A") == TEXT and table.kind("C") == NUMBER
    assert table.oids.tolist() == [1, 2, 3, 4]


def test_parse_pending_structures_serial_and_parallel() -> None:
    texts = list(DRUGS.values()) * 3 + ["C1CC"]
    for executor in (None, process_pool(2)):
        table = Table()
        table.add_rows({"S": StructureColumn.from_texts(texts)}, undoable=False)
        try:
            invalid = parse_pending_structures(table, executor=executor)
        finally:
            if executor is not None:
                executor.shutdown()
        column = table.column("S")
        assert invalid == 1
        assert not column.pending_mask().any()
        assert column.invalid_mask().sum() == 1


def test_parse_skips_rows_edited_meanwhile(monkeypatch) -> None:
    from chemsuite.apps.table.model import load

    table = Table()
    table.add_rows({"S": StructureColumn.from_texts(["CCO", "CCN"])}, undoable=False)
    real = load.parse_structures

    def edit_then_parse(texts):
        table.set_cells("S", [1], ["C1CC"])  # user edits while the job runs
        return real(texts)

    monkeypatch.setattr(load, "parse_structures", edit_then_parse)
    parse_pending_structures(table)
    column = table.column("S")
    assert table.cell("S", 1) == "C1CC"
    assert column.pending_mask().tolist() == [True, False]  # not overwritten with CCO's blob


# -- nothing lost on the way in or out ------------------------------------------------------------

_ETHANOL = "\n  chemsuite\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n" + (
    "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n"
)


def test_a_late_windows_1252_character_is_kept(tmp_path: Path) -> None:
    """The encoding is judged from the first 64 KB; a µ after that must not become U+FFFD."""
    rows = ["Name,Unit", *(f"cmpd{i},nM" for i in range(8000)), "last,µM"]
    path = tmp_path / "late.csv"
    path.write_bytes("\n".join(rows).encode("cp1252"))
    assert path.stat().st_size > 65536
    table = load_table(path)
    assert table.cell("Unit", int(table.oids[-1])) == "µM"


def test_an_sd_file_that_is_not_utf8_keeps_its_characters(tmp_path: Path) -> None:
    path = tmp_path / "latin.sdf"
    path.write_bytes(f"{_ETHANOL}> <Dose>\n5 µM at 37 °C\n\n$$$$\n".encode("cp1252"))
    assert all_cells(load_table(path))["Dose"] == ["5 µM at 37 °C"]


def test_sd_fields_with_blank_lines_and_record_marks_read_back(tmp_path: Path) -> None:
    table = Table()
    table.add_rows(
        {
            "Structure": StructureColumn.from_texts(["CCO", "CCN"]),
            "Note": ["line one\n\nline three", "a\n$$$$\nb"],
            "a<b>": ["x", "y"],
        }
    )
    out = tmp_path / "notes.sdf"
    save_table(table, out)
    again = all_cells(load_table(out))
    assert again["Note"] == ["line one\nline three", "a\n $$$$\nb"]
    assert again["a(b)"] == ["x", "y"]


@given(st.lists(st.text("ab$<> \n\r", max_size=30), min_size=1, max_size=4))
def test_any_text_cell_keeps_its_sd_record(notes) -> None:
    """Whatever a cell holds, an SD file has one record per row, and each field reads back
    as it was written (blank lines apart)."""
    import tempfile

    table = Table()
    table.add_rows({"Structure": StructureColumn.from_texts(["C"] * len(notes)), "Note": notes})
    with tempfile.TemporaryDirectory() as folder:
        out = Path(folder) / "any.sdf"
        save_table(table, out)
        again = load_table(out)
    assert len(again) == len(notes)
    meant = ["\n".join(x.rstrip() for x in sdf_io.field_value(n).split("\n")) for n in notes]
    assert all_cells(again)["Note"] == meant


def test_xlsx_text_starting_with_equals_stays_text(tmp_path: Path) -> None:
    import openpyxl

    values = ["=1+1", '=HYPERLINK("http://x","y")', "plain"]
    table = Table()
    table.add_rows({"=Name": values})
    out = tmp_path / "formula.xlsx"
    save_table(table, out)
    sheet = openpyxl.load_workbook(out).worksheets[0]
    assert [cell.data_type for row in sheet.iter_rows() for cell in row] == ["s"] * 4
    assert all_cells(load_table(out))["=Name"] == values


def test_read_cells_reach_a_worker_as_the_table_column_sends_them() -> None:
    """The viewer reads a file's cells with no table: they must be what a column gives."""
    from chemsuite.apps.table.model.load import column_of
    from chemsuite.chem.io.formats import Reactions, Structures

    cells = [
        Structures(["CCO", "", "not a molecule"]),
        Structures(["CCO", "", "bad"], [b"blob", b"", b""]),
        Reactions(["CO>>C=O", ""], [b"blob", b""]),
    ]
    for read in cells:
        column = column_of(read)
        assert column.worker_inputs(np.arange(len(column))) == read.inputs()
        assert len(column) == len(read)
    assert column_of(cells[0]).kind == "structure" and column_of(cells[2]).kind == "reaction"
