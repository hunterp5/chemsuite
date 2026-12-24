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

from rdkit import Chem

from chemsuite.apps.extractor.compounds.join import Drawing, Joined, Joiner, named
from chemsuite.apps.extractor.compounds.links import Links
from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.tables.table import Cell, Row, Table
from chemsuite.chem.sketch import convert


def drawing(smiles: str, **names: str) -> Drawing:
    """Of a SMILES; *names* are what is printed for its atoms, as a3="X" (counting from 0)."""
    sketch = convert.from_text(smiles)
    ids = convert.atom_order(sketch)
    return Drawing(sketch, {ids[int(at[1:])]: name for at, name in names.items()})


def join(
    scaffolds: list[Drawing], columns: str, rows: dict[str, list], texts: dict | None = None
) -> dict[str, Joined]:
    """The compounds of a table: a cell is text, or the drawing in it."""
    drawings = list(scaffolds)
    made = []
    for label, cells in rows.items():
        held = [Cell(label)]
        for cell in cells:
            if isinstance(cell, Drawing):
                held.append(Cell(drawn=((0, len(drawings)),)))
                drawings.append(cell)
            else:
                held.append(Cell(cell))
        made.append(Row(label, tuple(held)))
    over = tuple((0, i) for i in range(len(scaffolds)))
    table = Table(0, "", ("Compound", *columns.split("|")), tuple(made), over)
    ones = tuple(Structure(0, (i, 0, i + 1, 1), b"", marks=i >= len(scaffolds))
                 for i in range(len(drawings)))  # fmt: skip
    found = Findings(ones, frozenset({0}), (table,))
    joiner = Joiner(found, Links(found))
    return {one.label: one for one in joiner.joined(drawings.__getitem__, texts or {})}


def same(one: Joined, smiles: str) -> bool:
    return one.smiles == Chem.CanonSmiles(smiles)


def test_groups_go_to_their_positions() -> None:
    made = join([drawing("[1*]c1ccc([2*])cc1")], "R¹|R²|IC50 (nM)",
                {"1": ["Me", "H", "5"], "2": ["CF3", "OMe", "7"]})  # fmt: skip
    assert same(made["1"], "Cc1ccccc1") and same(made["2"], "FC(F)(F)c1ccc(OC)cc1")
    assert [part.head for part in made["1"].parts] == ["R¹", "R²"]


def test_a_drawn_part_and_an_x_in_the_ring() -> None:
    # Table 2 of PMC13181495: X and HetAr are not in the sketcher's words
    scaffold = drawing("*NC(=O)N1C[C@H](c2c(F)cccc2F)*C(*)C1", a0="HetAr", a15="X", a17="R")
    names = [scaffold.sketch.atoms[i].symbol for i in scaffold.names]
    assert names == ["*"] * 3
    part = drawing("*c1cc(-c2ccccc2)on1")
    made = join([scaffold], "X|R|Structure (HetAr)",
                {"14": ["CH2", "H", part], "20": ["N-Me", "Me", part], "18": ["0", "H", part],
                 "9": ["CH", "H", part]})  # fmt: skip
    end = "O=C(Nc1cc(-c2ccccc2)on1)N3C[C@H](c2c(F)cccc2F)"
    assert same(made["14"], f"{end}CCC3") and same(made["18"], f"{end}OCC3")
    assert same(made["20"], f"{end}N(C)C(C)C3")
    assert "does not fit its bonds" in made["9"].problem


def test_handedness_is_kept_on_both_sides() -> None:
    scaffold = drawing("[1*][C@](F)(Cl)C")
    made = join([scaffold], "R1", {"1": [drawing("*[C@H](O)C")], "2": [drawing("*[C@@H](O)C")]})
    assert same(made["1"], "[C@]([C@H](O)C)(F)(Cl)C")
    assert made["1"].smiles != made["2"].smiles
    assert all(len(Chem.FindMolChiralCenters(Chem.MolFromSmiles(m.smiles))) == 2
               for m in made.values())  # fmt: skip


def test_one_entry_over_two_columns_closes_a_ring() -> None:
    glycine = drawing("CC(=O)NC([4*])([5*])C(=O)OC")
    ring = "—CH2—CH(CH═CH2)—"
    made = join([glycine], "R⁴|R⁵", {"1": [ring, ring], "2": ["H", "Me"]})
    assert same(made["1"], "CC(=O)NC1(CC1C=C)C(=O)OC") and same(made["2"], "CC(=O)NC(C)C(=O)OC")


def test_a_ring_that_could_go_either_way_is_left() -> None:
    made = join([drawing("[1*]c1ncccc1[2*]")], "R1|R2",
                {"1": ["-O-CH2-CH2-"] * 2, "2": ["-CH2-CH2-CH2-"] * 2})  # fmt: skip
    assert "which way round" in made["1"].problem
    assert same(made["2"], "C1Cc2cccnc2C1")


def test_each_row_takes_the_scaffold_with_its_positions() -> None:
    rows = {"a": ["—", "Cl", "Me"], "b": ["Cl", "—", "Me"], "c": ["Cl", "Br", "Me"]}
    made = join([drawing("[2*]c1cscc1[3*]"), drawing("[1*]c1cc([3*])cs1")], "R1|R2|R3", rows)
    assert same(made["a"], "Clc1cscc1C") and same(made["b"], "Clc1cc(C)cs1")
    assert made["a"].scaffold == 0 and made["b"].scaffold == 1
    assert made["c"].problem and not made["c"].smiles
    twice = join([drawing("[1*]c1cccs1"), drawing("[1*]c1ccccc1")], "R1", {"a": ["Cl"], "b": ["F"]})
    assert twice["a"].problem == "More than one scaffold fits"


def test_what_is_not_clear_is_not_joined() -> None:
    scaffold = drawing("[1*]c1ccc([2*])cc1")
    rows = {"empty": ["Me", "", ""], "more": ["Me", "H", "H"], "odd": ["4-F", "H", ""]}
    made = join([scaffold], "R1|R2|R3", rows)
    assert made["empty"].problem == "Nothing is given for R2"
    assert made["more"].problem == "The scaffold has no R3"
    assert "“4-F” is not understood" in made["odd"].problem
    closed = join([scaffold], "R1|R2", {"a": [drawing("CC"), "H"], "b": [drawing("*C"), "H"]})
    assert "no open end" in closed["a"].problem and same(closed["b"], "Cc1ccccc1")
    chains = join([scaffold], "R1|R2|n", {"a": ["Me", "H", "1"], "b": ["Me", "H", "2"]})
    assert "repeats" in chains["a"].problem


def test_a_corrected_cell_and_a_rejected_drawing_count() -> None:
    scaffold = drawing("[1*]c1ccccc1")
    fixed = join([scaffold], "R1", {"1": ["4-F"], "2": ["Me"]}, {(0, 0, 0, 1): "F"})
    assert same(fixed["1"], "Fc1ccccc1")
    gone = join([scaffold, None], "R1", {"1": ["Me"], "2": ["F"]})
    assert same(gone["1"], "Cc1ccccc1")


def test_a_name_that_is_also_an_element() -> None:
    made = join([drawing("[V]Nc1ccccc1", a0="V")], "V", {"1": ["Me"], "2": ["Boc"]})
    assert same(made["1"], "CNc1ccccc1")


def test_a_table_of_whole_compounds_has_none() -> None:
    assert join([drawing("CCO")], "IC50|cLogD", {"1": ["5", "2"], "2": ["6", "3"]}) == {}


def test_heads() -> None:
    heads = ("R¹", "Structure (HetAr)", "X", "R group", "Ar", "Rat", "Rt", "Bmax", "IC50", "LogP")
    assert [named(head) for head in heads] == ["R1", "HetAr", "X", "R", "Ar"] + [""] * 5


def test_the_second_half_of_a_table_has_the_scaffold_of_the_first() -> None:
    """Table 2 of PMC12833870 is printed as two, side by side, under one scaffold."""
    heads = ("Compound", "R1")
    halves = [
        Table(0, "Table 2", heads, (Row("1", (Cell("1"), Cell("Me"))),), ((0, 0),)),
        Table(0, "Table 2", heads, (Row("2", (Cell("2"), Cell("Cl"))),)),
        Table(0, "Table 3", heads, (Row("3", (Cell("3"), Cell("Br"))),)),
        Table(1, "Table 2", heads, (Row("4", (Cell("4"), Cell("F"))),)),
    ]
    found = Findings((Structure(0, (0, 0, 1, 1), b""),), frozenset({0, 1}), tuple(halves))
    made = Joiner(found, Links(found)).joined([drawing("[1*]c1ccccc1")].__getitem__, {})
    assert [(one.label, one.key.table, one.scaffold) for one in made] == [("1", 0, 0), ("2", 1, 0)]
    assert same(made[1], "Clc1ccccc1")


def test_an_r_whose_number_was_misread_is_the_column_left_over() -> None:
    # Table 3 of PMC12833870: R1 was read as R7
    scaffold = drawing("[7*]c1ccc([2*])cn1")
    made = join([scaffold], "R1|R2", {"44": ["Me", "H"], "53": ["H", "Me"]})
    assert same(made["44"], "Cc1ccccn1") and same(made["53"], "Cc1cccnc1")
    assert made["44"].taken == ("R7", "R1")
    # two that are left over, or a position of another kind, could be anything
    assert not join([drawing("[7*]c1ccc([8*])cn1")], "R1|R2", {"1": ["Me", "H"]})["1"].smiles
    assert not join([scaffold], "X|R2", {"1": ["CH2", "H"]})["1"].smiles
    assert join([drawing("[1*]c1ccc([2*])cn1")], "R1|R2", {"1": ["Me", "H"]})["1"].taken is None
