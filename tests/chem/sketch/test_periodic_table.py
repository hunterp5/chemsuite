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

"""The periodic table's places, and that every element in it can be drawn."""

from rdkit import Chem

from chemsuite.chem.sketch import convert, edits
from chemsuite.chem.sketch.edits import History
from chemsuite.chem.sketch.periodic_table import elements

#: IUPAC's table (4 May 2022), read off by group (column) and period (row), both from 1.
PLACES = {
    "H": (1, 1), "He": (1, 18), "Li": (2, 1), "Be": (2, 2), "B": (2, 13), "Ne": (2, 18),
    "Mg": (3, 2), "Al": (3, 13), "Cl": (3, 17), "K": (4, 1), "Sc": (4, 3), "Fe": (4, 8),
    "Cu": (4, 11), "Zn": (4, 12), "Ga": (4, 13), "Br": (4, 17), "Pd": (5, 10), "I": (5, 17),
    "Ba": (6, 2), "Lu": (6, 3), "Hf": (6, 4), "Pt": (6, 10), "Au": (6, 11), "Rn": (6, 18),
    "Ra": (7, 2), "Lr": (7, 3), "Rf": (7, 4), "Ts": (7, 17), "Og": (7, 18),
    "La": (9, 4), "Yb": (9, 17), "Ac": (10, 4), "U": (10, 7), "No": (10, 17),
}  # fmt: skip


def test_every_element_has_a_place_of_its_own():
    found = elements()
    assert [e.number for e in found] == list(range(1, 119))
    assert len({(e.row, e.column) for e in found}) == 118
    at = {e.symbol: (e.row + 1, e.column + 1) for e in found}
    assert {symbol: at[symbol] for symbol in PLACES} == PLACES


def test_names_and_weights():
    by_symbol = {e.symbol: e for e in elements()}
    assert by_symbol["Pd"].name == "Palladium" and round(by_symbol["Pd"].weight, 2) == 106.42


def test_every_element_can_be_drawn_and_saved():
    for element in elements():
        history = History()
        change = history.change("Add")
        edits.atom_on_canvas(change, (0.0, 0.0), element.symbol)
        mol = Chem.MolFromMolBlock(convert.to_molblock(history.sketch))
        assert [a.GetAtomicNum() for a in mol.GetAtoms()] == [element.number], element.symbol
