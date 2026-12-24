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

import pytest

from chemsuite.apps.extractor.recognize.graph import HASH, WEDGE, smiles_from
from chemsuite.apps.extractor.recognize.read import Reading
from chemsuite.apps.extractor.recognize.redraw import named_sketch, sketch_of
from chemsuite.chem.sketch import convert
from chemsuite.chem.sketch.model import Order


def reading(labels, places, bonds) -> Reading:
    return Reading(tuple(labels), tuple(places), tuple(bonds),
                   smiles_from(list(labels), list(places), list(bonds)), 0.9)  # fmt: skip


STAR = [(0.5, 0.5), (0.5, 0.0), (0.0, 0.8), (1.0, 0.8)]


def test_atoms_stand_as_in_the_picture() -> None:
    drawn = sketch_of(reading("CCO", [(0.0, 0.0), (0.5, 1.0), (1.0, 0.0)],
                              [(0, 1, 2), (1, 2, 1)]), 2.0)  # fmt: skip
    left, middle, right = (drawn.atoms[i] for i in sorted(drawn.atoms))
    assert left.x < middle.x < right.x and middle.y < left.y == pytest.approx(right.y)
    assert right.x - left.x == pytest.approx(2 * (left.y - middle.y))  # twice as wide as high
    assert convert.to_smiles(drawn) == "C=CO"


def test_an_abbreviation_is_written_out_beside_the_rest() -> None:
    drawn = sketch_of(reading(["C", "O", "N", "[Ph]"], STAR,
                              [(0, 1, 2), (0, 2, 1), (0, 3, 1)]), 1.0)  # fmt: skip
    assert convert.to_smiles(drawn) == "NC(=O)c1ccccc1"
    assert len({(round(a.x, 1), round(a.y, 1)) for a in drawn.atoms.values()}) == 9


@pytest.mark.parametrize("wedge", [WEDGE, HASH])
@pytest.mark.parametrize("order", [(1, 2, 3), (2, 3, 1), (3, 1, 2), (1, 3, 2)])
def test_a_center_beside_an_abbreviation_keeps_its_hand(wedge, order) -> None:
    """The text and the drawing agree, wherever the abbreviation's bond stands among them."""
    bonds = [(0, n, wedge if n == 1 else 1) for n in order]
    short = reading(["C", "O", "N", "[Et]"], STAR, bonds)
    drawn = convert.to_smiles(sketch_of(short, 1.0))
    assert "@" in short.smiles and drawn == convert.to_smiles(convert.from_text(short.smiles))


def test_what_is_no_molecule_is_drawn_as_it_was_seen() -> None:
    five = [(0, n, 1) for n in range(1, 6)]
    places = [(0.5, 0.5), (0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (0.5, 0.0)]
    drawn = sketch_of(reading("CCCCCC", places, five), 1.0)
    assert len(drawn.atoms) == 6 and len(drawn.bonds) == 5
    assert all(bond.order is Order.SINGLE for bond in drawn.bonds.values())
    assert sketch_of(Reading((), (), (), "", 0.0), 1.0).is_empty()


def test_what_is_printed_for_an_atom_is_kept_beside_the_drawing() -> None:
    labels = ["C", "[Ph]", "[2*]", "[HetAr]"]
    read = reading(labels, STAR, [(0, 1, 1), (0, 2, 1), (0, 3, 1)])
    drawn, names = named_sketch(read, 1.0)
    there = {names[n]: atom.symbol for n, atom in drawn.atoms.items() if n in names}
    assert there == {"C": "C", "R2": "R#", "HetAr": "*"}  # and none for the phenyl's atoms
