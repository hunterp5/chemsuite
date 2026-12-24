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

from chemsuite.apps.extractor.recognize.graph import agree, smiles_from
from chemsuite.apps.extractor.recognize.read import Reading
from chemsuite.apps.extractor.recognize.redraw import sketch_of

ROW = [(0.0, 0.0), (0.5, 0.5), (1.0, 0.0)]


@pytest.mark.parametrize(("labels", "smiles"), [
    (["C", "C", "O"], "CCO"),
    (["[R3]", "C", "O"], "[3*]CO"),
    (["C", "C", "[OMe]"], "CCOC"),
])  # fmt: skip
def test_a_graph_becomes_a_molecule(labels, smiles) -> None:
    assert smiles_from(labels, ROW, [(0, 1, 1), (1, 2, 1)], 1.0) == smiles


def test_a_group_inside_a_chain_gives_up_its_hydrogens() -> None:
    made = smiles_from(["C", "[NMe]", "C"], ROW, [(0, 1, 1), (1, 2, 1)], 1.0)
    assert agree(made, "CN(C)C")


def test_agreement_leaves_out_stereo_and_numbers() -> None:
    assert agree("C[C@H](O)[1*]", "CC(O)*")
    assert not agree("CCO", "CCN")
    assert not agree("", "") and not agree("CCO", "not one")


def test_a_tangle_of_atoms_is_no_molecule() -> None:
    """Lettering in PMC12833870 is read as one. RDKit gives up on it, and crashes on a larger."""
    count = 80
    labels = ["C"] * count
    places = [(i / count, (i * i % 7) / 7) for i in range(count)]
    bonds = [(a, b, 1) for a in range(count) for b in range(a)]
    assert smiles_from(labels, places, bonds) == ""
    assert sketch_of(Reading(tuple(labels), tuple(places), tuple(bonds), "", 0.1), 1.0).is_empty()
