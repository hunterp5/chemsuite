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

from chemsuite.apps.extractor.recognize.marks import opened, without_doubles, without_specks
from chemsuite.apps.extractor.recognize.read import Reading


def reading(labels: str, places: list, bonds: list, smiles: str) -> Reading:
    return Reading(tuple(labels), tuple(places), tuple((a, b, 1) for a, b in bonds), smiles, 1.0)


CHAIN = reading("CCO", [(0, 0), (0.5, 0.2), (1, 0)], [(0, 1), (1, 2)], "CCO")


def test_a_marked_end_becomes_an_attachment_point() -> None:
    after = opened(CHAIN, [(0.02, 0.05)], 2.0)
    assert after.labels == ("*", "C", "O") and after.smiles == "*CO"


def test_marks_away_from_an_open_end_change_nothing() -> None:
    assert opened(CHAIN, [], 2.0) is CHAIN
    assert opened(CHAIN, [(0.5, 3.0)], 2.0) is CHAIN
    ring = reading("CCC", [(0, 0), (1, 0), (0.5, 1)], [(0, 1), (1, 2), (0, 2)], "C1CC1")
    assert opened(ring, [(0, 0)], 1.0) is ring


def test_the_marks_own_line_read_as_carbons_is_dropped() -> None:
    # a wave crossing the bond's end, read as two branches, and a piece of it as a molecule
    marked = reading("OCCCCCC", [(1, 0), (0.6, 0.2), (0.2, 0), (0.1, -0.3), (0.1, 0.3),
                                 (0.0, 0.5), (0.1, 0.6)],
                     [(0, 1), (1, 2), (2, 3), (2, 4), (5, 6)], "CC.CC(C)CO")  # fmt: skip
    assert opened(marked, [(0.2, 0.0)], 1.0).smiles == "*CO"


def test_a_molecule_far_from_the_mark_is_kept() -> None:
    two = reading("OCCCC", [(0.3, 0), (0.2, 0.05), (0.1, 0), (0.9, 0.9), (1, 1)],
                  [(0, 1), (1, 2), (3, 4)], "CC.CCO")  # fmt: skip
    assert opened(two, [(0.1, 0)], 1.0).smiles == "*CO.CC"


def test_a_comma_read_as_an_atom_is_dropped_and_a_salt_is_not() -> None:
    places = [(0, 0), (0.5, 0.2), (1, 0), (1, 1), (0, 1)]
    read = Reading(("C", "C", "O", "S", "Cl"), tuple(places), ((0, 1, 1), (1, 2, 1)),
                   "CCO.Cl.S", 1.0)  # fmt: skip
    assert without_specks(read, 1.0).smiles == "CCO.Cl"
    alone = Reading(("S",), ((0, 0),), (), "S", 1.0)
    assert without_specks(alone, 1.0) is alone


def test_a_group_written_twice_at_one_place_is_one() -> None:
    # the X in the ring of PMC13181495's Table 2: each writing of it had one of its two bonds
    places = ((0, 0), (0.5, 0.2), (1, 0), (0.5, 0.2))
    read = Reading(("C", "[X]", "O", "[X]"), places, ((0, 1, 1), (3, 2, 1)), "*C.*O", 0.7)
    after = without_doubles(read, 1.0)
    assert after.labels == ("C", "[X]", "O") and after.smiles == "C*O"
    carbons = Reading(("C", "C", "O", "C"), places, ((0, 1, 1), (3, 2, 1)), "CC.CO", 0.7)
    assert without_doubles(carbons, 1.0) is carbons


def test_a_wave_read_apart_from_the_molecule_opens_the_molecule() -> None:
    # the isoxazoles of PMC12990037's Table 2: the wave is a molecule of its own beside a methyl
    read = reading("CCCCO", [(0.17, 0.0), (0.06, 0.4), (0.0, 0.1), (0.3, 0.3), (0.6, 0.2)],
                   [(0, 1), (2, 3), (3, 4)], "CC.CCO")  # fmt: skip
    after = opened(read, [(0.13, 0.17)], 1.0)
    assert after.smiles == "*CO" and "." not in after.smiles


def test_a_wave_read_apart_beside_an_atom_with_no_end_adds_one() -> None:
    # benzoates and rings: the nearest atom of the molecule has two neighbors already
    read = reading("CCCON", [(0.0, 0.0), (0.05, 0.3), (0.3, 0.2), (0.6, 0.1), (0.35, 0.5)],
                   [(0, 1), (2, 3), (2, 4)], "CC.NCO")  # fmt: skip
    after = opened(read, [(0.05, 0.15)], 1.0)
    assert after.smiles == "*C(N)O"
    assert after.places[after.labels.index("*")] == (0.05, 0.15)


def test_a_wave_read_as_a_bond_along_it_is_not_two_carbons() -> None:
    # the quinoline of PMC12833870's 42: the wave's two ends hang on the ring's atom as a chain
    read = reading("CCCCO", [(0.8, 0.0), (0.8, 0.4), (0.8, 0.0), (0.45, 0.2), (0.1, 0.0)],
                   [(0, 1), (1, 2), (2, 3), (3, 4)], "CCCCO")  # fmt: skip
    assert opened(read, [(0.8, 0.2)], 1.0).smiles == "*CO"


def test_a_wave_across_a_bond_keeps_the_atom_after_it() -> None:
    read = reading("CCCO", [(0.0, 0.2), (0.35, 0.0), (0.7, 0.2), (1.05, 0.0)],
                   [(0, 1), (1, 2), (2, 3)], "CCCO")  # fmt: skip
    assert opened(read, [(0.17, 0.1)], 1.0).smiles == "*CCO"
