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

from dataclasses import replace

import pytest

from chemsuite.apps.extractor.recognize.found import Structure
from chemsuite.apps.extractor.recognize.read import Reading
from chemsuite.apps.extractor.workspace.review import (
    UNTOUCHED,
    Flag,
    Review,
    drawing_of,
    flags_of,
    smiles_of,
)
from chemsuite.chem.sketch import convert
from tests.apps.extractor.made import ETHANOL, png

SURE = Structure(0, (0, 0, 9, 9), png(), ETHANOL)
CURVE = Reading(("C",) * 3, ETHANOL.places, ETHANOL.bonds, "CCC", 0.4)


def reads(reading: Reading, **more) -> Structure:
    return replace(SURE, reading=reading, **more)


@pytest.mark.parametrize(("one", "flags"), [
    (SURE, ()),
    (replace(SURE, reading=None), ()),
    (replace(SURE, filed="OCC"), ()),
    (replace(SURE, marks=1, filed="CCN"), (Flag.ATTACHMENT, Flag.DISAGREES)),
    (reads(replace(ETHANOL, smiles="")), (Flag.NO_MOLECULE,)),
    (reads(replace(ETHANOL, smiles="CC(C)(C)(C)C")), (Flag.NO_MOLECULE,)),
    (reads(replace(ETHANOL, smiles="CC.O")), (Flag.SEVERAL,)),
    (reads(replace(ETHANOL, confidence=0.7)), (Flag.UNSURE,)),
    (reads(replace(ETHANOL, confidence=0.4)), (Flag.UNSURE,)),
    (reads(CURVE), (Flag.UNSURE, Flag.JUNK)),
    (reads(CURVE, marks=1), (Flag.ATTACHMENT, Flag.UNSURE)),
    (reads(Reading(("[Ni]",), ((0.5, 0.5),), (), "[Ni]", 0.35)), (Flag.UNSURE, Flag.JUNK)),
])  # fmt: skip
def test_what_needs_a_look_is_flagged_worst_first(one, flags) -> None:
    assert flags_of(one, UNTOUCHED) == flags


def test_a_corrected_structure_is_judged_as_it_is_drawn() -> None:
    one = replace(SURE, reading=replace(ETHANOL, confidence=0.1), filed="CCN")
    assert flags_of(one, UNTOUCHED) == (Flag.DISAGREES, Flag.UNSURE)
    assert flags_of(one, Review(drawing=convert.from_text("NCC"))) == ()


def test_a_drawing_is_given_to_edit_not_the_one_kept() -> None:
    kept = convert.from_text("CCN")
    given = drawing_of(SURE, Review(drawing=kept))
    given.atoms.clear()
    assert smiles_of(kept) == "CCN" and smiles_of(drawing_of(SURE, UNTOUCHED)) == "CCO"
    assert drawing_of(replace(SURE, reading=None), UNTOUCHED).is_empty()
