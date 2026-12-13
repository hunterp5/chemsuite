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

"""What to ask for a box of water, and what comes back."""

from __future__ import annotations

import pytest

from chemsuite.macromolecule.simulate.solvate import (
    CUBE,
    DODECAHEDRON,
    HEXAGONAL,
    NEGATIVE,
    POSITIVE,
    RECTANGULAR,
    Solvated,
    SolvationSpec,
)
from chemsuite.macromolecule.simulate.spec import SpecError


def test_a_solvation_round_trips_through_json() -> None:
    spec = SolvationSpec(padding=12.0, shape=CUBE, positive="K+", negative="Br-",
                         ionic_strength=0.2, neutralize=False)  # fmt: skip
    assert SolvationSpec.from_json(spec.to_json()) == spec
    boxed = SolvationSpec(box=(40.0, 45.0, 50.0), shape=RECTANGULAR, align=True)
    assert SolvationSpec.from_json(boxed.to_json()) == boxed
    lattice = SolvationSpec(box=(70.0, 70.0, 70.0), shape=DODECAHEDRON)
    assert SolvationSpec.from_json(lattice.to_json()) == lattice
    assert SolvationSpec.from_json(SolvationSpec().to_json()) == SolvationSpec()


def test_the_default_box_is_a_dodecahedron_of_physiological_saline() -> None:
    spec = SolvationSpec()
    assert spec.shape == DODECAHEDRON and spec.box is None and spec.padding == 10.0
    assert (spec.positive, spec.negative) == ("Na+", "Cl-")
    assert spec.ionic_strength == 0.15 and spec.neutralize


@pytest.mark.parametrize(
    "kwargs, says",
    [
        ({"shape": "sphere"}, "No box shape"),
        ({"positive": "Mg+2"}, "No positive ion"),  # addSolvent takes monovalent ions only
        ({"negative": "SO4-2"}, "No negative ion"),
        ({"ionic_strength": -0.1}, "not negative"),
        ({"padding": 0.0}, "Padding is positive"),
        ({"box": (30.0, 30.0)}, "three positive edge lengths"),
        ({"box": (30.0, 0.0, 30.0)}, "three positive edge lengths"),
        ({"box": (30.0, 31.0, 30.0), "shape": CUBE}, "one edge length"),
        ({"box": (30.0, 31.0, 40.0), "shape": HEXAGONAL}, "two sides are one length"),
    ],
)
def test_a_solvation_that_cannot_be_built_is_refused(kwargs, says) -> None:
    with pytest.raises(SpecError, match=says):
        SolvationSpec(**kwargs)


def test_only_monovalent_ions_are_offered() -> None:
    # ``Modeller.addSolvent`` raises on anything else; a divalent counter-ion needs a bonded
    # model of its own in any case (MD_PLAN D6). No I-: no Amber water file templates it.
    assert POSITIVE == ("Na+", "K+", "Li+", "Rb+", "Cs+")
    assert NEGATIVE == ("Cl-", "Br-", "F-")
    assert not [ion for ion in POSITIVE + NEGATIVE if ion.endswith(("2", "3"))]


def test_malformed_saved_solvation_falls_back_rather_than_failing_to_open() -> None:
    d = SolvationSpec()
    assert SolvationSpec.from_json({"shape": "sphere", "positive": "Xe", "padding": "ten"}) == d
    assert SolvationSpec.from_json({"ionic_strength": None, "neutralize": "yes"}) == d
    assert SolvationSpec.from_json({}) == d
    with pytest.raises(SpecError, match="JSON object"):
        SolvationSpec.from_json([1, 2])
    with pytest.raises(SpecError, match="three positive edge lengths"):
        SolvationSpec.from_json({"box": [30.0, 30.0]})


def test_what_was_added_reads_as_a_sentence() -> None:
    added = Solvated(waters=9587, positive=26, negative=34, box=(69.1, 69.1, 69.1))
    assert added.ions == 60
    assert added.words(SolvationSpec()) == "9,587 waters, 26 Na+, 34 Cl-, box 69 × 69 × 69 Å"
    # without the spec the ions are not named, and a count of zero is left out
    assert Solvated(waters=5, positive=2).words() == "5 waters, 2 positive, box 0 × 0 × 0 Å"


def test_what_was_added_survives_a_malformed_reply() -> None:
    assert Solvated.from_json(None) == Solvated()
    assert Solvated.from_json({"waters": -5, "box": [1.0, 2.0]}) == Solvated()
    added = Solvated.from_json({"waters": 3, "positive": 1, "negative": 1,
                                "box": [10.0, 11.0, 12.0]})  # fmt: skip
    assert (added.waters, added.ions, added.box) == (3, 2, (10.0, 11.0, 12.0))


def test_an_older_box_of_edges_reads_as_the_rectangle_it_was_built_as() -> None:
    # before S6, Edges built a rectangular box whatever the shape said
    old = {"box": [40.0, 45.0, 50.0], "shape": "dodecahedron", "padding": 10.0}
    assert SolvationSpec.from_json(old) == SolvationSpec(box=(40.0, 45.0, 50.0),
                                                         shape=RECTANGULAR)  # fmt: skip
    # Align to Box only for the shapes whose edges differ along the axes
    assert not SolvationSpec.from_json({"shape": CUBE, "align": True}).align
