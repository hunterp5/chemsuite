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

"""A run's nonbonded settings: the defaults are what every run used before they could be set."""

from __future__ import annotations

import pytest

from chemsuite.macromolecule.simulate.nonbonded import (
    ALLBONDS,
    CONSTRAINT_TITLES,
    CONSTRAINTS,
    HBONDS,
    NONE,
    NonbondedSpec,
)
from chemsuite.macromolecule.simulate.spec import SpecError


def test_the_defaults_are_pme_at_10_angstroms_with_bonds_to_hydrogen_held() -> None:
    d = NonbondedSpec()
    assert (d.cutoff, d.ewald_tolerance, d.constraints, d.rigid_water) == (10.0, 5e-4, HBONDS, True)
    assert d.constrains_hydrogens and not NonbondedSpec(constraints=NONE).constrains_hydrogens
    assert set(CONSTRAINT_TITLES) == set(CONSTRAINTS)


def test_settings_round_trip_and_anything_unknown_takes_its_default() -> None:
    chosen = NonbondedSpec(12.0, 1e-5, ALLBONDS, False)
    assert NonbondedSpec.from_json(chosen.to_json()) == chosen
    assert NonbondedSpec.from_json(None) == NonbondedSpec()
    assert NonbondedSpec.from_json({"cutoff": "far", "constraints": "x", "rigid_water": 1}) == (
        NonbondedSpec()
    )


@pytest.mark.parametrize(
    ("kwargs", "says"),
    [
        ({"cutoff": 6.0}, "between 7 and 16"),
        ({"cutoff": 20.0}, "between 7 and 16"),
        ({"ewald_tolerance": 0.1}, "Ewald tolerance"),
        ({"constraints": "bonds"}, "No constraints"),
    ],
)
def test_settings_that_cannot_build_a_system_are_refused(kwargs, says) -> None:
    with pytest.raises(SpecError, match=says):
        NonbondedSpec(**kwargs)
