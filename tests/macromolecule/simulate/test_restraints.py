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

"""The chemist's restraints on a run (:mod:`chemsuite.macromolecule.simulate.restraints`):
checked, mapped from uids onto the solvated system's atoms, and kept in a run's record."""

from __future__ import annotations

import pytest

from chemsuite.macromolecule.simulate import restraints
from chemsuite.macromolecule.simulate.restraints import (
    BOND,
    DISTANCE,
    FREEZE,
    FREEZE_K,
    HOLD,
    POSITION,
    RestraintSpec,
    for_run,
)
from chemsuite.macromolecule.simulate.spec import KCAL_PER_A2, SpecError
from chemsuite.macromolecule.simulate.trajectory import ADDED
from chemsuite.macromolecule.workspace import md_restraints


def test_the_workspace_names_the_kinds_as_the_engine_does() -> None:
    assert md_restraints.KINDS == restraints.KINDS


def test_restraints_are_mapped_onto_the_solvated_atoms_in_openmm_units() -> None:
    uids = (7, 3, 9, 4, ADDED, ADDED, ADDED)  # the complex first, then a water
    held = [
        RestraintSpec(HOLD, (9, 3), 10.0),
        RestraintSpec(FREEZE, (4,), 1.0),  # a freeze always holds with FREEZE_K
        RestraintSpec(DISTANCE, (7, 4), 5.0, target=3.0, tolerance=0.5),
    ]
    hold, freeze, distance = for_run(held, uids)
    assert hold.kind == POSITION and hold.atoms == (2, 1) and hold.k == 10.0 * KCAL_PER_A2
    assert freeze.atoms == (3,) and freeze.k == FREEZE_K * KCAL_PER_A2
    assert distance.kind == BOND and distance.atoms == (0, 3)
    assert distance.r0 == pytest.approx(0.3) and distance.tolerance == pytest.approx(0.05)
    assert distance.to_json() == {
        "kind": BOND,
        "atoms": [0, 3],
        "k": 5.0 * KCAL_PER_A2,
        "r0": pytest.approx(0.3),
        "tolerance": pytest.approx(0.05),
    }


def test_an_atom_not_in_the_run_is_refused_by_name() -> None:
    held = RestraintSpec(HOLD, (3, 99), 10.0, label="A/LEU 718")
    with pytest.raises(SpecError, match="Hold A/LEU 718: 1 of its atoms are not in the run"):
        for_run([held], (3, 4))


@pytest.mark.parametrize(
    "kind, uids, k, target",
    [
        ("pull", (1,), 10.0, 0.0),
        (HOLD, (), 10.0, 0.0),
        (DISTANCE, (1, 2, 3), 10.0, 3.0),
        (DISTANCE, (1, 1), 10.0, 3.0),
        (DISTANCE, (1, 2), 10.0, 0.0),
        (HOLD, (1,), 0.0, 0.0),
        (HOLD, (1,), 150.0, 0.0),  # stiffer than a 4 fs step allows
    ],
)
def test_a_restraint_that_cannot_hold_a_run_is_refused(kind, uids, k, target) -> None:
    with pytest.raises(SpecError):
        RestraintSpec(kind, uids, k, target)


def test_a_run_record_keeps_its_restraints() -> None:
    held = [RestraintSpec(FREEZE, (4, 5), 2.0, label="2 atoms"),
            RestraintSpec(DISTANCE, (1, 2), 10.0, 2.9, 0.2)]  # fmt: skip
    saved = restraints.records(held)
    assert saved[0] == {"kind": FREEZE, "uids": [4, 5], "k": FREEZE_K, "label": "2 atoms"}
    back = restraints.from_records([*saved, {"kind": HOLD, "uids": "x"}, 3])  # damage left out
    assert back == [RestraintSpec(FREEZE, (4, 5), FREEZE_K, label="2 atoms"), held[1]]
