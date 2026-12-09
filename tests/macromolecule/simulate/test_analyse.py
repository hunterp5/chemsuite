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

"""Measuring a trajectory: the rigid drift taken out before anything is called movement.

The one thing these tests exist to hold is that a frame which only *moved* — translated and
turned, as an unrestrained complex does in water — measures as zero. Without the fit, a gate on
"the ligand stayed in the pocket" fails on Brownian motion alone.
"""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.simulate.analyse import (
    POCKET,
    Motion,
    alpha_carbons,
    displacement,
    fitted,
    ligand_heavy,
    motion,
    pocket_heavy,
)
from chemsuite.macromolecule.simulate.spec import Molecule, Residue, SystemSpec


def _turn(angle: float, shift) -> np.ndarray:
    """A rigid motion: a turn about z, then a translation."""
    c, s = np.cos(angle), np.sin(angle)
    out = np.eye(4)
    out[:3, :3] = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]]
    out[:3, 3] = shift
    return out


def _moved(xyz: np.ndarray, angle: float = 0.7, shift=(30.0, -12.0, 4.0)) -> np.ndarray:
    transform = _turn(angle, shift)
    return xyz @ transform[:3, :3].T + transform[:3, 3]


def _points(n: int = 40, seed: int = 0) -> np.ndarray:
    return np.random.default_rng(seed).normal(scale=5.0, size=(n, 3))


def test_a_frame_that_only_moved_measures_as_nothing() -> None:
    start = _points()
    on = np.arange(len(start))
    assert displacement(_moved(start)[None], start, on, on)[0] == pytest.approx(0.0, abs=1e-9)
    # ten frames, each turned further and pushed along: still nothing
    drifting = np.array([_moved(start, 0.3 * i, (3.0 * i, -i, 0.5 * i)) for i in range(10)])
    assert displacement(drifting, start, on, on) == pytest.approx([0.0] * 10, abs=1e-9)


def test_real_movement_is_measured_through_the_drift() -> None:
    start = _points()
    on = np.arange(len(start))
    bent = start.copy()
    bent[7] += np.array([1.0, 0.0, 0.0])  # one atom, one ångström
    straight = displacement(bent[None], start, on, on)[0]
    assert straight == pytest.approx((1.0 / len(start)) ** 0.5, rel=0.05)
    # the same movement, hidden under a rigid motion, measures the same
    assert displacement(_moved(bent)[None], start, on, on)[0] == pytest.approx(straight)


def test_fitting_on_one_part_keeps_another_part_s_movement_visible() -> None:
    # the protein holds still and the ligand slides 2 Å: fitting on the protein must not take
    # that out, which is why the ligand is never fitted on itself
    start = _points(30)
    protein, ligand = np.arange(20), np.arange(20, 30)
    after = start.copy()
    after[ligand] += np.array([2.0, 0.0, 0.0])
    whole = _moved(after)
    assert displacement(whole[None], start, protein, protein)[0] == pytest.approx(0.0, abs=1e-9)
    assert displacement(whole[None], start, ligand, protein)[0] == pytest.approx(2.0)
    # fitted on itself the slide disappears, which is the mistake this guards against
    assert displacement(whole[None], start, ligand, ligand)[0] == pytest.approx(0.0, abs=1e-9)


def test_a_fitted_frame_keeps_its_shape() -> None:
    start = _points(25)
    on = np.arange(25)
    back = fitted(_moved(start), start, on)
    assert np.allclose(back, start, atol=1e-9)

    # the fit is rigid: every internal distance survives it
    def spread(x):
        return np.linalg.norm(x[:, None] - x[None], axis=-1)

    assert np.allclose(spread(back), spread(start), atol=1e-9)


def test_nothing_to_fit_or_measure_gives_no_numbers() -> None:
    start = _points(10)
    nothing = np.array([], dtype=int)
    assert displacement(start[None], start, nothing, np.arange(10)) == ()
    assert displacement(start[None], start, np.arange(10), nothing) == ()


def _system() -> SystemSpec:
    """Two glycines and a three-atom ligand, with a water the measurements must ignore."""
    residues = (
        Residue("GLY", "A", 1, "", "protein", "A/GLY 1", 0, 4),
        Residue("GLY", "A", 2, "", "protein", "A/GLY 2", 4, 4),
        Residue("LIG", "A", 3, "", "molecule", "A/LIG 3", 8, 3),
        Residue("HOH", "A", 4, "", "water", "A/HOH 4", 11, 3),
    )
    return SystemSpec(
        uid=tuple(range(1, 15)),
        element=(7, 6, 6, 8, 7, 6, 6, 8, 6, 6, 8, 8, 1, 1),
        name=("N", "CA", "C", "O", "N", "CA", "C", "O", "C1", "C2", "O1", "O", "H1", "H2"),
        formal=(0,) * 14,
        residues=residues,
        bonds=(),
        molecules=(Molecule(2, "molblock"),),
    )


def test_the_selections_come_from_the_spec() -> None:
    system = _system()
    assert list(alpha_carbons(system)) == [1, 5]  # the two CA, no ligand or water atom
    assert list(ligand_heavy(system)) == [8, 9, 10]  # the ligand's heavy atoms only


def test_the_pocket_is_the_protein_near_the_ligand_at_the_start() -> None:
    system = _system()
    start = np.zeros((14, 3))
    start[:8] = [[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0],
                 [50, 0, 0], [51, 0, 0], [52, 0, 0], [53, 0, 0]]  # fmt: skip
    start[8:11] = [[2, 1, 0], [2, 2, 0], [2, 3, 0]]  # the ligand, beside the first glycine
    start[11:] = [[0, 0, 60], [1, 0, 60], [2, 0, 60]]  # the water, far away
    pocket = pocket_heavy(system, start)
    assert set(pocket) <= {0, 1, 2, 3}  # the near glycine only, never the ligand or the water
    assert len(pocket) == 4
    # the far glycine is outside the shell, and the shell is the one minimisation uses
    assert 4 not in pocket and POCKET == 5.0


def test_a_system_with_no_ligand_has_no_pocket_and_no_ligand_series() -> None:
    system = _system()
    bare = SystemSpec(system.uid, system.element, system.name, system.formal,
                      system.residues, system.bonds)  # fmt: skip
    start = np.zeros((14, 3))
    assert list(ligand_heavy(bare)) == [] and list(pocket_heavy(bare, start)) == []
    found = motion(bare, start[None], start)
    assert found.ligand == () and found.pocket == () and len(found.protein) == 1


def test_a_whole_run_is_measured_in_one_call() -> None:
    system = _system()
    start = np.zeros((14, 3))
    start[:8] = [[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0],
                 [4, 1, 0], [5, 1, 0], [6, 1, 0], [7, 1, 0]]  # fmt: skip
    start[8:11] = [[2, 2, 0], [3, 2, 0], [4, 2, 0]]
    start[11:] = [[0, 0, 40], [1, 0, 40], [2, 0, 40]]
    # frame 1 is the start, only moved; frame 2 has the ligand 1 Å out of the pocket
    gone = start.copy()
    gone[8:11] += np.array([0.0, 1.0, 0.0])
    run = np.array([_moved(start), _moved(gone, 1.1, (-5.0, 7.0, 2.0))])

    found = motion(system, run, start)
    assert found.frames == 2
    assert found.protein[0] == pytest.approx(0.0, abs=1e-9)
    assert found.ligand[0] == pytest.approx(0.0, abs=1e-9)
    assert found.ligand[1] == pytest.approx(1.0, abs=0.2)
    assert found.worst(found.ligand) == pytest.approx(found.ligand[1])
    assert found.last(found.protein) == pytest.approx(found.protein[-1])


def test_an_additive_is_left_out_when_the_ligands_are_named() -> None:
    """Named ligands narrow the ligand and the pocket; a molecule not named, such as a nitrate
    from the crystallization buffer, drifting off counts for nothing."""
    system = _system()
    label = system.residues[system.molecules[0].residue].label
    start = np.zeros((14, 3))
    start[:8] = [[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0],
                 [50, 0, 0], [51, 0, 0], [52, 0, 0], [53, 0, 0]]  # fmt: skip
    start[8:11] = [[2, 1, 0], [2, 2, 0], [2, 3, 0]]
    start[11:] = [[0, 0, 60], [1, 0, 60], [2, 0, 60]]
    assert list(ligand_heavy(system, frozenset({label}))) == [8, 9, 10]
    assert list(ligand_heavy(system, frozenset())) == []
    assert list(pocket_heavy(system, start, frozenset())) == []
    found = motion(system, start[None], start, frozenset())
    assert found.ligand == () and found.pocket == () and len(found.protein) == 1


def test_a_motion_reports_nothing_when_it_holds_nothing() -> None:
    empty = Motion()
    assert empty.frames == 0
    assert empty.last(empty.ligand) is None and empty.worst(empty.protein) is None
    assert Motion(ligand=(0.5, 1.5)).frames == 2
    assert Motion(protein=(1.0, 2.0)).to_json() == {"protein": [1.0, 2.0], "pocket": [],
                                                    "ligand": []}  # fmt: skip
