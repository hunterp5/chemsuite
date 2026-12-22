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

"""Torsion collars drawn in the protein view."""

from __future__ import annotations

import numpy as np

from chemsuite.apps.viewer.look.collars import (
    NO_OWNER,
    STRENGTH_LENGTH,
    STRENGTH_SHARE,
    collars,
    cylinders,
    drawn,
    strength_collars,
)
from chemsuite.chem.molview.collars import PICKED, SPAN


def test_a_collar_covers_the_middle_of_its_bond_wider_than_the_bond() -> None:
    a = np.zeros((2, 3))
    b = np.array([[1.5, 0.0, 0.0], [0.0, 1.5, 0.0]])
    starts, ends, radii = collars(a, b, np.array([0.15, 0.06]))
    assert np.allclose(np.linalg.norm(ends - starts, axis=1), 1.5 * SPAN)
    assert np.allclose((starts + ends) / 2, (a + b) / 2)
    assert (radii > [0.15, 0.06]).all() and radii[0] > radii[1]
    _, _, wider = collars(a, b, np.array([0.15, 0.06]), picked=1)
    assert np.isclose(wider[1], radii[1] * PICKED) and wider[0] == radii[0]


def test_a_collar_is_a_closed_cylinder_facing_out() -> None:
    made = cylinders(np.zeros((1, 3)), np.array([[0.0, 0.0, 1.0]]), np.array([0.3]))
    p, t = made.positions.astype(float), made.triangles.astype(int)
    facing = np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]])
    normals = made.normals[t].mean(axis=1)
    assert ((facing * normals).sum(axis=1) > 0).all()
    assert np.isclose(p[:, 2].min(), 0.0) and np.isclose(p[:, 2].max(), 1.0)
    caps = np.abs(made.normals[:, 2]) > 0.99  # each end is closed by a cap
    assert caps.sum() > 0 and set(np.round(p[caps, 2], 6)) == {0.0, 1.0}


def test_the_drawn_collars_own_no_atom_and_take_their_colors() -> None:
    starts = np.zeros((2, 3))
    ends = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])  # the second has no length
    mesh, look = drawn(starts, ends, np.array([0.3, 0.3]), [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0)])
    assert len(mesh) and (mesh.owner == NO_OWNER).all()
    assert np.allclose(look[:, :4], [1.0, 0.0, 0.0, 1.0]) and (look[:, 4] == 0).all()
    empty, none = drawn(np.zeros((0, 3)), np.zeros((0, 3)), np.zeros(0), [])
    assert not len(empty) and none.shape == (0, 5)


def test_a_stronger_interaction_wears_a_longer_collar_on_its_lines_middle() -> None:
    starts = np.zeros((4, 3))
    ends = np.array([[4.0, 0, 0], [4.0, 0, 0], [4.0, 0, 0], [1.0, 0, 0]])
    a, b, radii = strength_collars(starts, ends, np.array([1.0, 0.5, 0.0, 1.0]))
    length = np.linalg.norm(b - a, axis=1)
    assert np.allclose(length[:3], [STRENGTH_LENGTH, STRENGTH_LENGTH / 2, 0.0])
    # never more than part of a short line, so its dashes still read as a line
    assert np.isclose(length[3], STRENGTH_SHARE) and STRENGTH_SHARE < 0.5
    assert np.allclose((a + b) / 2, (starts + ends) / 2) and (radii > 0).all()
    assert len(np.unique(cylinders(a, b, radii).owner)) == 3  # strength 0: no collar
