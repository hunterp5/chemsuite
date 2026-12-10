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

"""A simulation's periodic box drawn as its Wigner-Seitz cell: the shape it was built as."""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.spatial import ConvexHull

from chemsuite.macromolecule.look import cell
from chemsuite.macromolecule.look import mesh as meshes

D = 40.0
CUBE = ((D, 0, 0), (0, D, 0), (0, 0, D))
DODECAHEDRON = ((D, 0, 0), (0, D, 0), (D / 2, D / 2, D * math.sqrt(2) / 2))
OCTAHEDRON = ((D, 0, 0), (D / 3, 2 * math.sqrt(2) * D / 3, 0),
              (-D / 3, math.sqrt(2) * D / 3, math.sqrt(6) * D / 3))  # fmt: skip


@pytest.mark.parametrize(
    ("vectors", "count", "corners"),
    [(CUBE, 12, 8), (DODECAHEDRON, 24, 14), (OCTAHEDRON, 36, 24)],
    ids=["cube", "dodecahedron", "octahedron"],
)
def test_each_shape_is_drawn_as_itself(vectors, count, corners) -> None:
    lines = cell.edges(vectors)
    assert lines.shape == (count, 2, 3)
    points = np.unique(np.round(lines.reshape(-1, 3), 6), axis=0)
    assert len(points) == corners
    # the cell holds the box's volume and is centered on the origin
    assert ConvexHull(points).volume == pytest.approx(abs(np.linalg.det(vectors)), rel=1e-6)
    assert np.allclose(points.mean(axis=0), 0.0, atol=1e-6)


def test_a_cube_has_edges_its_own_length() -> None:
    lengths = np.linalg.norm(cell.edges(CUBE)[:, 1] - cell.edges(CUBE)[:, 0], axis=1)
    assert np.allclose(lengths, D)


def test_the_cell_is_drawn_about_its_center_and_lights_no_atom() -> None:
    turn = np.eye(4)
    turn[:3, :3] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
    turn[:3, 3] = [1.0, 2.0, 3.0]
    mesh, look = cell.drawn(CUBE, np.array([5.0, 0.0, 0.0]), turn)
    assert len(mesh) and (mesh.owner == cell.NO_OWNER).all()
    assert look.shape == (len(mesh), meshes.LOOK_FLOATS)
    middle = mesh.vertices[:, :3].mean(axis=0)
    assert np.allclose(middle, [1.0, 7.0, 3.0], atol=1e-3)  # (5, 0, 0) turned, then moved
    reach = np.abs(mesh.vertices[:, :3] - middle).max()
    assert reach == pytest.approx(D / 2 + cell.EDGE_RADIUS, abs=1e-3)


def test_a_flat_box_draws_nothing() -> None:
    assert cell.edges(((D, 0, 0), (0, D, 0), (0, 0, 0))).shape == (0, 2, 3)
    mesh, look = cell.drawn(((D, 0, 0), (0, D, 0), (0, 0, 0)), np.zeros(3))
    assert not len(mesh) and not len(look)


def test_solid_tubes_join_their_ends() -> None:
    tubes = meshes.tubes(np.zeros((2, 3)), np.array([[3.0, 0, 0], [0, 0, 0]]), 0.2)
    assert len(tubes) and set(tubes.owner) == {0}  # the line with no length is left out
    assert tubes.vertices[:, 0].min() == pytest.approx(0.0)
    assert tubes.vertices[:, 0].max() == pytest.approx(3.0)
