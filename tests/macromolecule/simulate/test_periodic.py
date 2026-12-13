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

"""The box a system is built in (S6): each shape's vectors and volume, the padding at every face
of its cell, the turn onto the box's axes, and the complex's nearest image."""

from __future__ import annotations

import math
from functools import cache
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from chemsuite.macromolecule.simulate import periodic
from chemsuite.macromolecule.simulate.solvate import (
    CUBE,
    DODECAHEDRON,
    HEXAGONAL,
    OCTAHEDRON,
    RECTANGULAR,
    SHAPES,
    SolvationSpec,
)
from chemsuite.macromolecule.structure import io

DATA = Path(__file__).resolve().parents[2] / "data" / "protein"

#: each shape's volume for edges (a, b, c) as the shape reads them
VOLUMES = {
    CUBE: lambda a, b, c: a**3,
    DODECAHEDRON: lambda a, b, c: a**3 / math.sqrt(2),
    OCTAHEDRON: lambda a, b, c: 4 * a**3 / (3 * math.sqrt(3)),
    RECTANGULAR: lambda a, b, c: a * b * c,
    HEXAGONAL: lambda a, b, c: math.sqrt(3) / 2 * a**2 * c,
}


@cache
def crambin_xyz() -> np.ndarray:
    return io.read(DATA / "1crn.cif.gz").xyz(0).astype(np.float64)


def elongated() -> np.ndarray:
    """Crambin stretched to three times its length along a slanted axis: a rod."""
    xyz = crambin_xyz() - crambin_xyz().mean(axis=0)
    axis = np.array([1.0, 2.0, 0.5]) / np.linalg.norm([1.0, 2.0, 0.5])
    along = xyz @ axis
    return xyz + 2.0 * along[:, None] * axis


def face_gaps(xyz: np.ndarray, vectors: np.ndarray) -> float:
    """The least distance from an atom to a face of the box's Wigner-Seitz cell about the
    atoms' bounding-box center (where addSolvent puts the complex)."""
    center = (xyz.min(axis=0) + xyz.max(axis=0)) / 2
    shifts = np.array([s for s in np.ndindex(5, 5, 5)]) - 2
    lattice = shifts @ vectors
    lattice = lattice[np.linalg.norm(lattice, axis=1) > 0]
    # a face of the cell halves the way to each lattice point that has one
    unit = lattice / np.linalg.norm(lattice, axis=1)[:, None]
    half = np.linalg.norm(lattice, axis=1) / 2
    return float((half[None] - (xyz - center) @ unit.T).min())


@pytest.mark.parametrize("shape", SHAPES)
def test_each_shapes_volume_matches_its_formula(shape) -> None:
    edges = {CUBE: (50.0,) * 3, DODECAHEDRON: (60.0,) * 3, OCTAHEDRON: (60.0,) * 3,
             RECTANGULAR: (40.0, 50.0, 70.0), HEXAGONAL: (55.0, 55.0, 80.0)}[shape]  # fmt: skip
    vectors = periodic.shape_vectors(shape, edges)
    assert periodic.volume(vectors) == pytest.approx(VOLUMES[shape](*edges), rel=1e-12)
    # OpenMM's reduced form: a along x, b in the xy plane, and each vector short enough
    a, b, c = vectors
    assert a[1] == a[2] == b[2] == 0 and min(a[0], b[1], c[2]) > 0
    assert abs(b[0]) <= a[0] / 2 + 1e-9 and abs(c[0]) <= a[0] / 2 + 1e-9
    assert abs(c[1]) <= b[1] / 2 + 1e-9


@pytest.mark.parametrize("shape", SHAPES)
@pytest.mark.parametrize("aligned", [False, True])
def test_every_atom_is_at_least_the_padding_from_every_face(shape, aligned) -> None:
    xyz = elongated()
    if aligned:
        rotation, center = periodic.aligning(xyz)
        xyz = (xyz - center) @ rotation.T + center
    vectors = periodic.box_for(SolvationSpec(padding=10.0, shape=shape), xyz)
    gap = face_gaps(xyz, vectors)
    assert gap >= 10.0 - 1e-6
    if shape == RECTANGULAR:  # the box is the extent plus the padding each side: no more
        assert gap == pytest.approx(10.0, abs=1e-6)


def test_aligning_shrinks_a_rectangular_box_and_puts_the_long_axis_on_z() -> None:
    xyz = elongated()
    rotation, center = periodic.aligning(xyz)
    assert np.linalg.det(rotation) == pytest.approx(1.0)  # a turn, not a mirror
    turned = (xyz - center) @ rotation.T + center
    extent = np.ptp(turned, axis=0)
    assert extent[2] == extent.max()
    plain = periodic.box_for(SolvationSpec(shape=RECTANGULAR), xyz)
    aligned = periodic.box_for(SolvationSpec(shape=RECTANGULAR), turned)
    assert periodic.volume(aligned) < 0.7 * periodic.volume(plain)
    # the turn keeps every distance
    np.testing.assert_allclose(np.linalg.norm(turned - turned[0], axis=1),
                               np.linalg.norm(xyz - xyz[0], axis=1), atol=1e-9)  # fmt: skip


def test_the_nearest_image_is_the_closest_pair_across_one_box() -> None:
    xyz = crambin_xyz()
    for shape in SHAPES:
        vectors = periodic.box_for(SolvationSpec(padding=10.0, shape=shape), xyz)
        near = periodic.nearest_image_distance(xyz, vectors)
        # padding at every face leaves at least twice the padding to the next image
        assert near >= 20.0 - 1e-6
        brute = min(
            float(np.linalg.norm(xyz[:, None] - (xyz + np.array(s) @ vectors)[None],
                                 axis=2).min())
            for s in np.ndindex(3, 3, 3) if s != (1, 1, 1)
            for s in [tuple(v - 1 for v in s)]
        )  # fmt: skip
        assert near == pytest.approx(brute, abs=1e-9)


def test_a_box_of_edges_is_the_shapes_own() -> None:
    xyz = Rotation.from_euler("xyz", [10, 20, 30], degrees=True).apply(crambin_xyz())
    spec = SolvationSpec(box=(60.0, 60.0, 90.0), shape=HEXAGONAL)
    vectors = periodic.box_for(spec, xyz)
    np.testing.assert_allclose(vectors[1], [30.0, 60.0 * math.sqrt(3) / 2, 0.0])
    assert vectors[2, 2] == 90.0
