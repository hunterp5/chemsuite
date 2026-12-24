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
"""The alpha spheres: the circumspheres themselves and which of them are kept."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.pockets import alpha

#: a cube's corners: enough points for a tessellation, in general position once jittered
CUBE = np.array(
    [[0, 0, 0], [4, 0, 0], [0, 4, 0], [0, 0, 4], [4, 4, 0], [4, 0, 4], [0, 4, 4], [4, 4, 4]],
    dtype=float,
)


def test_the_circumsphere_of_a_right_tetrahedron_is_known_by_hand() -> None:
    """The corner of a cube of side 2: the circumsphere is the cube's own, centered at (1, 1, 1)
    with radius √3."""
    points = np.array([[0.0, 0, 0], [2, 0, 0], [0, 2, 0], [0, 0, 2]])
    centers, radii = alpha.circumspheres(points, np.array([[0, 1, 2, 3]]))
    assert centers[0] == pytest.approx([1.0, 1.0, 1.0])
    assert radii[0] == pytest.approx(np.sqrt(3.0))


def test_a_regular_tetrahedron_has_its_textbook_radius() -> None:
    """For edge a, the circumradius is a√6/4."""
    a = 3.0
    points = np.array([[1.0, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) * a / (2 * np.sqrt(2))
    centers, radii = alpha.circumspheres(points, np.array([[0, 1, 2, 3]]))
    assert centers[0] == pytest.approx([0.0, 0.0, 0.0], abs=1e-9)
    assert radii[0] == pytest.approx(a * np.sqrt(6) / 4)


def test_a_flat_tetrahedron_is_dropped_not_solved() -> None:
    """Four coplanar points have no circumsphere: NaN, never a huge or a clamped radius."""
    points = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]])
    centers, radii = alpha.circumspheres(points, np.array([[0, 1, 2, 3]]))
    assert np.isnan(radii[0])
    assert np.isnan(centers[0]).all()


def test_flat_and_solid_tetrahedra_are_told_apart_in_one_call() -> None:
    points = np.array([[0.0, 0, 0], [2, 0, 0], [0, 2, 0], [1, 1, 0], [0, 0, 2]])
    _, radii = alpha.circumspheres(points, np.array([[0, 1, 2, 3], [0, 1, 2, 4]]))
    assert np.isnan(radii[0])
    assert radii[1] == pytest.approx(np.sqrt(3.0))


def test_too_few_atoms_have_no_tessellation() -> None:
    assert len(alpha.tessellate(CUBE[:4])) == 0


def test_coplanar_atoms_have_no_tessellation() -> None:
    flat = np.array([[0.0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [1, 1, 0], [2, 1, 0]])
    assert len(alpha.tessellate(flat)) == 0


def test_a_cube_tessellates() -> None:
    cells = alpha.tessellate(CUBE)
    assert len(cells) >= 5  # a cube is five or six tetrahedra, as Qhull cuts it
    assert cells.shape[1] == 4


def test_only_the_spheres_within_the_bounds_are_kept() -> None:
    """The cube of side 4 gives circumspheres of √3·2 ≈ 3.46 Å; bounds either side of that
    keep them or drop them."""
    elements = np.full(len(CUBE), 6, dtype=np.uint8)
    kept = alpha.alpha_spheres(CUBE, elements, 3.0, 6.0)
    assert len(kept) > 0
    assert ((kept.radius >= 3.0) & (kept.radius <= 6.0)).all()
    assert len(alpha.alpha_spheres(CUBE, elements, 0.1, 1.0)) == 0
    assert len(alpha.alpha_spheres(CUBE, elements, 10.0, 20.0)) == 0


def test_a_sphere_is_apolar_with_three_of_its_four_contacts() -> None:
    """Three apolar contact atoms are enough, which is the rule fpocket's own apolar
    proportions are reproduced by (`docs/pockets/p3-review.md`)."""
    elements = np.full(len(CUBE), 6, dtype=np.uint8)
    assert alpha.alpha_spheres(CUBE, elements, 3.0, 6.0).apolar.all()
    elements[0] = 7  # one nitrogen: a sphere touching it still has three carbons
    spheres = alpha.alpha_spheres(CUBE, elements, 3.0, 6.0)
    assert spheres.apolar.all()


def test_a_sphere_with_two_polar_contacts_is_not_apolar() -> None:
    elements = np.full(len(CUBE), 6, dtype=np.uint8)
    elements[0] = elements[1] = 7
    spheres = alpha.alpha_spheres(CUBE, elements, 3.0, 6.0)
    both = (spheres.contacts == 0).any(axis=1) & (spheres.contacts == 1).any(axis=1)
    assert not spheres.apolar[both].any()
    assert spheres.apolar[~both].all(), "one nitrogen of four still counts as apolar"


def test_sulfur_counts_as_apolar() -> None:
    elements = np.full(len(CUBE), 16, dtype=np.uint8)
    assert alpha.alpha_spheres(CUBE, elements, 3.0, 6.0).apolar.all()


def test_every_sphere_names_the_four_atoms_it_touches() -> None:
    elements = np.full(len(CUBE), 6, dtype=np.uint8)
    spheres = alpha.alpha_spheres(CUBE, elements, 3.0, 6.0)
    assert spheres.contacts.shape == (len(spheres), 4)
    assert spheres.contacts.min() >= 0
    assert spheres.contacts.max() < len(CUBE)
    # the defining property: the sphere through four atoms holds no fifth
    for center, radius, touching in zip(spheres.xyz, spheres.radius, spheres.contacts, strict=True):
        others = np.setdiff1d(np.arange(len(CUBE)), touching)
        assert (np.linalg.norm(CUBE[others] - center, axis=1) > radius - 1e-9).all()


def test_an_element_for_every_atom_is_required() -> None:
    with pytest.raises(ValueError, match="element"):
        alpha.alpha_spheres(CUBE, np.full(3, 6, dtype=np.uint8), 3.0, 6.0)


def test_stop_cancels_the_search() -> None:
    class Stopped(Exception):
        pass

    def stop() -> None:
        raise Stopped

    with pytest.raises(Stopped):
        alpha.alpha_spheres(CUBE, np.full(len(CUBE), 6, dtype=np.uint8), 3.0, 6.0, stop)
