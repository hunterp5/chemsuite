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
"""The exact boundary of a union of spheres, against shapes whose answer is known."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.look import exact

PROBE = 1.4
CARBON = 1.7
#: two carbons this far apart: near enough that a water cannot pass between them
APART = 3.6
#: their solvent-accessible spheres meet in a circle halfway between, of this radius
GROWN = CARBON + PROBE
RING = float(np.sqrt(GROWN**2 - (APART / 2) ** 2))
#: so the molecular surface pinches to this, the probe's radius inside that circle
WAIST = RING - PROBE


def _pair(radius: float = GROWN) -> exact.Spheres:
    return exact.Spheres(np.array([[0.0, 0, 0], [APART, 0, 0]]), np.array([radius, radius]))


def test_one_sphere_is_its_own_answer_inside_and_out() -> None:
    lone = exact.Spheres(np.array([[1.0, 2.0, 3.0]]), np.array([2.0]))
    points = np.array([[1.0, 2.0, 4.5], [1.0, 2.0, 6.0], [1.0, 2.0, 3.0]])
    signed, foot = lone.distance(points)
    assert signed[0] == pytest.approx(0.5)  # 1.5 out from the center, so 0.5 in from the skin
    assert signed[1] == pytest.approx(-1.0)  # outside: negative
    assert foot[0] == pytest.approx([1.0, 2.0, 5.0])
    assert foot[1] == pytest.approx([1.0, 2.0, 5.0])
    assert not np.isfinite(signed[2])  # the center is further than the default bound


def test_two_spheres_meet_in_a_circle_and_the_distance_to_it_is_the_closed_form() -> None:
    pair = _pair()
    # a ring of points around the axis, in the plane where the two spheres meet
    turn = np.linspace(0, 2 * np.pi, 37)[:-1]
    out = np.linspace(0.2, 2.0, 10)
    radius = (RING - out)[:, None]
    points = np.stack(
        [np.full((10, 36), APART / 2), radius * np.cos(turn), radius * np.sin(turn)], axis=2
    ).reshape(-1, 3)
    signed, foot = pair.distance(points)
    assert signed == pytest.approx(np.repeat(out, 36), abs=1e-9)
    assert np.linalg.norm(foot[:, 1:], axis=1) == pytest.approx(RING, abs=1e-9)
    assert foot[:, 0] == pytest.approx(APART / 2, abs=1e-9)


def test_a_point_out_of_reach_has_no_answer() -> None:
    signed, foot = _pair().distance(np.array([[APART / 2, 0.0, 40.0]]), bound=3.0)
    assert not np.isfinite(signed[0]) and np.isnan(foot[0]).all()


@pytest.mark.parametrize("depth", [0.0, PROBE])
def test_every_point_is_placed_on_the_surface_with_its_true_normal(depth: float) -> None:
    """Points scattered around two atoms land on the surface, whichever side they start."""
    centers = np.array([[0.0, 0, 0], [APART, 0, 0]])
    radii = np.array([GROWN, GROWN])
    rng = np.random.default_rng(0)
    points = rng.uniform((-1.0, -3, -3), (APART + 1.0, 3, 3), (4000, 3))
    out, normals = exact.project(points, centers, radii, depth, 1.5)
    placed = (normals != 0).any(axis=1)
    assert placed.mean() > 0.5
    out, normals = out[placed], normals[placed]
    # on the surface: the probe's radius inside the grown spheres, or on them when depth is 0
    inside = exact.Spheres(centers, radii).distance(out, depth + 1.0)[0]
    assert inside == pytest.approx(depth, abs=1e-6)
    assert np.linalg.norm(normals, axis=1) == pytest.approx(1.0)
    # a normal points away from the solid: a short step along it is less deeply inside. On a
    # crease the step is partly along the other sphere, so it buys less than its own length.
    stepped = exact.Spheres(centers, radii).distance(out + 1e-3 * normals, depth + 1.0)[0]
    assert (stepped < inside - 1e-5).all()


def test_the_molecular_surface_pinches_to_the_waist_the_closed_form_gives() -> None:
    """The reentrant part: a vertex in the cleft lands on the saddle, not on an atom.

    It is the crease where the two grown spheres meet that gives the saddle, and the spheres
    themselves give the wrong answer there, so this is what the normal must be read from.
    """
    centers = np.array([[0.0, 0, 0], [APART, 0, 0]])
    radii = np.array([GROWN, GROWN])
    cleft = np.array([[APART / 2, y, 0.0] for y in (0.8, 1.0, 1.3, 1.6)])
    out, normals = exact.project(cleft, centers, radii, PROBE, 1.5)
    assert out[:, 0] == pytest.approx(APART / 2, abs=1e-9)  # it stays in the midplane
    assert out[:, 1] == pytest.approx(WAIST, abs=1e-6)
    assert normals == pytest.approx(np.tile([0.0, 1.0, 0.0], (4, 1)), abs=1e-9)


def test_a_sphere_buried_in_another_shapes_nothing() -> None:
    swallowed = exact.Spheres(np.array([[0.0, 0, 0], [0.1, 0, 0]]), np.array([3.0, 1.0]))
    signed, foot = swallowed.distance(np.array([[0.0, 0, 2.5]]))
    assert signed[0] == pytest.approx(0.5)  # the big sphere's skin, not the small one's
    assert foot[0] == pytest.approx([0.0, 0, 3.0])
