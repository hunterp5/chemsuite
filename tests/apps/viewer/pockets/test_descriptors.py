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
"""What a pocket measures: the volume of its spheres, how apolar it is, how tightly packed."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.pockets import descriptors

SAMPLES, SEED = 200_000, 7


def test_one_sphere_has_the_volume_of_a_ball() -> None:
    found = descriptors.volume(np.zeros((1, 3)), np.array([3.0]), SAMPLES, SEED)
    assert found == pytest.approx(4 / 3 * np.pi * 27, rel=0.02)


def test_two_spheres_far_apart_add_up() -> None:
    xyz = np.array([[0.0, 0, 0], [40, 0, 0]])
    found = descriptors.volume(xyz, np.array([3.0, 3.0]), SAMPLES, SEED)
    assert found == pytest.approx(2 * 4 / 3 * np.pi * 27, rel=0.05)


def test_two_spheres_on_each_other_count_once() -> None:
    """The union of a sphere with itself is the sphere: overlap is not counted twice."""
    xyz = np.zeros((2, 3))
    found = descriptors.volume(xyz, np.array([3.0, 3.0]), SAMPLES, SEED)
    assert found == pytest.approx(4 / 3 * np.pi * 27, rel=0.02)


def test_the_volume_is_the_same_on_two_runs() -> None:
    xyz, radii = np.array([[0.0, 0, 0], [2, 0, 0]]), np.array([3.0, 3.0])
    first = descriptors.volume(xyz, radii, 5_000, SEED)
    assert first == descriptors.volume(xyz, radii, 5_000, SEED)


def test_no_spheres_have_no_volume() -> None:
    assert descriptors.volume(np.zeros((0, 3)), np.zeros(0), SAMPLES, SEED) == 0.0


def test_the_hydrophobic_density_counts_the_spheres_each_one_overlaps() -> None:
    """Four apolar spheres of radius 3.5 Å, 1 Å apart in a row: every pair overlaps, so each
    sphere counts the other three."""
    xyz = np.stack([np.arange(4.0), np.zeros(4), np.zeros(4)], axis=1)
    found = descriptors.hydrophobic_density(xyz, np.full(4, 3.5), np.ones(4, dtype=bool))
    assert found == pytest.approx(3.0)


def test_spheres_that_do_not_reach_each_other_are_not_counted() -> None:
    """The same row, with radii too small to span the 1 Å between the far pair: each end sphere
    overlaps one neighbor, each middle one two."""
    xyz = np.stack([np.arange(4.0), np.zeros(4), np.zeros(4)], axis=1)
    found = descriptors.hydrophobic_density(xyz, np.full(4, 0.75), np.ones(4, dtype=bool))
    assert found == pytest.approx((1 + 2 + 2 + 1) / 4)


def test_polar_spheres_do_not_count_toward_the_density() -> None:
    xyz = np.stack([np.arange(4.0), np.zeros(4), np.zeros(4)], axis=1)
    apolar = np.array([True, True, False, False])
    assert descriptors.hydrophobic_density(xyz, np.full(4, 3.5), apolar) == pytest.approx(1.0)


def test_spheres_too_far_apart_to_overlap_are_not_neighbors() -> None:
    xyz = np.array([[0.0, 0, 0], [100, 0, 0]])
    radius = np.full(2, 6.0)
    assert descriptors.hydrophobic_density(xyz, radius, np.ones(2, bool)) == pytest.approx(0.0)


def test_one_apolar_sphere_has_no_density() -> None:
    xyz, radius = np.zeros((1, 3)), np.full(1, 3.5)
    assert descriptors.hydrophobic_density(xyz, radius, np.ones(1, dtype=bool)) == 0.0


def test_a_pocket_with_no_apolar_sphere_has_no_density() -> None:
    xyz = np.stack([np.arange(4.0), np.zeros(4), np.zeros(4)], axis=1)
    assert descriptors.hydrophobic_density(xyz, np.full(4, 3.5), np.zeros(4, dtype=bool)) == 0.0


def test_every_descriptor_is_measured() -> None:
    xyz = np.stack([np.arange(4.0), np.zeros(4), np.zeros(4)], axis=1)
    found = descriptors.measure(xyz, np.full(4, 3.5), np.array([1, 1, 0, 0], bool), 20_000, SEED)
    assert found["spheres"] == 4.0
    assert found["apolar_spheres"] == 2.0
    assert found["apolar_share"] == pytest.approx(0.5)
    assert found["mean_radius"] == pytest.approx(3.5)
    assert found["radius_sd"] == pytest.approx(0.0)
    assert found["volume"] > 0.0
    assert found["hydrophobic_density"] == pytest.approx(1.0)


def test_a_pocket_of_no_spheres_measures_zero() -> None:
    found = descriptors.measure(np.zeros((0, 3)), np.zeros(0), np.zeros(0, bool), 100, SEED)
    assert set(found) == {
        "spheres",
        "apolar_spheres",
        "apolar_share",
        "mean_radius",
        "radius_sd",
        "volume",
        "hydrophobic_density",
    }
    assert all(value == 0.0 for value in found.values())
