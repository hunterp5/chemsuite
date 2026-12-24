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
"""Alpha spheres grouped into pockets by distance."""

from __future__ import annotations

import numpy as np

from chemsuite.apps.viewer.pockets import cluster
from chemsuite.apps.viewer.pockets.alpha import Spheres


def line(start: float, count: int, step: float = 1.0) -> np.ndarray:
    """*count* sphere centers in a row along x, *step* Å apart, starting at *start*."""
    return np.stack([np.arange(count) * step + start, np.zeros(count), np.zeros(count)], axis=1)


def spheres_of(xyz: np.ndarray, contacts: np.ndarray | None = None) -> Spheres:
    """Spheres at *xyz*, each touching four atoms of its own unless *contacts* says otherwise."""
    if contacts is None:
        contacts = np.arange(len(xyz) * 4).reshape(-1, 4)
    return Spheres(
        xyz=np.asarray(xyz, dtype=float),
        radius=np.full(len(xyz), 4.0),
        contacts=np.asarray(contacts, dtype=np.int64),
        apolar=np.ones(len(xyz), dtype=bool),
    )


# -- by distance ---------------------------------------------------------------------------------
def test_two_clouds_far_apart_are_two_clusters() -> None:
    both = np.concatenate([line(0.0, 5), line(50.0, 5)])
    found = cluster.by_distance(both, 2.5)
    assert len(found) == 2
    assert sorted(len(part) for part in found) == [5, 5]


def test_two_clouds_within_the_joining_distance_are_one() -> None:
    both = np.concatenate([line(0.0, 5), line(6.0, 5)])  # the gap from x=4 to x=6 is 2 Å
    assert len(cluster.by_distance(both, 2.5)) == 1


def test_single_linkage_joins_the_ends_of_a_chain() -> None:
    """Spheres 1 Å apart in a row of 20 are one pocket, though its ends are 19 Å apart."""
    assert len(cluster.by_distance(line(0.0, 20), 2.5)) == 1


def test_one_sphere_is_a_cluster_of_its_own() -> None:
    assert [part.tolist() for part in cluster.by_distance(line(0.0, 1), 2.5)] == [[0]]


def test_no_spheres_give_no_clusters() -> None:
    assert cluster.by_distance(np.zeros((0, 3)), 2.5) == []


# -- the whole grouping ----------------------------------------------------------------------
def test_a_cluster_under_the_floor_is_dropped() -> None:
    both = np.concatenate([line(0.0, 40), line(100.0, 3)])
    found = cluster.pockets_of(spheres_of(both), join=2.5, fewest=35)
    assert len(found) == 1
    assert len(found[0]) == 40


def test_every_cluster_can_be_under_the_floor() -> None:
    found = cluster.pockets_of(spheres_of(line(0.0, 5)), join=2.5, fewest=35)
    assert found == []


def test_pockets_come_back_largest_first() -> None:
    three = np.concatenate([line(0.0, 10), line(100.0, 30), line(200.0, 20)])
    found = cluster.pockets_of(spheres_of(three), join=2.5, fewest=5)
    assert [len(part) for part in found] == [30, 20, 10]


def test_no_spheres_give_no_pockets() -> None:
    assert cluster.pockets_of(Spheres.none(), join=2.5, fewest=1) == []


def test_stop_cancels_the_clustering() -> None:
    class Stopped(Exception):
        pass

    def stop() -> None:
        raise Stopped

    try:
        cluster.pockets_of(spheres_of(line(0.0, 40)), 2.5, 35, stop)
    except Stopped:
        return
    raise AssertionError("stop did not cancel the clustering")


# -- the second pass -------------------------------------------------------------------------
def row(start: float, count: int, z: float) -> np.ndarray:
    """*count* sphere centers along x from *start*, 1 Å apart, at height *z*."""
    xyz = line(start, count)
    xyz[:, 2] = z
    return xyz


def test_two_clusters_facing_each_other_are_joined() -> None:
    """Two rows 2.4 Å apart face each other along their whole length: one pocket."""
    both = np.concatenate([row(0.0, 20, 0.0), row(0.0, 20, 2.4)])
    clusters = cluster.by_distance(both, 1.73)
    assert len(clusters) == 2
    joined = cluster.merge_touching(both, clusters, rejoin=2.5, touches=12)
    assert [len(part) for part in joined] == [40]


def test_clusters_that_only_abut_are_left_apart() -> None:
    """The same two rows, one slid along until they overlap in two places only."""
    both = np.concatenate([row(0.0, 20, 0.0), row(19.0, 20, 2.4)])
    clusters = cluster.by_distance(both, 1.73)
    assert len(clusters) == 2
    assert len(cluster.merge_touching(both, clusters, rejoin=2.5, touches=12)) == 2
    assert len(cluster.merge_touching(both, clusters, rejoin=2.5, touches=1)) == 1


def test_the_second_pass_is_off_at_no_distance() -> None:
    both = np.concatenate([row(0.0, 20, 0.0), row(0.0, 20, 2.4)])
    clusters = cluster.by_distance(both, 1.73)
    assert len(cluster.merge_touching(both, clusters, rejoin=0.0, touches=1)) == 2


def test_two_clusters_above_under_are_left_apart() -> None:
    """*under* joins a piece a waist cut off, never two clusters that both stand on their own."""
    both = np.concatenate([row(0.0, 20, 0.0), row(0.0, 20, 2.4)])
    clusters = cluster.by_distance(both, 1.73)
    assert len(cluster.merge_touching(both, clusters, 2.5, 12, under=20)) == 2
    assert len(cluster.merge_touching(both, clusters, 2.5, 12, under=21)) == 1


def test_a_joined_pocket_holds_its_spheres_in_increasing_order() -> None:
    both = np.concatenate([row(0.0, 20, 0.0), row(0.0, 20, 2.4)])
    joined = cluster.merge_touching(both, cluster.by_distance(both, 1.73), 2.5, 12)
    assert joined[0].tolist() == list(range(40))


def test_the_second_pass_runs_before_the_floor() -> None:
    """Two pieces of 20 spheres are nothing on their own and one pocket together."""
    both = np.concatenate([row(0.0, 20, 0.0), row(0.0, 20, 2.4)])
    spheres = spheres_of(both)
    assert cluster.pockets_of(spheres, join=1.73, fewest=35) == []
    found = cluster.pockets_of(spheres, join=1.73, fewest=35, rejoin=2.5, touches=12, under=50)
    assert [len(part) for part in found] == [40]
