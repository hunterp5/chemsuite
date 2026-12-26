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
"""Labels beside points: none over another, or over a point."""

from __future__ import annotations

import numpy as np

from chemsuite.apps.table.plotdata.label_places import MOST, place_labels

SIZE = (30.0, 12.0)


def overlap(a, b) -> bool:
    return a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]


def boxes(places) -> list[tuple[float, float, float, float]]:
    return [(p.left, p.top, p.left + SIZE[0], p.top + SIZE[1]) for p in places]


def test_nothing_overlaps_in_a_crowd() -> None:
    rng = np.random.default_rng(0)
    x, y = rng.uniform(0, 900, 600), rng.uniform(0, 600, 600)
    radius = rng.uniform(2, 9, 600)
    places = place_labels(x, y, radius, np.arange(600), lambda i: SIZE, 900, 600)
    found = boxes(places)
    assert 30 < len(found) < 600 and len({p.index for p in places}) == len(places)
    for i, box in enumerate(found):
        assert box[0] >= 0 and box[1] >= 0 and box[2] <= 900 and box[3] <= 600
        assert not any(overlap(box, other) for other in found[:i])
        near_x = np.clip(x, box[0], box[2]) - x
        near_y = np.clip(y, box[1], box[3]) - y
        assert (np.hypot(near_x, near_y) >= radius).all()  # its own point included


def test_the_first_in_order_win() -> None:
    x, y = np.array([50.0, 58.0]), np.array([50.0, 50.0])
    crowded = [(0.0, 0.0, 100.0, 40.0), (0.0, 60.0, 100.0, 100.0), (0.0, 0.0, 45.0, 100.0)]
    size = (30.0, 9.0)  # room at the right of both, for one
    for order in ([0, 1], [1, 0]):
        places = place_labels(x, y, np.full(2, 3.0), order, lambda i: size, 100, 100, crowded)
        assert [p.index for p in places] == [1]  # 1 stands in 0's way
    apart = np.array([50.0, 50.0]), np.array([45.0, 54.0])
    for order in ([0, 1], [1, 0]):
        places = place_labels(*apart, np.full(2, 1.0), order, lambda i: size, 100, 100, crowded)
        assert places[0].index == order[0]


def test_points_out_of_view_or_blank_have_none() -> None:
    x = np.array([-5.0, 50, np.nan, 200])
    places = place_labels(x, np.full(4, 50.0), np.full(4, 3.0), range(4), lambda i: SIZE, 100, 100)
    assert [p.index for p in places] == [1]
    assert place_labels(x, x, x, range(4), lambda i: SIZE, 0, 0) == []


def test_at_most_so_many() -> None:
    x, y = (
        a.ravel().astype(float)
        for a in np.meshgrid(np.arange(20, 4000, 80), np.arange(20, 900, 40))
    )
    places = place_labels(x, y, np.full(len(x), 3.0), range(len(x)), lambda i: SIZE, 4000, 900)
    assert len(places) == MOST < len(x)


def test_the_outliers_of_a_dense_cloud_are_found() -> None:
    rng = np.random.default_rng(2)
    x, y = rng.normal(300, 20, 20_000), rng.normal(300, 20, 20_000)
    x[-1], y[-1] = 80, 80  # last in order, and alone
    places = place_labels(x, y, np.full(len(x), 3.0), range(len(x)), lambda i: SIZE, 600, 600)
    assert len(x) - 1 in {p.index for p in places}
