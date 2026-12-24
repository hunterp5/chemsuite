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
"""What a split plot's panes draw and share (no Qt)."""

from __future__ import annotations

import numpy as np

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.data import categories
from chemsuite.apps.table.plotdata.facets import facets, grid_shape, shared_range
from chemsuite.apps.table.plotdata.stats import density_edges, density_grid, unit_scale


def table_of(**columns: list[str]) -> tuple[Table, np.ndarray]:
    table = Table()
    table.add_rows(columns, undoable=False)
    return table, table.oids.copy()


def test_panes_are_in_natural_order_with_other_and_blank_last() -> None:
    names = ["Assay 10"] * 3 + ["assay 2"] * 3 + ["Assay 1"] * 2 + ["rare"] + [""] * 5
    table, oids = table_of(A=names)
    found = facets(table, "A", oids, 3)
    assert [f.label for f in found] == ["Assay 1", "assay 2", "Assay 10", "Other", "(blank)"]
    assert [len(f.oids) for f in found] == [2, 3, 3, 1, 5]
    assert sorted(np.concatenate([f.oids for f in found])) == sorted(oids)
    without = facets(table, "A", oids, 3, rest=False)
    assert [f.label for f in without] == ["Assay 1", "assay 2", "Assay 10", "(blank)"]
    assert facets(table, "A", oids[:0], 3) == []


def test_a_value_named_other_is_a_pane_like_any() -> None:
    table, oids = table_of(A=["Other"] * 3 + ["Zinc"] * 2)
    assert [f.label for f in facets(table, "A", oids, 5)] == ["Other", "Zinc"]


def test_the_grid_follows_the_shape_of_the_pane() -> None:
    assert grid_shape(0, 100, 100) == (0, 0)
    assert grid_shape(1, 800, 600) == (1, 1)
    assert grid_shape(3, 1500, 300) == (1, 3)
    assert grid_shape(3, 250, 900) == (3, 1)
    assert grid_shape(12, 1000, 600) == (3, 4)
    for n in range(1, 27):
        rows, columns = grid_shape(n, 640, 480)
        assert (rows - 1) * columns < n <= rows * columns


def test_a_shared_range_covers_every_pane_that_drew() -> None:
    assert shared_range([None, None]) is None
    lo, hi = shared_range([(0.0, 5.0), None, (2.0, 10.0)])
    assert lo < 0 and hi > 10
    assert shared_range([(3.0, 3.0)]) == (2.5, 3.5)


def test_a_part_of_the_rows_keeps_the_codes_of_the_whole() -> None:
    table, oids = table_of(A=["x"] * 5 + ["y"] * 2 + ["z"], B=["1"] * 5 + ["2"] * 3)
    part = oids[5:][::-1]  # y, y, z: alone, y would be the most frequent and get x's color
    cats = categories(table, "A", part, among=oids)
    assert [cats.labels[c] for c in cats.codes] == ["z", "y", "y"]
    assert cats.labels == ["x", "y", "z"] and cats.counts == [5, 2, 1]


def test_parts_share_density_cells_and_spoke_ranges() -> None:
    rng = np.random.default_rng(1)
    x, y = rng.normal(size=200), rng.normal(size=200)
    edges = density_edges(x, y, None)
    parts = [density_grid(x[s], y[s], None, edges) for s in (slice(0, 50), slice(50, None))]
    whole = density_grid(x, y)
    assert (parts[0].counts + parts[1].counts == whole.counts).all()
    scaled, lows, highs = unit_scale([np.array([5.0])], [np.array([0.0, 5.0, 10.0])])
    assert scaled[0, 0] == 0.5 and (lows[0], highs[0]) == (0.0, 10.0)
