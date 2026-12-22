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
"""The heatmap's matrix: per-column scaling with blanks kept, rows with no value left out, and
the leaf order and dendrogram of scipy's hierarchical clustering."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.cluster.hierarchy import leaves_list, linkage

from chemsuite.apps.table.plotting import heatmap
from chemsuite.apps.table.plotting.heatmap import heat_matrix, scale

NAN = np.nan


def test_each_scaling_works_per_column_and_keeps_blanks() -> None:
    raw = np.array([[1.0, 10.0], [2.0, NAN], [3.0, 30.0], [4.0, 30.0]])
    assert np.array_equal(scale(raw, "none"), raw, equal_nan=True)
    z = scale(raw, "zscore")
    assert np.isnan(z[1, 1])
    assert np.nanmean(z, axis=0) == pytest.approx([0, 0], abs=1e-12)
    assert np.nanstd(z, axis=0) == pytest.approx([1, 1])
    m = scale(raw, "minmax")
    assert m[:, 0] == pytest.approx([0, 1 / 3, 2 / 3, 1])
    assert m[0, 1] == 0 and m[2, 1] == 1
    r = scale(raw, "robust")
    assert r[:, 0] == pytest.approx((raw[:, 0] - 2.5) / 1.5)  # median 2.5, IQR 1.5
    with pytest.raises(ValueError):
        scale(raw, "log")


def test_a_column_with_no_spread_is_flat_not_divided_by_zero() -> None:
    raw = np.array([[5.0, 1.0], [5.0, 2.0], [NAN, 3.0]])
    assert scale(raw, "zscore")[:2, 0] == pytest.approx([0, 0])
    assert scale(raw, "minmax")[:2, 0] == pytest.approx([0.5, 0.5])
    assert np.isnan(scale(raw, "zscore")[2, 0])


def test_rows_with_no_value_are_left_out_and_counted() -> None:
    m = heat_matrix(np.array([7, 8, 9]), ["a", "b"], [np.array([1.0, NAN, 3.0])] * 2)
    assert m.oids.tolist() == [7, 9] and m.left_out == 1
    assert m.columns == ("a", "b") and m.row_tree is None


def test_clustering_orders_rows_and_columns_as_scipy_does() -> None:
    rng = np.random.default_rng(3)
    x = rng.normal(size=(30, 5))
    names = [f"c{i}" for i in range(5)]
    m = heat_matrix(np.arange(30) + 100, names, list(x.T), cluster="both", linkage="ward")
    rows = leaves_list(linkage(x, "ward"))
    assert m.oids.tolist() == (rows + 100).tolist()
    columns = leaves_list(linkage(x[rows].T, "ward"))
    assert m.columns == tuple(names[i] for i in columns)
    assert np.array_equal(m.raw, x[rows][:, columns])
    # a merge per pair of leaves, the leaves at 0 … n-1 and the root at height 1
    assert m.row_tree.segments.shape == (29, 2, 4)
    assert m.row_tree.segments[:, 0].min() >= 0 and m.row_tree.segments[:, 0].max() <= 29
    assert m.row_tree.segments[:, 1].max() == pytest.approx(1.0)
    assert m.column_tree.segments.shape == (4, 2, 4)


def test_blanks_are_filled_for_clustering_only() -> None:
    a = np.array([1.0, 1.1, 9.0, NAN])
    b = np.array([1.0, 1.0, 9.0, 9.2])
    m = heat_matrix(np.arange(4), ["a", "b"], [a, b], cluster="rows")
    assert m.filled == 1
    assert np.isnan(m.raw).sum() == 1 and np.isnan(m.shown).sum() == 1


def test_too_many_rows_keep_their_order_and_columns_still_cluster(monkeypatch) -> None:
    monkeypatch.setattr(heatmap, "MAX_CLUSTERED_ROWS", 5)
    rng = np.random.default_rng(1)
    x = rng.normal(size=(6, 3))
    m = heat_matrix(np.arange(6), ["a", "b", "c"], list(x.T), cluster="both")
    assert m.too_many_rows and m.row_tree is None
    assert m.oids.tolist() == list(range(6)) and m.column_tree is not None


def test_no_columns_give_an_empty_matrix() -> None:
    m = heat_matrix(np.arange(3), [], [])
    assert m.raw.shape == (0, 0) and not len(m.oids)


def test_a_correlation_matrix_is_ordered_by_the_strength_of_r_of_either_sign() -> None:
    from chemsuite.apps.table.plotting.heatmap import correlation_order

    # a and c rise together, b falls with them; d is unrelated to all three
    r = np.array(
        [
            [1.0, 0.1, 0.9, 0.0],
            [0.1, 1.0, 0.1, -0.95],
            [0.9, 0.1, 1.0, NAN],
            [0.0, -0.95, NAN, 1.0],
        ]
    )
    order = correlation_order(r).tolist()
    assert sorted(order) == [0, 1, 2, 3]
    assert abs(order.index(0) - order.index(2)) == 1
    assert abs(order.index(1) - order.index(3)) == 1
    assert correlation_order(np.eye(2)).tolist() == [0, 1]
