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
"""Means and spreads over replicates (no Qt)."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import stats

from chemsuite.apps.table.plotdata.replicates import half_width, replicates

X = np.array([1.0, 2.0, 1.0, 2.0, 1.0, 3.0])
Y = np.array([5.0, 7.0, 6.0, 7.5, 6.5, 9.0])


def test_rows_with_the_same_x_are_replicates() -> None:
    found = replicates(X, Y, [], "sd", same_x=True)
    assert found.x.tolist() == [1, 2, 3] and found.n.tolist() == [3, 2, 1]
    assert found.y == pytest.approx([np.mean([5, 6, 6.5]), 7.25, 9])
    assert found.dy[:2] == pytest.approx([np.std([5, 6, 6.5], ddof=1), np.std([7, 7.5], ddof=1)])
    assert np.isnan(found.dy[2]) and np.isnan(found.dx).all()
    assert found.x[found.group].tolist() == X.tolist() and Y[found.first].tolist() == [5, 7, 9]


def test_a_key_splits_groups_and_replaces_x() -> None:
    category = np.array([0, 0, 1, 0, 0, 0])
    found = replicates(X, Y, [category], "sd", same_x=True)
    assert sorted(found.n.tolist()) == [1, 1, 2, 2]
    compound = np.array([4, 4, 9, 9, 9, 2])
    found = replicates(X, Y, [compound], "sd", same_x=False)
    assert found.n.tolist() == [1, 2, 3]
    assert found.x[1:] == pytest.approx([1.5, 4 / 3])
    assert found.dx[2] == pytest.approx(np.std([1, 2, 1], ddof=1))


def test_sem_and_the_confidence_interval_match_scipy() -> None:
    sample = np.array([5.0, 6.0, 6.5, 7.2])
    x = np.ones(4)
    sem = replicates(x, sample, [], "sem", same_x=True).dy[0]
    assert sem == pytest.approx(stats.sem(sample))
    low, high = stats.t.interval(0.95, 3, loc=sample.mean(), scale=stats.sem(sample))
    ci = replicates(x, sample, [], "ci", same_x=True)
    assert (ci.y[0] - ci.dy[0], ci.y[0] + ci.dy[0]) == pytest.approx((low, high))
    assert np.isnan(replicates(x[:1], sample[:1], [], "ci", same_x=True).dy[0])
    with pytest.raises(ValueError, match="unknown spread"):
        half_width(np.ones(1), np.ones(1), "column")


def test_means_and_likeness_over_groups() -> None:
    found = replicates(X, Y, [], "sd", same_x=True)
    values = np.array([1.0, np.nan, 3.0, np.nan, np.nan, 8.0])
    assert found.mean(values) == pytest.approx([2, np.nan, 8], nan_ok=True)
    shapes = np.array(["o", "s", "o", "d", "o", "x"], dtype=object)
    assert found.alike(shapes).tolist() == [True, False, True]


def test_no_rows() -> None:
    empty = np.empty(0)
    assert len(replicates(empty, empty, [], "ci", same_x=False).n) == 0
