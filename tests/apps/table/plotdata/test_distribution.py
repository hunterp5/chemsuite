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
"""Cumulative curves and Q-Q plots (``plotdata/distribution.py``)."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.table.plotdata.distribution import (
    REFERENCES,
    VIEWS,
    cumulative,
    quantiles,
    quartile_line,
)

OIDS = np.array([1, 2, 3, 4, 5])
VALUES = np.array([7.0, 5.0, np.nan, 9.0, 6.0])


def test_a_cumulative_curve_rises_to_a_hundred_percent_in_value_order() -> None:
    curve = cumulative(OIDS, VALUES)
    assert curve.x.tolist() == [5.0, 6.0, 7.0, 9.0]
    assert curve.oids.tolist() == [2, 5, 1, 4]
    assert curve.y.tolist() == [25.0, 50.0, 75.0, 100.0]
    assert curve.left_out == 1 and len(curve) == 4
    assert set(VIEWS) == {"cumulative", "qq"}


def test_the_median_is_where_the_curve_passes_fifty_percent() -> None:
    values = np.arange(1.0, 101.0)
    curve = cumulative(np.arange(100), values)
    half = curve.x[np.searchsorted(curve.y, 50.0)]
    assert half == pytest.approx(np.median(values), abs=0.5)


def test_a_cumulative_curve_of_nothing_is_empty() -> None:
    curve = cumulative(np.array([1, 2]), np.array([np.nan, np.nan]))
    assert len(curve) == 0 and curve.left_out == 2
    assert curve.y.tolist() == []


def test_q_q_places_the_values_against_the_normal_quantiles() -> None:
    from scipy.special import ndtri

    values = np.array([4.0, 5.0, 6.0, 7.0, 8.0])
    curve = quantiles(np.arange(5), values, "normal")
    assert curve.y.tolist() == values.tolist()
    places = (np.arange(5) + 0.5) / 5
    expected = values.mean() + values.std(ddof=1) * ndtri(places)
    assert curve.x == pytest.approx(expected)
    # the sample is Normal enough that the quartile line is close to y = x
    line = quartile_line(curve)
    slope = (line.y1 - line.y0) / (line.x1 - line.x0)
    assert slope == pytest.approx(1.0, abs=0.25)


def test_a_log_normal_reference_works_on_the_logs_and_drops_values_at_or_below_zero() -> None:
    values = np.array([1.0, 10.0, 100.0, 0.0, -5.0])
    curve = quantiles(np.arange(5), values, "lognormal")
    assert curve.y.tolist() == [1.0, 10.0, 100.0]
    assert curve.nonpositive == 2 and curve.left_out == 0
    assert (curve.x > 0).all()  # the reference is read back in the column's own units
    assert set(REFERENCES) == {"normal", "lognormal"}


def test_a_q_q_plot_of_one_row_draws_it_without_a_line() -> None:
    curve = quantiles(np.array([1]), np.array([3.0]))
    assert len(curve) == 1 and quartile_line(curve) is None


def test_a_constant_column_gives_no_quartile_line() -> None:
    curve = quantiles(np.arange(6), np.full(6, 2.0))
    assert quartile_line(curve) is None  # every quantile is the same value


def test_an_unknown_reference_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown reference distribution"):
        quantiles(OIDS, VALUES, "poisson")
