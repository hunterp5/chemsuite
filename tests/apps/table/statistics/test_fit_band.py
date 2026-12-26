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
"""The confidence band of a fitted curve, against values worked out another way."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import stats

from chemsuite.apps.table.statistics.columns import fit_curve
from chemsuite.apps.table.statistics.fit_band import confidence_band

X = np.array([1.0, 2, 3, 4, 5, 6, 7, 8])
NOISE = np.array([0.1, -0.2, 0.15, 0.05, -0.1, 0.2, -0.15, 0.0])
AT = np.array([1.0, 3.3, 8.0])


def straight(x: np.ndarray, y: np.ndarray, at: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The textbook band of a straight line."""
    line = stats.linregress(x, y)
    n, middle = len(x), line.intercept + line.slope * at
    s = np.sqrt(((y - line.intercept - line.slope * x) ** 2).sum() / (n - 2))
    sxx = ((x - x.mean()) ** 2).sum()
    half = stats.t.ppf(0.975, n - 2) * s * np.sqrt(1 / n + (at - x.mean()) ** 2 / sxx)
    return middle - half, middle + half


def test_a_straight_line() -> None:
    y = 2 * X + 1 + NOISE
    np.testing.assert_allclose(
        confidence_band(X, y, AT, "polynomial", 1), straight(X, y, AT), rtol=1e-10
    )


def test_a_cubic_far_from_zero() -> None:
    x, at = X + 1000, AT + 1000
    y = 0.1 * X**3 - X + NOISE
    got = confidence_band(x, y, at, "polynomial", 3)
    design, there = np.vander(X, 4), np.vander(AT, 4)  # the same curve, moved
    solved = np.linalg.solve(design.T @ design, design.T @ y)
    s2 = ((y - design @ solved) ** 2).sum() / 4
    spread = np.diag(there @ np.linalg.inv(design.T @ design) @ there.T)
    half = stats.t.ppf(0.975, 4) * np.sqrt(s2 * spread)
    middle = there @ solved
    np.testing.assert_allclose(got, (middle - half, middle + half), rtol=1e-6)


def test_logarithmic_and_power_are_lines_in_logs() -> None:
    y = 3 + 2 * np.log(X) + NOISE
    expected = straight(np.log(X), y, np.log(AT))
    np.testing.assert_allclose(confidence_band(X, y, AT, "logx"), expected, rtol=1e-10)
    y = 3 * X**1.5 * np.exp(NOISE)
    expected = np.exp(straight(np.log(X), np.log(y), np.log(AT)))
    np.testing.assert_allclose(confidence_band(X, y, AT, "power"), expected, rtol=1e-10)


def test_exponential_agrees_with_scipys_covariance() -> None:
    from scipy.optimize import curve_fit

    y = 2 * np.exp(0.3 * X) + NOISE
    fit = fit_curve(X, y, "exponential")
    low, high = confidence_band(X, y, AT, "exponential", coefficients=fit.coefficients)
    (a, b), covariance = curve_fit(lambda t, a, b: a * np.exp(b * t), X, y, p0=(2, 0.3))
    slopes = np.column_stack([np.exp(b * AT), a * AT * np.exp(b * AT)])
    half = stats.t.ppf(0.975, 6) * np.sqrt(np.diag(slopes @ covariance @ slopes.T))
    np.testing.assert_allclose((high - low) / 2, half, rtol=1e-4)
    np.testing.assert_allclose((high + low) / 2, a * np.exp(b * AT), rtol=1e-6)


def test_blanks_are_left_out_and_too_few_points_have_no_band() -> None:
    y = 2 * X + 1 + NOISE
    x = np.append(X, [9, np.nan])
    more = np.append(y, [np.nan, 4])
    np.testing.assert_allclose(
        confidence_band(x, more, AT, "polynomial", 1), confidence_band(X, y, AT, "polynomial", 1)
    )
    assert confidence_band(X[:3], y[:3], AT, "polynomial", 2) is None


@pytest.mark.parametrize("same", [np.ones(5), np.array([1.0, 1, 2, 2, 2])])
def test_too_few_different_values_have_no_band(same) -> None:
    degree = 1 if len(set(same)) == 1 else 2
    assert confidence_band(same, NOISE[:5], AT, "polynomial", degree) is None
