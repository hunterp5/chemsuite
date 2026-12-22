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
"""The 4PL fit: recovery, fixed parameters, direction, CIs
(``chemsuite.apps.table.doseresponse.model``)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from chemsuite.apps.table.doseresponse.model import HILL_BOUND, fit_4pl, predict

LOGS = np.repeat(2.0 - 0.5 * np.arange(10)[::-1], 2)  # 10 half-log steps from 100, duplicates


def noisy(bottom, top, log_ic50, hill, sd=3.0, seed=0):
    rng = np.random.default_rng(seed)
    return predict(LOGS, bottom, top, log_ic50, hill) + rng.normal(0, sd, len(LOGS))


def test_an_exact_curve_is_recovered() -> None:
    y = predict(LOGS, 0.0, 100.0, -1.0, 1.3)
    fit = fit_4pl(LOGS, y)
    assert fit.ok
    assert fit.log_ic50 == pytest.approx(-1.0, abs=1e-6)
    assert (fit.bottom, fit.top, fit.hill) == pytest.approx((0, 100, 1.3), abs=1e-5)
    assert fit.r2 == pytest.approx(1.0)


def test_a_falling_curve_keeps_top_above_bottom_and_a_negative_hill() -> None:
    fit = fit_4pl(LOGS, noisy(5, 95, 0.0, -1.0))
    assert fit.top > fit.bottom and fit.hill < 0
    assert fit.log_ic50 == pytest.approx(0.0, abs=0.1)
    below, above = fit.plateaus()
    assert below > above  # high response at low concentration


def test_fixed_parameters_are_held() -> None:
    fit = fit_4pl(LOGS, noisy(3, 105, -0.5, 1.0), {"top": 100, "bottom": 0})
    assert (fit.top, fit.bottom) == (100.0, 0.0)
    assert math.isnan(fit.se["top"]) and math.isnan(fit.se["bottom"])
    assert fit.df == len(LOGS) - 2
    held = fit_4pl(LOGS, noisy(0, 100, -0.5, 2.0), {"hill": 1.0})
    assert held.hill == 1.0


def test_the_asymptotic_ci_holds_the_estimate_and_profile_is_close() -> None:
    y = noisy(0, 100, -0.5, 1.0, sd=5)
    wald = fit_4pl(LOGS, y)
    profile = fit_4pl(LOGS, y, profile=True)
    assert wald.ci_method == "asymptotic" and profile.ci_method == "profile"
    assert wald.ci[0] < wald.log_ic50 < wald.ci[1]
    assert profile.ci[0] < profile.log_ic50 < profile.ci[1]
    assert profile.ci == pytest.approx(wald.ci, abs=0.05)  # a well-defined curve


def test_an_unreached_profile_limit_is_unbounded() -> None:
    # the curve barely starts within the tested range: the upper limit is never reached
    y = noisy(0, 100, 2.3, 1.0, sd=4, seed=3)
    fit = fit_4pl(LOGS, y, profile=True)
    assert fit.ci[1] == math.inf


def test_hill_stays_within_its_bound() -> None:
    y = np.where(LOGS > -0.5, 100.0, 0.0)  # a step
    fit = fit_4pl(LOGS, y)
    assert abs(fit.hill) <= HILL_BOUND


def test_too_few_points_do_not_fit() -> None:
    fit = fit_4pl(np.array([0.0, 1.0, 2.0]), np.array([1.0, 50.0, 99.0]))
    assert not fit.ok and "more than 4 points" in fit.message
    assert not fit_4pl(np.zeros(6), np.arange(6.0)).ok  # one concentration


def test_non_finite_pairs_are_dropped() -> None:
    y = predict(LOGS, 0, 100, -1, 1).copy()
    y[3] = np.nan
    fit = fit_4pl(LOGS, y)
    assert fit.ok and fit.n == len(LOGS) - 1
