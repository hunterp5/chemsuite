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
"""Qualifiers, flags and curve classes (``chemsuite.apps.table.doseresponse.quality``), as frozen in
``docs/dose/e0-review.md``."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.table.doseresponse.model import fit_4pl, predict
from chemsuite.apps.table.doseresponse.quality import Thresholds, assess

LOGS = np.repeat(2.0 - 0.5 * np.arange(10)[::-1], 2)
T = Thresholds()


def verdict(y, fixed=None, percent=True):
    fit = fit_4pl(LOGS, y, fixed)
    return fit, assess(fit, LOGS, y, T, percent=percent)


def curve(bottom, top, log_ic50, hill, sd=2.0, seed=0):
    rng = np.random.default_rng(seed)
    return predict(LOGS, bottom, top, log_ic50, hill) + rng.normal(0, sd, len(LOGS))


def test_a_complete_full_curve_is_1a_unqualified() -> None:
    fit, v = verdict(curve(0, 100, -0.5, 1.0))
    assert v.curve_class == "1a" and v.qualifier == "" and v.log_ic50 == fit.log_ic50
    assert v.flags == ()


def test_a_falling_curve_carries_a_minus() -> None:
    _fit, v = verdict(curve(100, 0, -0.5, 1.0))
    assert v.curve_class == "−1a"


def test_a_partial_curve_is_1b() -> None:
    _fit, v = verdict(curve(0, 55, -0.5, 1.2, sd=1.0), percent=False)
    assert v.curve_class == "1b"


def test_flat_data_is_inactive_class_4_above_the_highest() -> None:
    _fit, v = verdict(curve(0, 10, -0.5, 1.0, sd=3))
    assert v.curve_class == "4" and v.qualifier == ">" and v.flags == ("inactive",)
    assert v.log_ic50 == pytest.approx(2.0)


def test_an_ic50_past_the_top_concentration_is_qualified_and_incomplete() -> None:
    _fit, v = verdict(curve(0, 100, 2.2, 1.0, sd=1.0), {"top": 100, "bottom": 0})
    assert v.qualifier == ">" and v.log_ic50 == pytest.approx(2.0)
    assert "extrapolated" in v.flags and "incomplete" in v.flags
    # only the top concentration passes the 30% minimum (the next is ~17%): Inglese's class 3
    assert v.curve_class == "3"


def test_shallow_steep_and_off_plateaus_are_flagged() -> None:
    _fit, shallow = verdict(curve(0, 100, -1.0, 0.35, sd=1.0))
    assert "shallow" in shallow.flags
    _fit, steep = verdict(curve(0, 100, -0.75, 6.0, sd=1.0))
    assert "steep" in steep.flags
    _fit, off = verdict(curve(-50, 160, -0.5, 1.0, sd=1.0))
    assert "top/bottom off" in off.flags
    _fit, held = verdict(curve(-50, 160, -0.5, 1.0, sd=1.0), {"top": 160, "bottom": -50})
    assert "top/bottom off" not in held.flags  # fixed plateaus are the user's choice
    _fit, other = verdict(curve(-50, 160, -0.5, 1.0, sd=1.0), percent=False)
    assert "top/bottom off" not in other.flags


def test_noisy_data_is_a_poor_fit_with_a_wide_ci() -> None:
    _fit, v = verdict(curve(0, 100, -0.5, 1.0, sd=30, seed=4))
    assert "poor fit" in v.flags and "wide CI" in v.flags


def test_one_active_top_concentration_is_class_3() -> None:
    y = np.zeros(len(LOGS))
    y[-2:] = 60.0
    _fit, v = verdict(y)
    assert v.curve_class == "3"


def test_no_fit_is_class_4() -> None:
    _fit, v = verdict(np.array([np.nan] * len(LOGS)))
    assert v.curve_class == "4" and v.flags == ("no fit",)
