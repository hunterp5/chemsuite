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
"""A fitted set as table cells (``chemsuite.apps.table.doseresponse.report``): names, values and the
saved settings."""

from __future__ import annotations

import math

import numpy as np
import pytest

from chemsuite.apps.table.doseresponse.batch import Settings, fit_curve
from chemsuite.apps.table.doseresponse.model import predict
from chemsuite.apps.table.doseresponse.points import Points
from chemsuite.apps.table.doseresponse.quality import Thresholds
from chemsuite.apps.table.doseresponse.report import (
    Naming,
    decode_fixed,
    encode_fixed,
    row,
    settings_from_json,
    settings_json,
)

CONC = np.repeat(10.0 ** (2.0 - 0.5 * np.arange(10)[::-1]), 2)  # 1e-2.5 … 100 µM, duplicates


def points(log_ic50: float, top: float = 100.0, seed: int = 0) -> Points:
    rng = np.random.default_rng(seed)
    resp = predict(np.log10(CONC), 0.0, top, log_ic50, 1.0) + rng.normal(0, 2.0, len(CONC))
    return Points.of(CONC, resp)


def test_a_clean_curve_gives_its_ic50_pic50_and_ci() -> None:
    curve = fit_curve(points(-0.5), Settings())
    cells = row(curve, Naming("IC50", "µM"))
    assert cells["IC50 (µM)"] == pytest.approx(10**curve.fit.log_ic50)
    assert cells["pIC50"] == pytest.approx(6.0 - curve.fit.log_ic50)  # µM: 6 − log10
    assert cells["IC50 qualifier"] == "" and cells["Flags"] == ""
    assert cells["95% CI low (µM)"] < cells["IC50 (µM)"] < cells["95% CI high (µM)"]
    assert cells["n"] == 20 and cells["Curve class"] == "1a"


def test_an_extrapolated_curve_reports_the_limit_and_no_ci() -> None:
    curve = fit_curve(points(2.2), Settings(), {"top": 100, "bottom": 0})
    cells = row(curve, Naming("EC50", "nM"))
    assert cells["EC50 qualifier"] == ">"
    assert cells["EC50 (nM)"] == pytest.approx(100.0)  # the highest tested
    assert cells["pEC50"] == pytest.approx(7.0)  # 100 nM
    assert math.isnan(cells["95% CI low (nM)"]) and math.isnan(cells["95% CI high (nM)"])
    assert "extrapolated" in cells["Flags"]


def test_an_inactive_compound_has_no_parameters() -> None:
    curve = fit_curve(points(-0.5, top=10.0), Settings())
    cells = row(curve, Naming())
    assert cells["Flags"] == "inactive" and cells["IC50 qualifier"] == ">"
    assert all(math.isnan(cells[k]) for k in ("Hill", "Top", "Bottom", "R²"))
    assert cells["n"] == 20


def test_fixed_parameters_round_trip_and_reject_nonsense() -> None:
    text = encode_fixed({"hill": 1.0, "top": 100.0, "bottom": 0.0})
    assert text == "bottom=0; top=100; hill=1"
    assert decode_fixed(text) == {"bottom": 0.0, "top": 100.0, "hill": 1.0}
    assert decode_fixed(" Top = 95.5 ;") == {"top": 95.5}
    assert decode_fixed("") == {}
    for bad in ("slope=1", "top=", "top=abc", "log_ic50=1"):
        with pytest.raises(ValueError):
            decode_fixed(bad)


def test_settings_round_trip_and_fall_back_to_defaults() -> None:
    settings = Settings(percent=False, thresholds=Thresholds(minimum=20.0, steep=4.0))
    naming = Naming("EC50", "nM")
    assert settings_from_json(settings_json(settings, naming)) == (settings, naming)
    assert settings_from_json(None) == (Settings(), Naming())
    loose = settings_from_json({"unit": "kg", "thresholds": {"minimum": "x", "top_range": 3}})
    assert loose == (Settings(), Naming())


def test_naming_wants_a_molar_unit() -> None:
    with pytest.raises(ValueError):
        Naming("IC50", "mg/L")
