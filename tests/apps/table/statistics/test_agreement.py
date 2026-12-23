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
"""Agreement between predictions and measurements, and finding a model's columns."""

from __future__ import annotations

import math

import numpy as np
import pytest

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.statistics.agreement import agreement, default_columns, predicted_columns


def test_default_columns_follow_the_qsar_names() -> None:
    table = Table()
    table.add_rows(
        {"pKi": ["5"], "pKi Predicted": ["5.1"], "pKi In Domain": ["Yes"], "LogD Predicted": ["2"]},
        undoable=False,
    )
    assert predicted_columns(table) == ["pKi Predicted", "LogD Predicted"]
    assert default_columns(table) == ("pKi", "pKi Predicted", "pKi In Domain")
    alone = Table()
    alone.add_rows({"LogD Predicted": ["2"]}, undoable=False)
    assert default_columns(alone) == (None, "LogD Predicted", None)
    assert default_columns(Table()) == (None, None, None)


def test_agreement_leaves_out_blanks_and_counts_the_bands() -> None:
    observed = np.array([1.0, 2.0, 3.0, np.nan])
    predicted = np.array([1.4, 2.9, 3.0, 5.0])
    s = agreement(observed, predicted)
    assert s["n"] == 3
    assert s["rmse"] == pytest.approx(math.sqrt((0.16 + 0.81) / 3))
    assert s["within_0.5"] == pytest.approx(2 / 3) and s["within_1.0"] == 1.0
    empty = agreement(np.array([]), np.array([]))
    assert empty["n"] == 0 and math.isnan(empty["within_0.5"]) and math.isnan(empty["r2"])
