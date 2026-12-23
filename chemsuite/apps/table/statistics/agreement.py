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
"""How well predictions agree with measured values, and where a QSAR model's columns are: the
"<target> Predicted" and "<target> In Domain" columns ``apps/table/tools/qsar/columns.py`` writes
beside "<target>". Qt-free; the Observed vs Predicted plot draws from it."""

from __future__ import annotations

import math

import numpy as np

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER, TEXT
from chemsuite.apps.table.statistics.regression import regression_scores

PREDICTED = " Predicted"
IN_DOMAIN = " In Domain"
BANDS = (1.0, 0.5)  # widths about y = x, widest first (drawn under the narrower)
NEEDS_PREDICTED = "Needs a “… Predicted” column, as Auto QSAR or Apply Model writes"


def predicted_columns(table: Table) -> list[str]:
    return [n for n in table.column_names if n.endswith(PREDICTED) and table.kind(n) == NUMBER]


def default_columns(table: Table) -> tuple[str | None, str | None, str | None]:
    """``(observed, predicted, domain)`` for a new plot: the first Predicted column, its target
    and its In Domain column, each None when the table lacks it."""
    predicted = next(iter(predicted_columns(table)), None)
    if predicted is None:
        return None, None, None
    target = predicted[: -len(PREDICTED)]
    observed = target if target in table and table.kind(target) == NUMBER else None
    domain = target + IN_DOMAIN
    return observed, predicted, domain if domain in table and table.kind(domain) == TEXT else None


def agreement(observed: np.ndarray, predicted: np.ndarray) -> dict[str, float]:
    """n, R², RMSE, MAE, and the share of points within 0.5 and 1 of y = x."""
    scores = regression_scores(observed, predicted)
    ok = np.isfinite(observed) & np.isfinite(predicted)
    error = np.abs(predicted[ok] - observed[ok])
    out = {"n": float(ok.sum()), "r2": scores["r2"], "rmse": scores["rmse"], "mae": scores["mae"]}
    for width in BANDS:
        out[f"within_{width}"] = float(np.mean(error <= width)) if len(error) else math.nan
    return out
