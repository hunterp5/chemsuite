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
beside "<target>". Qt-free; the Observed vs Predicted plot draws from it.

The plot draws the predictions themselves, their **residuals** (the error against the prediction,
which shows where a model is biased), or a **Bland-Altman** plot (the difference against the mean
of the two, with the bias and the limits of agreement) — which also compares two assays, not only
a model with the measurement it was fitted to."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER, TEXT
from chemsuite.apps.table.statistics.regression import regression_scores

#: what the kind draws: key -> title
AGREEMENT_VIEWS = {
    "predicted": "Predicted",
    "residuals": "Residuals",
    "bland": "Bland-Altman",
}
#: how far the limits of agreement lie from the bias, in standard deviations (95%)
LIMIT_SDS = 1.96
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


@dataclass(frozen=True)
class Difference:
    """What a Bland-Altman plot says of two measurements of the same thing: the bias (the mean
    difference) and the limits of agreement, the range 95% of the differences fall in."""

    n: int
    bias: float
    spread: float  # standard deviation of the differences
    low: float  # bias - 1.96 SD
    high: float  # bias + 1.96 SD


def difference(first: np.ndarray, second: np.ndarray) -> Difference | None:
    """*second* − *first* summed up as a Bland-Altman plot reads it; None under two pairs."""
    ok = np.isfinite(first) & np.isfinite(second)
    gap = second[ok] - first[ok]
    if len(gap) < 2:
        return None
    bias, spread = float(np.mean(gap)), float(np.std(gap, ddof=1))
    return Difference(len(gap), bias, spread, bias - LIMIT_SDS * spread, bias + LIMIT_SDS * spread)


def agreement(observed: np.ndarray, predicted: np.ndarray) -> dict[str, float]:
    """n, R², RMSE, MAE, and the share of points within 0.5 and 1 of y = x."""
    scores = regression_scores(observed, predicted)
    ok = np.isfinite(observed) & np.isfinite(predicted)
    error = np.abs(predicted[ok] - observed[ok])
    out = {"n": float(ok.sum()), "r2": scores["r2"], "rmse": scores["rmse"], "mae": scores["mae"]}
    for width in BANDS:
        out[f"within_{width}"] = float(np.mean(error <= width)) if len(error) else math.nan
    return out
