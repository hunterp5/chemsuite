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

"""How well predicted numbers match measured ones."""

from __future__ import annotations

import math

import numpy as np

#: Reported for a regression, in the order the leaderboard shows them.
REGRESSION_METRICS = ("rmse", "mae", "r2", "q2", "spearman")


def regression_scores(y: np.ndarray, predicted: np.ndarray) -> dict[str, float]:
    """Every regression metric from held-out predictions. Rows whose y or prediction is NaN
    are left out; fewer than two rows leaves every metric NaN."""
    from scipy import stats
    from sklearn import metrics as skm

    y = np.asarray(y, dtype=np.float64)
    predicted = np.asarray(predicted, dtype=np.float64)
    keep = np.isfinite(y) & np.isfinite(predicted)
    y, predicted = y[keep], predicted[keep]
    if len(y) < 2:
        return dict.fromkeys(REGRESSION_METRICS, math.nan)
    rmse = float(np.sqrt(np.mean((y - predicted) ** 2)))
    r2 = float(skm.r2_score(y, predicted)) if np.ptp(y) > 0 else math.nan
    rho = stats.spearmanr(y, predicted).statistic if np.ptp(predicted) > 0 else math.nan
    return {
        "rmse": rmse,
        "mae": float(np.mean(np.abs(y - predicted))),
        "r2": r2,
        "q2": r2,  # the same number: these predictions are already out of fold
        "spearman": float(rho),
    }
