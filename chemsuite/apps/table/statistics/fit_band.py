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
"""The 95% confidence band of a fitted curve: where the curve itself is likely to lie, given the
scatter of the points about it (not where the next point would fall).

Polynomial and logarithmic fits are linear in their coefficients, so their band is exact for
normal errors. A power fit is a straight line in the logarithms, and its band is that line's,
raised back. An exponential fit's band is the usual first-order (delta method) one."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

LEVEL = 0.95


def confidence_band(
    x: np.ndarray,
    y: np.ndarray,
    at: np.ndarray,
    model: str,
    degree: int = 1,
    coefficients: Sequence[float] = (),
) -> tuple[np.ndarray, np.ndarray] | None:
    """The band's lower and upper edge at *at*, for *model* (a key of ``columns.CURVE_MODELS``)
    fitted to *x* and *y*; None when there are no more points than coefficients. An exponential
    fit needs its *coefficients*."""
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = np.asarray(x[ok], dtype=np.float64), np.asarray(y[ok], dtype=np.float64)
    if model == "power":
        found = _linear(np.log(x), np.log(y), np.log(at), 1)
        return None if found is None else (np.exp(found[0]), np.exp(found[1]))
    if model == "logx":
        return _linear(np.log(x), y, np.log(at), 1)
    if model == "polynomial":
        return _linear(x, y, at, degree)
    a, b = coefficients
    fitted, middle = a * np.exp(b * x), a * np.exp(b * at)

    def slopes(t: np.ndarray) -> np.ndarray:
        return np.column_stack([np.exp(b * t), a * t * np.exp(b * t)])

    return _band(slopes(x), y - fitted, slopes(at), middle)


def _linear(
    x: np.ndarray, y: np.ndarray, at: np.ndarray, degree: int
) -> tuple[np.ndarray, np.ndarray] | None:
    center = x.mean()
    scale = float(np.abs(x - center).max()) or 1.0  # high powers of raw values lose their digits
    design = np.vander((x - center) / scale, degree + 1)
    there = np.vander((at - center) / scale, degree + 1)
    solved = np.linalg.lstsq(design, y, rcond=None)[0]
    return _band(design, y - design @ solved, there, there @ solved)


def _band(
    design: np.ndarray, residual: np.ndarray, there: np.ndarray, middle: np.ndarray
) -> tuple[np.ndarray, np.ndarray] | None:
    from scipy.special import stdtrit

    n, terms = design.shape
    if n <= terms or np.linalg.matrix_rank(design) < terms:
        return None
    variance = float(residual @ residual) / (n - terms)
    _q, r = np.linalg.qr(design)
    spread = np.linalg.solve(r.T, there.T)  # row by row, there · (XᵀX)⁻¹ · thereᵀ
    half = stdtrit(n - terms, (1 + LEVEL) / 2) * np.sqrt(variance * (spread**2).sum(axis=0))
    return middle - half, middle + half
