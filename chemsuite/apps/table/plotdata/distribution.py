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
"""How a column is distributed: its cumulative curve, or its values against a distribution.

**Cumulative** is the empirical distribution function: each row sits at its value and at the
share of rows at or below it, so the median is where the curve crosses 50% and the curve needs
no bins at all.

**Q-Q** puts each row's value against the value the chosen distribution would give at that place
(the quantile of ``(i - 0.5) / n``, Hazen's plotting position), so a straight line means the
column follows that distribution. The reference line runs through the first and third quartiles
of both, as a Q-Q plot's line conventionally does, rather than being fitted to every point.

Both keep each row's oid, so a point maps back to its compound. The plot draws them
(``plots/distribution.py``).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

#: what the kind draws: key -> title
VIEWS = {"cumulative": "Cumulative", "qq": "Q-Q"}
#: the distributions a Q-Q plot compares against: key -> title
REFERENCES = {"normal": "Normal", "lognormal": "Log-normal"}


@dataclass(frozen=True)
class Curve:
    """One group's points, in value order, with however many rows were left out."""

    oids: np.ndarray
    x: np.ndarray
    y: np.ndarray
    left_out: int = 0  # rows with no value
    nonpositive: int = 0  # rows a log-normal reference cannot place

    def __len__(self) -> int:
        return len(self.oids)


@dataclass(frozen=True)
class Line:
    """A straight reference line, from ``(x0, y0)`` to ``(x1, y1)``."""

    x0: float
    y0: float
    x1: float
    y1: float


def cumulative(oids: np.ndarray, values: np.ndarray) -> Curve:
    """Each row at its value and the share of rows at or below it, as a percentage."""
    ok = np.isfinite(values)
    kept, found = oids[ok], values[ok]
    order = np.argsort(found, kind="stable")
    found = found[order]
    shares = 100.0 * (np.arange(len(found)) + 1) / max(len(found), 1)
    return Curve(kept[order], found, shares, int((~ok).sum()))


def _normal_quantiles(shares: np.ndarray) -> np.ndarray:
    from scipy.special import ndtri

    return ndtri(shares)


def quantiles(oids: np.ndarray, values: np.ndarray, reference: str = "normal") -> Curve:
    """Each row's value (Y) against the *reference* distribution's at its place (X)."""
    if reference not in REFERENCES:
        raise ValueError(f"unknown reference distribution {reference!r}")
    ok = np.isfinite(values)
    nonpositive = 0
    if reference == "lognormal":
        positive = ok & (values > 0)
        nonpositive = int((ok & ~positive).sum())
        ok = positive
    kept, found = oids[ok], values[ok]
    order = np.argsort(found, kind="stable")
    kept, found = kept[order], found[order]
    n = len(found)
    if not n:
        return Curve(kept, found, found, int((~np.isfinite(values)).sum()), nonpositive)
    places = (np.arange(n) + 0.5) / n  # Hazen's plotting positions
    sample = np.log(found) if reference == "lognormal" else found
    expected = _normal_quantiles(places)
    if n > 1:  # on the scale of the sample, so the line is near y = x
        middle, spread = float(np.mean(sample)), float(np.std(sample, ddof=1))
        expected = middle + spread * expected
    if reference == "lognormal":
        expected = np.exp(expected)
    return Curve(kept, expected, found, int((~np.isfinite(values)).sum()), nonpositive)


def quartile_line(curve: Curve) -> Line | None:
    """The line through the first and third quartiles of a Q-Q plot's two axes; None when its
    points cannot give one."""
    if len(curve) < 4:
        return None
    x1, x3 = (float(v) for v in np.percentile(curve.x, [25, 75]))
    y1, y3 = (float(v) for v in np.percentile(curve.y, [25, 75]))
    if x3 - x1 <= 0:
        return None
    slope = (y3 - y1) / (x3 - x1)
    lo, hi = float(curve.x.min()), float(curve.x.max())
    return Line(lo, y1 + slope * (lo - x1), hi, y1 + slope * (hi - x1))
