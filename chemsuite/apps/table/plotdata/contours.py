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
"""Smooth density and contour levels for the Density plot.

The counts of the plot's grid are smoothed with a Gaussian, as ``stats.landscape`` smooths a
landscape, so the cost does not grow with the number of points: a million points cost what the
grid costs.

A contour is placed where it **encloses a share of the points** (a highest-density region): the
cells are taken densest first until the share is reached, and the density of the last one taken
is the level. A 50% contour therefore draws the smallest region holding half the compounds, which
is what a chemist reads it as, rather than a level half way up the scale.
"""

from __future__ import annotations

import numpy as np

#: what the Density kind draws: key -> title
STYLES = {
    "cells": "Cells",
    "smooth": "Smooth",
    "contours": "Contours",
    "smooth_contours": "Smooth with Contours",
}
#: the shares of the points the contours enclose, widest first
SHARES = (0.9, 0.75, 0.5, 0.25, 0.1)
#: how far the Gaussian reaches, in grid cells
SMOOTH_CELLS = 1.2


def shades(style: str) -> bool:
    """Whether *style* shades the cells (as counts or as a smooth surface)."""
    if style not in STYLES:
        raise ValueError(f"unknown density style {style!r}")
    return style in ("cells", "smooth", "smooth_contours")


def drawn_contours(style: str) -> bool:
    """Whether *style* draws contour lines."""
    if style not in STYLES:
        raise ValueError(f"unknown density style {style!r}")
    return style in ("contours", "smooth_contours")


def smooth(counts: np.ndarray, cells: float = SMOOTH_CELLS) -> np.ndarray:
    """The counts spread over their neighbors by a Gaussian of *cells* cells."""
    from scipy.ndimage import gaussian_filter

    return gaussian_filter(counts.astype(float), cells, mode="constant")


def levels(density: np.ndarray, shares: tuple[float, ...] = SHARES) -> list[tuple[float, float]]:
    """``(share, level)`` for each share of the points a contour should enclose.

    A share whose level cannot be told apart from another's is left out, so two contours are
    never drawn on top of each other.
    """
    flat = density[np.isfinite(density)].ravel()
    total = float(flat.sum())
    if total <= 0:
        return []
    ordered = np.sort(flat)[::-1]
    reached = np.cumsum(ordered) / total
    found: list[tuple[float, float]] = []
    for share in shares:
        if not 0.0 < share < 1.0:
            raise ValueError("a contour encloses a share of the points above 0 and below 1")
        at = int(np.searchsorted(reached, share, side="left"))
        level = float(ordered[min(at, len(ordered) - 1)])
        if level <= 0 or any(abs(level - was) < 1e-12 for _s, was in found):
            continue
        found.append((share, level))
    return found


def enclosed_by(density: float, found: list[tuple[float, float]]) -> float | None:
    """The tightest contour of *found* that holds a cell of this density; None outside them all."""
    inside = [share for share, level in found if density >= level]
    return min(inside) if inside else None
