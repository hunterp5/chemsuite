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
"""Angle histograms: 72 bins of 5° on [0, 360), smoothed around the circle with a von Mises
kernel, and read back as a frequency relative to the histogram's highest point."""

from __future__ import annotations

import numpy as np

BINS = 72
WIDTH = 360.0 / BINS
CENTERS = (np.arange(BINS) + 0.5) * WIDTH
KAPPA = 20.0  # von Mises concentration of the smoothing kernel: about 13° wide (Q1 review)


def bin_of(angles: np.ndarray) -> np.ndarray:
    return (np.asarray(angles, np.float64) % 360.0 // WIDTH).astype(np.int64) % BINS


def kernel(kappa: float = KAPPA) -> np.ndarray:
    """The von Mises kernel at each bin offset, summing to 1."""
    offsets = np.radians(np.arange(BINS) * WIDTH)
    k = np.exp(kappa * (np.cos(offsets) - 1.0))
    return k / k.sum()


def smooth(counts: np.ndarray, kappa: float = KAPPA) -> np.ndarray:
    """Each row of *counts* convolved around the circle with :func:`kernel`."""
    counts = np.atleast_2d(np.asarray(counts, np.float64))
    k = np.fft.rfft(kernel(kappa))
    return np.fft.irfft(np.fft.rfft(counts, axis=1) * k, n=BINS, axis=1)


def relative(rows: np.ndarray) -> np.ndarray:
    """Rows scaled so each one's highest point is 1 (an empty row stays 0)."""
    rows = np.atleast_2d(np.asarray(rows, np.float64))
    top = rows.max(axis=1, keepdims=True)
    return np.divide(rows, top, out=np.zeros_like(rows), where=top > 0)


def at(row: np.ndarray, angles: np.ndarray) -> np.ndarray:
    """*row* (one histogram) read at each angle, interpolated linearly between bin centers."""
    row = np.asarray(row, np.float64)
    x = (np.asarray(angles, np.float64) % 360.0) / WIDTH - 0.5
    lo = np.floor(x).astype(np.int64)
    t = x - lo
    return row[lo % BINS] * (1.0 - t) + row[(lo + 1) % BINS] * t
