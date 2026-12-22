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
"""Collars: a short, wider cylinder around the middle of a bond, in a color of its own.

The Browser's torsion mode marks each rotatable bond with one, colored by its grade; the
collar covers the middle of the bond only, so the atoms and the bond's order stay visible.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from .geometry import LOOKS, cylinder_part

SPAN = 0.44  # the share of the bond's length a collar covers, centered
PICKED = 1.4  # a picked bond's collar, this much wider


def radius(style: str) -> float:
    """A collar's radius for a drawing style: clearly wider than its bonds."""
    return max(LOOKS[style].bond_radius * 1.9 + 0.03, 0.12)


def collars(
    xyz: np.ndarray,
    bonds: Sequence[tuple[int, int]],
    rgb: Sequence[tuple[float, float, float]],
    style: str,
    picked: int = -1,
):
    """One collar per bond (atom indices into *xyz*), the *picked* one wider."""
    xyz = np.asarray(xyz, np.float64)
    pairs = np.asarray(bonds, np.int64).reshape(-1, 2)
    a, b = xyz[pairs[:, 0]], xyz[pairs[:, 1]]
    middle, half = (a + b) / 2, (b - a) * SPAN / 2
    radii = np.full(len(pairs), radius(style), np.float32)
    if 0 <= picked < len(radii):
        radii[picked] *= PICKED
    return cylinder_part(middle - half, middle + half, radii, np.asarray(rgb, np.float32))
