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

"""Distances, angles and dihedrals over a run's frames (MD_ANALYSIS_PLAN, Definitions).

Each point is an atom, or the centroid (unweighted geometric center) of several. The played
frames hold whole, unwrapped complexes, so no minimum image is taken (cpptraj's ``noimage``).
A dihedral lies in (−180°, 180°] with the IUPAC sign: positive when, looking along the middle
bond, the near bond turns clockwise onto the far one.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np


def centroids(frames: np.ndarray, atoms: np.ndarray) -> np.ndarray:
    """The centroid of the atoms *atoms* in every frame ``(k, n, 3)``: ``(k, 3)``."""
    return np.asarray(frames[:, atoms], dtype=np.float64).mean(axis=1)


def distance(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Between points ``(k, 3)``, frame by frame (Å)."""
    return np.linalg.norm(b - a, axis=1)


def angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
    """At *b*, between *a* and *c*, frame by frame (degrees, 0–180)."""
    u, v = a - b, c - b
    cos = (u * v).sum(axis=1) / (np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1))
    return np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))


def dihedral(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """About *b*–*c*, frame by frame (degrees, in (−180, 180])."""
    b0, b1, b2 = a - b, c - b, d - c
    axis = b1 / np.linalg.norm(b1, axis=1, keepdims=True)
    v = b0 - (b0 * axis).sum(axis=1, keepdims=True) * axis
    w = b2 - (b2 * axis).sum(axis=1, keepdims=True) * axis
    x = (v * w).sum(axis=1)
    y = (np.cross(axis, v) * w).sum(axis=1)
    out = np.degrees(np.arctan2(y, x))
    out[out <= -180.0] = 180.0
    return out


def measure(frames: np.ndarray, sets: Sequence[np.ndarray]) -> np.ndarray:
    """A distance (two sets), angle (three) or dihedral (four) between the sets' centroids."""
    points = [centroids(frames, atoms) for atoms in sets]
    if len(points) == 2:
        return distance(*points)
    if len(points) == 3:
        return angle(*points)
    if len(points) == 4:
        return dihedral(*points)
    raise ValueError(f"a geometry measure takes 2, 3 or 4 points, not {len(points)}")


def circular_mean(degrees: np.ndarray) -> float:
    """The mean direction of angles in degrees, in (−180, 180]."""
    radians = np.radians(degrees)
    out = float(np.degrees(np.arctan2(np.sin(radians).mean(), np.cos(radians).mean())))
    return 180.0 if out <= -180.0 else out


def circular_sd(degrees: np.ndarray) -> float:
    """The circular standard deviation (degrees): √(−2 ln R), R the mean resultant length."""
    radians = np.radians(degrees)
    r = float(np.hypot(np.sin(radians).mean(), np.cos(radians).mean()))
    return float(np.degrees(np.sqrt(-2.0 * np.log(max(r, 1e-12)))))
