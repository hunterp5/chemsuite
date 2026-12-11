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
"""Which atom, or which bond, a ray from the eye hits first."""

from __future__ import annotations

import numpy as np


def pick_sphere(
    origin: np.ndarray, direction: np.ndarray, centres: np.ndarray, radii: np.ndarray
) -> int | None:
    """The index of the nearest sphere the ray enters, or None."""
    return sphere_hit(origin, direction, centres, radii)[0]


def sphere_hit(
    origin: np.ndarray, direction: np.ndarray, centres: np.ndarray, radii: np.ndarray
) -> tuple[int | None, float]:
    """The nearest sphere the ray enters and how far along the ray (inf: none)."""
    if not len(centres):
        return None, np.inf
    oc = centres - origin
    b = oc @ direction
    h = b * b - np.einsum("ij,ij->i", oc, oc) + radii * radii
    hit = h >= 0
    t = np.where(hit, b - np.sqrt(np.where(hit, h, 0.0)), np.inf)
    t = np.where(t > 0, t, np.inf)
    best = int(np.argmin(t))
    return (best, float(t[best])) if np.isfinite(t[best]) else (None, np.inf)


def segment_hit(
    origin: np.ndarray, direction: np.ndarray, starts: np.ndarray, ends: np.ndarray, radius: float
) -> tuple[int | None, float]:
    """The nearest segment (a bond, as a cylinder of *radius*) the ray passes within *radius*
    of, and how far along the ray (inf: none). *direction* is a unit vector."""
    if not len(starts):
        return None, np.inf
    d = np.asarray(direction, np.float64)
    u = ends - starts
    w = starts - origin
    a = (u * u).sum(axis=1)
    b = u @ d
    c = w @ d
    e = (w * u).sum(axis=1)
    den = np.maximum(a - b * b, 1e-12)  # closest approach of the two lines
    s = np.clip((b * c - e) / den, 0.0, 1.0)  # along each segment, kept on it
    t = (starts + s[:, None] * u - origin) @ d  # along the ray, to that point
    gap = np.linalg.norm(starts + s[:, None] * u - (origin + t[:, None] * d), axis=1)
    t = np.where((gap <= radius) & (t > 0), t, np.inf)
    best = int(np.argmin(t))
    return (best, float(t[best])) if np.isfinite(t[best]) else (None, np.inf)
