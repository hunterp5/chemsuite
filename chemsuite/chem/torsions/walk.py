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
"""How a relaxed scan walks the circle: which angles it visits, in what order, and how the ones
it visited are spread over the ones it did not.

This is the bookkeeping both scans share — :mod:`.energy` with MMFF94 and :mod:`.gfn2` with
GFN2-xTB — so that the two walk the *same* circle and a profile means the same thing whichever
method drew it. What differs between them is only what one point costs and therefore how many of
them are afforded; the geometry of the walk is here, once.

The circle is :data:`.histogram.BINS` bins wide, so a profile is read at the same bin centers
the crystal histogram is, and the two curves can be drawn against one axis.
"""

from __future__ import annotations

import numpy as np

from . import histogram


def stride_for(points: int) -> int:
    """How many bins apart the angles of a *points*-point scan are.

    *points* must divide :data:`.histogram.BINS`, so that the angles visited are spread evenly
    and every one of them is a bin center rather than something interpolated twice.
    """
    if points <= 0 or histogram.BINS % points:
        raise ValueError(f"points must divide {histogram.BINS}")
    return histogram.BINS // points


def around(start: int, step: int, stride: int) -> list[int]:
    """The bins one sweep visits, from *start* and *stride* bins apart, once around the circle.

    *step* is 1 for the sweep that walks one way and -1 for the one that walks back: a single
    sweep drags a trapped neighbor around with it and leaves a step behind where it let go, and
    walking the other way puts the step somewhere else, so the lower of the two is nearer the
    truth at every angle.
    """
    return [(start + n * stride * step) % histogram.BINS for n in range(histogram.BINS // stride)]


def first_bin(angle: float, turn: float, stride: int) -> int:
    """The bin a sweep sets out from: *turn* degrees from *angle*, snapped onto the scan's own
    angles so that every sweep of one scan visits the same set of them."""
    return int(histogram.bin_of(np.asarray([angle + turn]))[0]) // stride * stride


def filled(scanned: dict[int, float], stride: int) -> np.ndarray:
    """The scanned bins spread over all of them, interpolated around the circle between those
    actually visited (*stride* 1: nothing to fill)."""
    bins = np.array(sorted(scanned), np.float64)
    values = np.array([scanned[int(b)] for b in bins], np.float64)
    if stride == 1:
        out = np.empty(histogram.BINS)
        out[bins.astype(np.int64)] = values
        return out
    wrapped = np.concatenate([bins - histogram.BINS, bins, bins + histogram.BINS])
    return np.interp(np.arange(histogram.BINS), wrapped, np.tile(values, 3))


def sweeps_for(
    angle: float, starts: tuple[float, ...], stride: int, both_ways: bool
) -> list[list[int]]:
    """Every sweep of one scan: the bins each walk visits, in the order it visits them.

    *starts* are turns from *angle*, the bond's own angle in the pose. Each is walked one way
    and, with *both_ways*, back again; more starts cost more and can only lower the profile,
    since the lowest energy found at each angle is the one kept.
    """
    out = []
    for turn in starts:
        begin = first_bin(angle, turn, stride)
        out.append(around(begin, 1, stride))
        if both_ways:
            out.append(around(begin, -1, stride))
    return out


def lowest(rows: list[np.ndarray], ceiling: float) -> np.ndarray:
    """The sweeps' profiles made one: the lowest energy each angle was found at, measured from
    the lowest point of the whole scan and flattened at *ceiling*.

    Past the ceiling the Boltzmann weight is already far below a plot's floor, and one bad clash
    would otherwise squash the rest of the curve.
    """
    energies = np.min(np.stack(rows), axis=0)
    return np.minimum(energies - energies.min(), ceiling)
