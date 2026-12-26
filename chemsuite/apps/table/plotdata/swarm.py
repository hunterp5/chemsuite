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
"""A swarm: points set side by side where they would overlap, so that their number shows."""

from __future__ import annotations

import numpy as np


def swarm(across: np.ndarray, size: float, width: float) -> np.ndarray:
    """How far each point of a group moves sideways, in pixels.

    *across* holds the points' heights in pixels, *size* is their diameter and *width* the room for
    them. The points stand in lanes one diameter apart; from the lowest up, each takes the lane
    nearest the middle where it touches no other. With every lane taken it goes where it overlaps
    least. The same points always come out the same.
    """
    offsets = np.zeros(len(across))
    if not len(across):
        return offsets
    beside = max(int((width - size) / 2 // size), 0)  # lanes on each side of the middle
    lanes = [0]
    for i in range(1, beside + 1):
        lanes += [i, -i]
    top = [-np.inf] * len(lanes)  # of the last point in each lane
    held = [0] * len(lanes)
    order = np.argsort(across, kind="stable")
    for i, height in zip(order.tolist(), across[order].tolist(), strict=True):
        free = height - size
        lane = next((lane for lane, last in enumerate(top) if last <= free), None)
        if lane is None:
            lane = min(range(len(top)), key=lambda i: (top[i], held[i]))
        top[lane] = height
        held[lane] += 1
        offsets[i] = lanes[lane] * size
    return offsets
