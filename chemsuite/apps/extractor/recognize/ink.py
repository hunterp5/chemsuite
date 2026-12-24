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


"""Whether the picture has the bonds that were read at a drawing's open ends.

The wavy line of an open end is sometimes read as one more carbon: *CCCO for *CCO. Where the bond to
that carbon crosses white paper, it shows. ``docs/extractor/m5-review.md`` has what it finds."""

from __future__ import annotations

import numpy as np
from scipy import ndimage

from .found import Structure
from .pictures import inked
from .read import MARGIN

#: darker than this is ink
DARK = 140
#: how far the middle of a bond may be from ink, in bond lengths
FAR = 0.18


def off_the_ink(one: Structure) -> float:
    """How far the bonds at its open ends, and the next ones, get from any ink, in bond lengths."""
    read = one.reading
    if read is None or not read.bonds:
        return 0.0
    ends = {i for i, label in enumerate(read.labels) if label.startswith(("*", "[*"))}
    beside = {i for a, b, _ in read.bonds if {a, b} & ends for i in (a, b)}
    picture = one.pixels()
    box = inked(picture)
    if box is None or not beside:
        return 0.0
    top, left, low, right = box
    size = np.array([right - left + 2 * MARGIN, low - top + 2 * MARGIN], float)
    places = np.array(read.places) * size + [left - MARGIN, top - MARGIN]
    usual = float(np.median([np.hypot(*(places[a] - places[b])) for a, b, _ in read.bonds]))
    if usual <= 0:
        return 0.0
    away = ndimage.distance_transform_edt(picture.min(axis=2) > DARK)
    furthest = 0.0
    for a, b, _ in read.bonds:
        if a in beside or b in beside:
            middle = np.linspace(0.3, 0.7, 9)[:, None]
            across, down = (places[a] * (1 - middle) + places[b] * middle).round().astype(int).T
            rows = down.clip(0, away.shape[0] - 1)
            furthest = max(furthest, float(away[rows, across.clip(0, away.shape[1] - 1)].max()))
    return furthest / usual
