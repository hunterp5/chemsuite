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

"""Each found drawing whole and alone: the network's masks are rough, so one grows to all the ink
connected to it and drops the ink that is not. Rules of tables are no part of a drawing.

After DECIMER Segmentation's mask expansion (MIT, ``data/LICENSE-DECIMER-Segmentation.txt``),
with its search for lines at any slant replaced by one for level and upright ones."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage

from .detect import Region
from .pictures import gray

#: darker than this is ink
INK = 0.72 * 255
#: ink closer than a page's width over this is connected
REACH = 185
#: a drawing's box grown by this is longer than any line in it
ROOM = 1.1
#: a line this much of the largest drawing's length that crosses no drawing is a rule or text
RULE = 0.25
#: breaks in it (pixels) that do not end it
BREAK = 10
#: a line that touches nothing, this much of a drawing's length, at least this long and at most this
#: thick (pixels), is a table's: cells above and below it are drawings of their own
ALL_ALONG, LONG, THICK = 0.9, 90, 12
#: what is left of one beside such a line is no drawing when it is smaller (pixels)
SMALL = 20
#: ink this close (pixels) to a molecule is of it; what is farther is its counterion if it is this
#: large beside it, or else text
APART = 8
ITS_OWN = 0.4
#: drawings whose tops are this close (pixels) stand in one row
ROW = 50


@dataclass(frozen=True, eq=False)
class Cutout:
    box: tuple[int, int, int, int]  # top, left, bottom, right on the page, in pixels
    picture: np.ndarray  # RGB, white where the page holds something else


def cut_out(page: np.ndarray, regions: list[Region]) -> list[Cutout]:
    """The drawings at *regions*, in reading order; those that are one drawing come once."""
    if not regions:
        return []
    reach = max(2, page.shape[1] // REACH)
    ink = gray(page) <= INK
    near = ndimage.maximum_filter(ink, size=reach, mode="constant", cval=0)
    highest = max(int(ROOM * (r.box[2] - r.box[0])) for r in regions)
    widest = max(int(ROOM * (r.box[3] - r.box[1])) for r in regions)
    lines = _lines(near, widest, 1) | _lines(near, highest, 0)
    taken = np.zeros_like(ink)
    for region in regions:
        top, left, low, right = region.box
        taken[top:low, left:right] |= region.inside
    shortest = int(RULE * max(widest, highest))
    rules = _rules(ink, taken, shortest) | _rules(ink.T, taken.T, shortest).T
    near &= ~(lines | ndimage.maximum_filter(rules, size=reach + 1, mode="constant", cval=0))
    parts, _ = ndimage.label(near, structure=np.ones((3, 3)))
    places = ndimage.find_objects(parts)
    made: dict[tuple, Cutout] = {}
    for region in regions:
        box, inside = _grown(region, parts, places)
        if not inside.any():
            continue
        top, left, low, right = box
        picture = page[top:low, left:right].copy()
        picture[~inside] = 255
        for one in _parted(Cutout(box, picture)):
            made.setdefault((one.box, one.picture.tobytes()), one)
    return _in_reading_order(list(made.values()))


def _parted(one: Cutout) -> list[Cutout]:
    """*one* without the rules of a table in it, and in as many drawings as they part it into."""
    ink = gray(one.picture) <= INK
    parts, _ = ndimage.label(ink, structure=np.ones((3, 3)))
    for number, (down, across) in enumerate(ndimage.find_objects(parts), 1):
        sides = down.stop - down.start, across.stop - across.start
        for axis in (0, 1):
            long, thick = sides[1 - axis], sides[axis]
            if long < max(LONG, ALL_ALONG * ink.shape[1 - axis]) or thick > THICK:
                continue
            picture = one.picture.copy()
            picture[ndimage.binary_dilation(parts == number, np.ones((3, 3)), iterations=2)] = 255
            at = (down, across)[axis]
            halves = [np.s_[: at.start], np.s_[at.stop :]]
            cuts = [half if axis == 0 else (np.s_[:], half) for half in halves]
            made = [
                _tight(picture[cut], one.box, half.start or 0, axis)
                for cut, half in zip(cuts, halves, strict=True)
            ]
            whole = [half for half in made if half is not None]
            return [piece for half in whole for piece in _parted(half)] or [one]
    return [one]


def _tight(picture: np.ndarray, box: tuple, start: int, axis: int) -> Cutout | None:
    """The drawing in a part of another that begins *start* pixels into it; None for a speck."""
    ink = gray(picture) <= INK
    rows, columns = np.flatnonzero(ink.any(axis=1)), np.flatnonzero(ink.any(axis=0))
    if not len(rows) or max(rows[-1] - rows[0], columns[-1] - columns[0]) < SMALL:
        return None
    # the gray at the edges of the ink stays
    top, left = max(0, int(rows[0]) - 1), max(0, int(columns[0]) - 1)
    held = picture[top : int(rows[-1]) + 2, left : int(columns[-1]) + 2]
    down, along = box[0] + top + (start if axis == 0 else 0), box[1] + left + (start if axis else 0)
    return Cutout((down, along, down + held.shape[0], along + held.shape[1]), held)


def molecule(ink: np.ndarray) -> np.ndarray:
    """What of a drawing's *ink* is the molecule, and a little around it: not a number that stands
    by itself."""
    near = ndimage.maximum_filter(ink, size=2 * APART + 1, mode="constant", cval=0)
    parts, count = ndimage.label(near, structure=np.ones((3, 3)))
    if not count:
        return near
    sizes = np.bincount(parts.ravel())
    sizes[0] = 0
    return (sizes > ITS_OWN * sizes.max())[parts]


def _lines(near: np.ndarray, length: int, axis: int) -> np.ndarray:
    """Ink in unbroken runs longer than any drawing."""
    size = 2 * length - 1
    if size >= near.shape[axis]:
        return np.zeros_like(near)
    core = ndimage.minimum_filter1d(near, size, axis=axis, mode="constant", cval=1)
    return ndimage.maximum_filter1d(core, size, axis=axis, mode="constant", cval=0)


def _rules(ink: np.ndarray, taken: np.ndarray, shortest: int) -> np.ndarray:
    """Level runs of ink, short breaks included, at least *shortest* long and with none of the
    middle of them in a drawing (*taken*)."""
    found = np.zeros_like(ink)
    rows, columns = np.nonzero(ink)
    if not len(rows):
        return found
    new = np.ones(len(rows), bool)
    new[1:] = (np.diff(rows) != 0) | (np.diff(columns) > BREAK + 1)
    first = np.flatnonzero(new)
    last = np.append(first[1:], len(rows)) - 1
    long = columns[last] - columns[first] >= shortest
    row, start, end = rows[first[long]], columns[first[long]], columns[last[long]]
    crossing = np.zeros(len(row), bool)
    for share in np.arange(1, 6) / 6:
        crossing |= taken[row, (start + share * (end - start)).astype(int)]
    for r, a, b in zip(row[~crossing], start[~crossing], end[~crossing], strict=True):
        found[r, a : b + 1] = True
    return found


def _grown(region: Region, parts: np.ndarray, places: list) -> tuple[tuple, np.ndarray]:
    """The connected ink that the middle of the region touches; the region itself if none."""
    rows, columns = (np.flatnonzero(region.inside.any(axis=axis)) for axis in (1, 0))
    if not len(rows):
        return region.box, region.inside
    inside = region.inside[rows[0] : rows[-1] + 1, columns[0] : columns[-1] + 1]
    top, left = region.box[0] + int(rows[0]), region.box[1] + int(columns[0])
    high, wide = inside.shape
    down, along = int((high - 1) * 0.1), int((wide - 1) * 0.1)
    middle = np.s_[down : high - down, along : wide - along]
    here = parts[top : top + high, left : left + wide]
    touched = np.unique(here[middle][inside[middle]])
    touched = touched[touched > 0]
    if not len(touched):
        return (top, left, top + high, left + wide), inside
    boxes = [places[number - 1] for number in touched]
    top, left = min(b[0].start for b in boxes), min(b[1].start for b in boxes)
    low, right = max(b[0].stop for b in boxes), max(b[1].stop for b in boxes)
    return (top, left, low, right), np.isin(parts[top:low, left:right], touched)


def _in_reading_order(found: list[Cutout]) -> list[Cutout]:
    rows: list[list[Cutout]] = []
    for one in sorted(found, key=lambda c: c.box[0]):
        if rows and one.box[0] - rows[-1][-1].box[0] < ROW:
            rows[-1].append(one)
        else:
            rows.append([one])
    return [one for row in rows for one in sorted(row, key=lambda c: c.box[1])]
