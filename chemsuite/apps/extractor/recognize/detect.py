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

"""Where the chemical drawings on a page are: DECIMER Segmentation's Mask R-CNN (Rajan et al.,
J. Cheminform. 2021, 13, 20) with its networks in ONNX Runtime.

The networks are three: ``backbone`` (features and region proposals), ``boxes`` and ``masks``.
Suppression, pooling and the boxes' arithmetic are numpy here, checked against the original on 124
pages (``docs/extractor/m0-review.md``). Adapted from DECIMER Segmentation and the Matterport
Mask R-CNN (both MIT, ``data/LICENSE-DECIMER-Segmentation.txt``).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .models import Networks
from .pictures import resized

SIDE = 1024
MEAN = np.array([123.7, 116.8, 103.9], np.float32)
SCALES = (32, 64, 128, 256, 512)
STRIDES = (4, 8, 16, 32, 64)
RATIOS = np.array([0.5, 1, 2])
SPREAD = np.array([0.1, 0.1, 0.2, 0.2], np.float32)
#: proposals looked at, and kept, and how much two may overlap
LOOKED_AT, PROPOSED, PROPOSAL_OVERLAP = 6000, 500, 0.7
#: found drawings: at most so many, so certain, and overlapping no more than this
MOST, CERTAIN, OVERLAP = 100, 0.75, 0.3


@dataclass(frozen=True, eq=False)
class Region:
    """A drawing's place: a box (top, left, bottom, right) in pixels, and which of its pixels."""

    box: tuple[int, int, int, int]
    inside: np.ndarray


class Detector:
    def __init__(self, networks: Networks) -> None:
        self._backbone = networks.session("detector_backbone")
        self._boxes = networks.session("detector_boxes")
        self._masks = networks.session("detector_masks")
        self._anchors = _anchors()

    def find(self, picture: np.ndarray) -> list[Region]:
        """The drawings on a page (RGB), the most certain first."""
        high, wide = picture.shape[:2]
        given, window = _squared(picture)
        *pyramid, chance, shifts = self._backbone.run(None, {"given": given[None]})
        chance = chance[0, :, 1]
        order = np.argsort(-chance, kind="stable")[:LOOKED_AT]
        places = np.clip(moved(self._anchors[order], shifts[0, order] * SPREAD), 0, 1)
        places = places[suppressed(places, chance[order], PROPOSED, PROPOSAL_OVERLAP)]
        said, shifts = self._run(self._boxes, pooled(pyramid, places, 7))
        said, shifts = said[: len(places)], shifts[: len(places)]
        good = np.flatnonzero((said.argmax(axis=1) == 1) & (said[:, 1] >= CERTAIN))
        exact = moved(places[good], shifts[good, 1] * SPREAD)
        exact = np.clip(exact, np.tile(window[:2], 2), np.tile(window[2:], 2))
        exact = exact[suppressed(exact, said[good, 1], MOST, OVERLAP)]
        if not len(exact):
            return []
        (masks,) = self._run(self._masks, pooled(pyramid, exact, 14))
        size = np.tile(window[2:] - window[:2], 2)
        boxes = _pixels((exact - np.tile(window[:2], 2)) / size, (high, wide))
        regions = []
        for box, mask in zip(boxes.tolist(), masks[:, :, :, 1], strict=False):
            top, left, low, right = box
            if low > top and right > left:
                inside = resized(mask, low - top, right - left) >= 0.5
                regions.append(Region((top, left, low, right), inside))
        return regions

    @staticmethod
    def _run(network, crops: np.ndarray) -> list[np.ndarray]:
        """Some networks take a fixed number of crops: empty ones are added."""
        wanted = network.get_inputs()[0].shape[1]
        if isinstance(wanted, int) and len(crops) < wanted:
            spare = np.zeros((wanted - len(crops), *crops.shape[1:]), crops.dtype)
            crops = np.concatenate((crops, spare))
        return [made[0] for made in network.run(None, {"given": crops[None]})]


def _squared(picture: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The page in a square as the network takes it (BGR), and where in it, 0 to 1."""
    high, wide = picture.shape[:2]
    scale = max(1.0, 800 / min(high, wide))
    if round(max(high, wide) * scale) > SIDE:
        scale = SIDE / max(high, wide)
    small = resized(picture, max(1, round(high * scale)), max(1, round(wide * scale)))
    high, wide = small.shape[:2]
    top, left = (SIDE - high) // 2, (SIDE - wide) // 2
    square = np.zeros((SIDE, SIDE, 3), np.float32)
    square[top : top + high, left : left + wide] = small[..., ::-1]
    window = np.array([top, left, top + high, left + wide], np.float32)
    return square - MEAN, _shares(window, (SIDE, SIDE))


def _shares(boxes: np.ndarray, size: tuple[int, int]) -> np.ndarray:
    """Pixel boxes as shares of the picture; the lower right corner is outside the box."""
    scale = np.tile(np.array(size) - 1, 2)
    return ((boxes - np.array([0, 0, 1, 1])) / scale).astype(np.float32)


def _pixels(boxes: np.ndarray, size: tuple[int, int]) -> np.ndarray:
    scale = np.tile(np.array(size) - 1, 2)
    return np.rint(boxes * scale + np.array([0, 0, 1, 1])).astype(int)


def _anchors() -> np.ndarray:
    """The boxes the proposals are shifts of: three shapes at every cell of every level."""
    made = []
    for scale, stride in zip(SCALES, STRIDES, strict=True):
        cells = np.arange(SIDE // stride) * stride
        rows, columns = np.meshgrid(cells, cells, indexing="ij")
        middles = np.stack((rows.ravel(), columns.ravel()), axis=1)[:, None]
        half = 0.5 * np.stack((scale / np.sqrt(RATIOS), scale * np.sqrt(RATIOS)), axis=1)[None]
        made.append(np.concatenate((middles - half, middles + half), axis=2).reshape(-1, 4))
    return _shares(np.concatenate(made), (SIDE, SIDE))


def suppressed(boxes: np.ndarray, scores: np.ndarray, most: int, overlap: float) -> np.ndarray:
    """Which boxes non-maximum suppression keeps, best first."""
    order = np.argsort(-scores, kind="stable")
    area = (boxes[:, 2] - boxes[:, 0]) * (boxes[:, 3] - boxes[:, 1])
    kept: list[int] = []
    while len(order) and len(kept) < most:
        best, rest = order[0], order[1:]
        kept.append(int(best))
        top = np.maximum(boxes[best, :2], boxes[rest, :2])
        end = np.minimum(boxes[best, 2:], boxes[rest, 2:])
        shared = np.prod(np.clip(end - top, 0, None), axis=1)
        order = rest[shared <= overlap * (area[best] + area[rest] - shared)]
    return np.array(kept, np.int64)


def moved(boxes: np.ndarray, shifts: np.ndarray) -> np.ndarray:
    size = boxes[:, 2:] - boxes[:, :2]
    middle = boxes[:, :2] + 0.5 * size + shifts[:, :2] * size
    size = size * np.exp(shifts[:, 2:])
    return np.concatenate((middle - 0.5 * size, middle + 0.5 * size), axis=1)


def pooled(pyramid: list[np.ndarray], boxes: np.ndarray, side: int) -> np.ndarray:
    """Each box sampled ``side`` x ``side``, bilinearly, from the level that suits its size."""
    size = np.sqrt(np.clip(np.prod(boxes[:, 2:] - boxes[:, :2], axis=1), 1e-12, None))
    level = np.clip(4 + np.round(np.log2(size / (224 / SIDE))), 2, 5).astype(int)
    made = np.zeros((len(boxes), side, side, pyramid[0].shape[-1]), np.float32)
    steps = np.linspace(0, 1, side)
    for number, (plane,) in enumerate(pyramid, start=2):
        rows = np.flatnonzero(level == number)
        if not len(rows):
            continue
        high, wide = plane.shape[:2]
        y = (boxes[rows, 0:1] + steps * (boxes[rows, 2:3] - boxes[rows, 0:1])) * (high - 1)
        x = (boxes[rows, 1:2] + steps * (boxes[rows, 3:4] - boxes[rows, 1:2])) * (wide - 1)
        top, left = np.floor(y).astype(int), np.floor(x).astype(int)
        low, right = np.minimum(top + 1, high - 1), np.minimum(left + 1, wide - 1)
        down = (y - top)[:, :, None, None].astype(np.float32)
        along = (x - left)[:, None, :, None].astype(np.float32)
        upper = _cells(plane, top, left) * (1 - along) + _cells(plane, top, right) * along
        lower = _cells(plane, low, left) * (1 - along) + _cells(plane, low, right) * along
        made[rows] = upper * (1 - down) + lower * down
    return made


def _cells(plane: np.ndarray, rows: np.ndarray, columns: np.ndarray) -> np.ndarray:
    return plane[rows[:, :, None], columns[:, None, :]]
