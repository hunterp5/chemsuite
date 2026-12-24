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
"""One surface grid contoured a block at a time, so that a fine grid need not fit in memory.

A grid fine enough to show a pocket's detail is tens of millions of points, and the surface
is built from several arrays of that size at once; the whole of it is never needed, because
only the points near the surface say anything. The grid is therefore cut into blocks, each
contoured on its own and thrown away, and what is kept is the handful of vertices in it.

**Every cell of the grid belongs to exactly one block, and so does every quad**, which is
what makes the blocks fit together with nothing to stitch:

- a block holds the cells ``lo <= cell < hi``, and keeps the vertices of those cells alone;
- a quad lies across one grid edge and has four cells around it. It belongs to the block that
  owns the lowest-numbered of the four. Its other three may be a neighbor's, so the vertex a
  quad names is found by its cell, over all the blocks, once they are all built.

A block is given the points of its own cells and *margin* more on every side, because a value
near the edge of a block is not right until its neighborhood is there too (how much is the
caller's to say: the molecular surface reads the grid as far as the probe's radius away).
That padding is why two blocks can each work out the same cell, and why a cell is kept by its
owner alone rather than by whoever reaches it first.

What a block holds, and how it is contoured, is the caller's: this module knows only which
cells are whose. The caller is :mod:`.surface`, which it therefore does not import.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator

import numpy as np

#: the most grid points one block may hold, padding and all. This, and not how fine the grid
#: is, is what a build costs in memory: the arrays the caller makes for a block are a few
#: times this many points, and only one block is held at a time.
BLOCK_POINTS = 4_000_000

#: what :func:`contoured` asks of its caller: the grid points ``lo <= point < hi`` contoured,
#: as :func:`.surface.nets` gives it — each vertex's cell, the vertices in that block's own
#: index units, and the quads over them — or None when no surface is in that block at all,
#: which is most of them
Piece = Callable[[np.ndarray, np.ndarray], "tuple[np.ndarray, np.ndarray, np.ndarray] | None"]


def edge(margin: int, points: int | None = None) -> int:
    """How many cells a block should span along each axis, so that it and its *margin* of
    padding stay under *points* grid points (:data:`BLOCK_POINTS` by default, read when
    asked so that a caller may lower it).

    The padding is the whole overhead of working in blocks — it is worked out and thrown
    away — so the blocks are made as large as the budget allows: at a margin of 13 points,
    blocks of 8 cells would be 35 times the work and blocks of 170 only half as much again.
    """
    side = int(round((BLOCK_POINTS if points is None else points) ** (1 / 3)))
    return max(side - 1 - 2 * margin, 1)


def spans(cells: np.ndarray, edge: int) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """*cells* split into blocks of at most *edge* cells along each axis: the first cell of
    each and the one past its last, so that every cell is in exactly one block."""
    starts = [np.arange(0, max(int(n), 1), edge) for n in cells]
    for i in starts[0]:
        for j in starts[1]:
            for k in starts[2]:
                lo = np.array([i, j, k])
                yield lo, np.minimum(lo + edge, cells)


def contoured(
    shape: np.ndarray,
    piece: Piece,
    margin: int,
    stop: Callable[[], None] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """The contour of a grid of *shape* points: its vertices, in the grid's own index units,
    and the quads over them.

    *piece* is asked for one block at a time, padded by *margin* points and clipped to the
    grid. *stop* is called once per block, before the work, and may raise to cancel.
    """
    shape = np.asarray(shape, np.int64)
    cells = shape - 1
    if (cells < 1).any():
        return np.zeros((0, 3)), np.zeros((0, 4), np.int64)
    ids: list[np.ndarray] = []
    places: list[np.ndarray] = []
    corners: list[np.ndarray] = []
    for lo, hi in spans(cells, edge(margin)):
        if stop is not None:
            stop()
        _block(shape, cells, piece, margin, lo, hi, ids, places, corners)
    if not ids:
        return np.zeros((0, 3)), np.zeros((0, 4), np.int64)
    return _together(np.concatenate(ids), np.concatenate(places), np.concatenate(corners))


def _block(
    shape: np.ndarray,
    cells: np.ndarray,
    piece: Piece,
    margin: int,
    lo: np.ndarray,
    hi: np.ndarray,
    ids: list[np.ndarray],
    places: list[np.ndarray],
    corners: list[np.ndarray],
) -> None:
    """Contours one block and adds what it owns to *ids*, *places* and *corners*."""
    low = np.maximum(lo - margin, 0)
    high = np.minimum(hi + 1 + margin, shape)
    answer = piece(low, high)
    if answer is None:
        return
    cell_of, vertices, quads = answer
    if not len(vertices):
        return
    cell_of = cell_of + low  # the block's cells, in the whole grid's numbering
    mine = ((cell_of >= lo) & (cell_of < hi)).all(axis=1)
    numbered = np.ravel_multi_index(tuple(cell_of.T), tuple(cells))
    ids.append(numbered[mine])
    places.append(vertices[mine] + low)
    if not len(quads):
        return
    # a quad belongs to the block that owns the lowest-numbered of its four cells
    around = numbered[quads]
    owned = around.min(axis=1)
    lowest = np.array(np.unravel_index(owned, tuple(cells))).T
    corners.append(around[((lowest >= lo) & (lowest < hi)).all(axis=1)])


def _together(
    ids: np.ndarray, places: np.ndarray, corners: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """The blocks' vertices in one array, and their quads over it. No cell is in two blocks'
    keep, so the vertices need no merging: they are only put in order, and the cells the
    quads name are looked up in it."""
    order = np.argsort(ids, kind="stable")
    ids, places = ids[order], places[order]
    if not len(corners):
        return places, np.zeros((0, 4), np.int64)
    found = np.searchsorted(ids, corners)
    return places, found
