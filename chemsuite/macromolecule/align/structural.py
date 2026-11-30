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
"""Residue correspondences from structure, for the consistency library (ALIGN_PLAN A3).

Two chains with coordinates (one anchor atom per sequence position, NaN where unmodelled) are
superposed on the pairs their sequence posteriors are sure of, then realigned on distance: a
dynamic programme over a TM-score-like closeness ``1 / (1 + (d / d0)^2)`` (Zhang & Skolnick,
Proteins 2004, 57, 702, for d0), refitted on the close pairs, a few rounds. The pairs closer
than :data:`CLOSE` after the last round are the correspondences.
"""

from __future__ import annotations

import numba
import numpy as np

from .kernels import gotoh

#: rounds of fit, realign
ROUNDS = 3
#: the DP's gap open on the closeness scale (TM-align's 0.6) and extension (none)
GAP_OPEN, GAP_EXTEND = 0.6, 0.0
#: pairs closer than this (Å) are refitted on and kept
FIT, CLOSE = 5.0, 4.0
#: the posterior a sequence pair needs to seed the first fit
SEED = 0.5
#: fewest pairs a fit is made from
MIN_PAIRS = 3


@numba.njit(cache=True, nogil=True)
def kabsch(mobile, reference):  # pragma: no cover - compiled
    """``(rotation, shift)`` that best move the mobile points onto the reference."""
    k = mobile.shape[0]
    pm = np.zeros(3)
    qm = np.zeros(3)
    for i in range(k):
        pm += mobile[i]
        qm += reference[i]
    pm /= k
    qm /= k
    h = (mobile - pm).T @ (reference - qm)
    u, _s, vt = np.linalg.svd(h)
    rotation = vt.T @ u.T
    if np.linalg.det(rotation) < 0:
        flip = np.eye(3)
        flip[2, 2] = -1.0
        rotation = vt.T @ flip @ u.T
    return rotation, qm - rotation @ pm


@numba.njit(cache=True, nogil=True)
def d0(length):  # pragma: no cover - compiled
    """TM-score's distance scale for a chain of ``length`` residues (Å, at least 0.5)."""
    if length <= 21:
        return 0.5
    return max(0.5, 1.24 * (length - 15.0) ** (1.0 / 3.0) - 1.8)


@numba.njit(cache=True, nogil=True)
def correspond(xa, xb, seed_a, seed_b, rounds):  # noqa: C901 - one loop of fits  # pragma: no cover
    """Structural pairs of chains a and b: ``(rows of a, rows of b, closeness)``, empty when
    fewer than :data:`MIN_PAIRS` seed pairs have coordinates."""
    n, m = xa.shape[0], xb.shape[0]
    empty_i = np.zeros(0, np.int64)
    empty_w = np.zeros(0)
    va = np.ones(n, np.bool_)
    vb = np.ones(m, np.bool_)
    for i in range(n):
        va[i] = not np.isnan(xa[i, 0])
    for j in range(m):
        vb[j] = not np.isnan(xb[j, 0])
    fa = np.zeros(len(seed_a), np.int64)
    fb = np.zeros(len(seed_a), np.int64)
    count = 0
    for k in range(len(seed_a)):
        if va[seed_a[k]] and vb[seed_b[k]]:
            fa[count] = seed_a[k]
            fb[count] = seed_b[k]
            count += 1
    if count < MIN_PAIRS:
        return empty_i, empty_i, empty_w
    rotation, shift = kabsch(xb[fb[:count]], xa[fa[:count]])
    scale = d0(min(va.sum(), vb.sum()))
    row_open = np.full(n + 1, GAP_OPEN)
    row_extend = np.full(n + 1, GAP_EXTEND)
    col_open = np.full(m + 1, GAP_OPEN)
    col_extend = np.full(m + 1, GAP_EXTEND)
    row_open[0] = row_open[n] = col_open[0] = col_open[m] = 0.0
    ones_n = np.ones(n)
    ones_m = np.ones(m)
    close = np.zeros((n, m))
    dist = np.full((n, m), np.inf)
    path_a = empty_i
    path_b = empty_i
    for _ in range(rounds):
        moved = xb @ rotation.T + shift
        for i in range(n):
            for j in range(m):
                if va[i] and vb[j]:
                    d2 = 0.0
                    for c in range(3):
                        diff = xa[i, c] - moved[j, c]
                        d2 += diff * diff
                    dist[i, j] = np.sqrt(d2)
                    close[i, j] = 1.0 / (1.0 + d2 / (scale * scale))
                else:
                    dist[i, j] = np.inf
                    close[i, j] = 0.0
        _, path_a, path_b = gotoh(close, row_open, row_extend, col_open, col_extend,
                                  ones_n, ones_m, False)  # fmt: skip
        count = 0
        for k in range(len(path_a)):
            i, j = path_a[k], path_b[k]
            if i >= 0 and j >= 0 and dist[i, j] < FIT:
                count += 1
        if count < MIN_PAIRS:
            break
        fa = np.zeros(count, np.int64)
        fb = np.zeros(count, np.int64)
        count = 0
        for k in range(len(path_a)):
            i, j = path_a[k], path_b[k]
            if i >= 0 and j >= 0 and dist[i, j] < FIT:
                fa[count] = i
                fb[count] = j
                count += 1
        rotation, shift = kabsch(xb[fb], xa[fa])
    # the pairs of the last path that the last fit keeps close
    moved = xb @ rotation.T + shift
    out_a = np.zeros(len(path_a), np.int64)
    out_b = np.zeros(len(path_a), np.int64)
    out_w = np.zeros(len(path_a))
    count = 0
    for k in range(len(path_a)):
        i, j = path_a[k], path_b[k]
        if i < 0 or j < 0 or not (va[i] and vb[j]):
            continue
        d2 = 0.0
        for c in range(3):
            diff = xa[i, c] - moved[j, c]
            d2 += diff * diff
        if d2 < CLOSE * CLOSE:
            out_a[count] = i
            out_b[count] = j
            out_w[count] = 1.0 / (1.0 + d2 / (scale * scale))
            count += 1
    return out_a[:count], out_b[:count], out_w[:count]


@numba.njit(cache=True, nogil=True)
def seeds(post, floor):  # pragma: no cover - compiled
    """The pairs with a posterior above ``floor`` (above 0.5 they are always consistent)."""
    n, m = post.shape
    count = 0
    for i in range(n):
        for j in range(m):
            if post[i, j] > floor:
                count += 1
    sa = np.zeros(count, np.int64)
    sb = np.zeros(count, np.int64)
    count = 0
    for i in range(n):
        for j in range(m):
            if post[i, j] > floor:
                sa[count] = i
                sb[count] = j
                count += 1
    return sa, sb


#: the seed floors tried, the best fit (most summed closeness) kept; the lower ones only while
#: the pairs found cover less than :data:`ENOUGH` of the shorter chain
SEED_FLOORS = (0.5, 0.2, 0.05)
ENOUGH = 0.5


@numba.njit(cache=True, nogil=True)
def best(post, xa, xb, rounds):  # pragma: no cover - compiled
    """:func:`correspond` seeded from the posteriors at each of :data:`SEED_FLOORS` in turn,
    until one covers :data:`ENOUGH`; the result with the most summed closeness."""
    out_a = np.zeros(0, np.int64)
    out_b = np.zeros(0, np.int64)
    out_w = np.zeros(0)
    shorter = min(xa.shape[0], xb.shape[0])
    for floor in SEED_FLOORS:
        if len(out_a) >= ENOUGH * shorter:
            break
        sa, sb = seeds(post, floor)
        pa, pb, pw = correspond(xa, xb, sa, sb, rounds)
        if pw.sum() > out_w.sum():
            out_a, out_b, out_w = pa, pb, pw
    return out_a, out_b, out_w
