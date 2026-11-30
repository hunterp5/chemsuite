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
"""How conserved each column of an alignment is: the Jensen-Shannon divergence of the column's
residues from the background, times the share of the column that is not a gap (Capra & Singh,
Bioinformatics 2007, 23, 1875).

Sequences are weighted by Henikoff & Henikoff's position-based weights (J. Mol. Biol. 1994,
243, 574), so near-copies count less. The background is what BLOSUM62 implies
(:func:`.matrices.background`). Scores run from 0 (a column like the background, or all
gaps) to 1 (one residue throughout, rare in the background).
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from . import matrices

#: what every residue count starts from, so no frequency is zero (Capra & Singh's value)
PSEUDOCOUNT = 1e-6
_GAP = -1
_OTHER = -2


def _codes(rows: Sequence[str]) -> np.ndarray:
    """(sequences, columns) index into the 20 standard letters; -1 a gap, -2 anything else."""
    letters = matrices.matrix().letters[:20]
    index = {ch: i for i, ch in enumerate(letters)}
    out = np.full((len(rows), len(rows[0]) if rows else 0), _OTHER, np.int64)
    for s, row in enumerate(rows):
        for c, ch in enumerate(row.upper()):
            out[s, c] = _GAP if ch in "-." else index.get(ch, _OTHER)
    return out


def henikoff_weights(codes: np.ndarray) -> np.ndarray:
    """Position-based sequence weights, summing to 1: each column shares one unit among its
    distinct residues, then equally among the sequences holding each."""
    n, width = codes.shape
    weights = np.zeros(n)
    for c in range(width):
        column = codes[:, c]
        present = column >= 0
        if not present.any():
            continue
        kinds, counts = np.unique(column[present], return_counts=True)
        share = dict(zip(kinds.tolist(), counts.tolist(), strict=True))
        for s in np.flatnonzero(present):
            weights[s] += 1.0 / (len(kinds) * share[int(column[s])])
    total = weights.sum()
    return weights / total if total > 0 else np.full(n, 1.0 / max(n, 1))


def scores(rows: Sequence[str], weights: np.ndarray | None = None) -> np.ndarray:
    """The conservation of each column of gapped, equal-length ``rows`` (``-`` or ``.`` for a
    gap), in [0, 1]."""
    if not rows:
        return np.zeros(0)
    if len({len(r) for r in rows}) != 1:
        raise ValueError("the rows of an alignment must have one length")
    codes = _codes(rows)
    weights = henikoff_weights(codes) if weights is None else np.asarray(weights, float)
    background = np.asarray(matrices.background(), dtype=np.float64)
    background = background / background.sum()
    out = np.zeros(codes.shape[1])
    total = weights.sum()
    for c in range(codes.shape[1]):
        column = codes[:, c]
        counts = np.full(20, PSEUDOCOUNT)
        held = column >= 0
        np.add.at(counts, column[held], weights[held])
        p = counts / counts.sum()
        mix = 0.5 * (p + background)
        divergence = (
            0.5 * (p * np.log2(p / mix)).sum()
            + 0.5 * (background * np.log2(background / mix)).sum()
        )
        gaps = weights[column == _GAP].sum() / total if total > 0 else 1.0
        out[c] = divergence * (1.0 - gaps)
    return out
