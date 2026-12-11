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
"""A torsion library: one smoothed, relative histogram per environment key.

Stored as an ``.npz`` read with ``allow_pickle=False``: ``keys`` (hashed keys, sorted, uint64),
``levels`` (uint8), ``counts`` (observations behind each histogram, float32, each compound
weighted so it counts once) and ``hist`` (float16, one row of :data:`histogram.BINS` per key,
highest point 1). Only keys with enough observations are kept, so a key found is a key to use.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .bonds import Torsion


@dataclass(frozen=True)
class Match:
    """The histogram a torsion is read against: its row, level and observation count."""

    row: int
    level: int
    count: float
    position: int  # 0 for the most specific level the torsion has


@dataclass(frozen=True)
class Library:
    keys: np.ndarray
    levels: np.ndarray
    counts: np.ndarray
    hist: np.ndarray

    @classmethod
    def load(cls, path: Path) -> Library:
        with np.load(path, allow_pickle=False) as data:
            return cls(data["keys"], data["levels"], data["counts"], data["hist"])

    def save(self, path: Path) -> None:
        np.savez_compressed(
            path, keys=self.keys, levels=self.levels, counts=self.counts, hist=self.hist
        )

    def __len__(self) -> int:
        return len(self.keys)

    def row_of(self, key: int) -> int:
        """The row of hashed *key*, or -1."""
        i = int(np.searchsorted(self.keys, np.uint64(key)))
        return i if i < len(self.keys) and int(self.keys[i]) == key else -1

    def match(self, torsion: Torsion) -> Match | None:
        """The most specific level of *torsion* the library knows, or None."""
        for position, key in enumerate(torsion.keys):
            row = self.row_of(key)
            if row >= 0:
                return Match(row, int(self.levels[row]), float(self.counts[row]), position)
        return None
