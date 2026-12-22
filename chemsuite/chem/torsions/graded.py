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
"""One conformer's rotatable bonds graded for showing: each bond's score with its histogram,
worst first, and the names and colors the views give grades and bases. Shared by the
Browser's torsion mode and the Macromolecule Viewer's."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from rdkit import Chem

from .bonds import Torsion, torsions
from .library import Library
from .score import AMBER, GREEN, NO_DATA, RED, BondScore, score

#: a grade's color, on the structure and in the plot
COLORS = {
    GREEN: (0.18, 0.63, 0.30),
    AMBER: (0.96, 0.62, 0.08),
    RED: (0.85, 0.16, 0.16),
    NO_DATA: (0.62, 0.62, 0.62),
}
GRADE_NAMES = {GREEN: "Green", AMBER: "Amber", RED: "Red", NO_DATA: "No data"}
#: what a bond's histogram was read at, most specific first
BASIS = {
    4: "Two shells",
    3: "One shell",
    2: "Elements",
    1: "Bond atoms",
    0: "Hybridization",
    -1: "",
}
WORST_FIRST = {RED: 0, AMBER: 1, GREEN: 2, NO_DATA: 3}


@dataclass(frozen=True)
class Graded:
    """One bond of the conformer shown: its torsion, its score and its histogram (None: no
    statistics)."""

    torsion: Torsion
    score: BondScore
    hist: np.ndarray | None
    position: int = -1  # which of the torsion's keys the library matched (-1: none)


def grade_conformer(mol: Chem.Mol, conf_id: int, library: Library) -> list[Graded]:
    """Every rotatable bond of one conformer, worst first."""
    found = torsions(mol)
    out = []
    for t, s in zip(found, score(mol, library, conf_id, found=found), strict=True):
        match = library.match(t)
        hist = library.hist[match.row].astype(np.float64) if match is not None else None
        out.append(Graded(t, s, hist, match.position if match is not None else -1))
    return sorted(out, key=lambda g: (WORST_FIRST[g.score.grade], -g.score.strain))


def signed(angle: float) -> float:
    """An angle on [0, 360) as chemists write it, on (-180, 180]."""
    return angle - 360.0 if angle > 180.0 else angle
