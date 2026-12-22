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
"""Each rotatable bond's angle read against the library: green, amber, red or no data.

A bond's relative frequency is its histogram's height at the bond's angle, over the
histogram's highest point, averaged over the equivalent atom quadruples it is measured from.
Its statistical strain is -RT ln of that (floored), summed over the molecule: a ranking of how
unusual the torsions are, not an energy.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from rdkit import Chem

from . import histogram
from .bonds import Torsion, dihedrals, torsions
from .library import Library

GREEN, AMBER, RED, NO_DATA = "green", "amber", "red", "none"
RT = 0.0019872 * 298.15  # kcal/mol: only to put the statistical strain on a familiar scale
FLOOR = 1e-3


@dataclass(frozen=True)
class Thresholds:
    """Relative frequency at or above *green* is green, below *red* is red, between is amber."""

    green: float = 0.2
    red: float = 0.02


@dataclass(frozen=True)
class BondScore:
    bond: tuple[int, int]
    angle: float  # from the first quadruple at the level used
    relative: float
    grade: str
    strain: float
    level: int  # -1: no data
    count: float


def grade(relative: float, thresholds: Thresholds) -> str:
    if relative >= thresholds.green:
        return GREEN
    return RED if relative < thresholds.red else AMBER


def score_torsion(
    torsion: Torsion, xyz: np.ndarray, library: Library, thresholds: Thresholds
) -> BondScore:
    found = library.match(torsion)
    if found is None:
        angle = float(dihedrals(xyz, torsion.quads[-1][:1])[0])
        return BondScore(torsion.bond, angle, math.nan, NO_DATA, 0.0, -1, 0.0)
    angles = dihedrals(xyz, torsion.quads[found.position])
    hist = library.hist[found.row].astype(np.float64)
    rel = float(histogram.at(hist, angles).mean())
    return BondScore(
        torsion.bond,
        float(angles[0]),
        rel,
        grade(rel, thresholds),
        -RT * math.log(max(rel, FLOOR)),
        found.level,
        found.count,
    )


def score(
    mol: Chem.Mol,
    library: Library,
    conf_id: int = -1,
    thresholds: Thresholds | None = None,
    found: list[Torsion] | None = None,
) -> list[BondScore]:
    """Every rotatable bond of one conformer of *mol*; *found* reuses :func:`torsions`."""
    thresholds = thresholds or Thresholds()
    xyz = np.asarray(mol.GetConformer(conf_id).GetPositions(), np.float64)
    found = torsions(mol) if found is None else found
    return [score_torsion(t, xyz, library, thresholds) for t in found]


def strain(scores: list[BondScore]) -> float:
    return float(sum(s.strain for s in scores))


def conformer_strains(
    mol: Chem.Mol, library: Library, found: list[Torsion] | None = None
) -> np.ndarray:
    """The statistical strain of every conformer of *mol*, in stored order, in one pass (each
    bond is matched once; only the angles differ between conformers)."""
    conformers = mol.GetConformers()
    total = np.zeros(len(conformers))
    if not conformers:
        return total
    xyz = np.stack([np.asarray(c.GetPositions(), np.float64) for c in conformers])
    for torsion in torsions(mol) if found is None else found:
        match = library.match(torsion)
        if match is None:
            continue
        angles = dihedrals(xyz, torsion.quads[match.position])  # (conformers, quads)
        rel = histogram.at(library.hist[match.row].astype(np.float64), angles).mean(axis=1)
        total += -RT * np.log(np.maximum(rel, FLOOR))
    return total
