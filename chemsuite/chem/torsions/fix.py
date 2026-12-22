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
"""Turning a conformer's red torsions to angles crystals actually show (docs/TORSION_PLAN.md Q5).

Each red bond, worst first, is turned to the peak of its own histogram nearest its angle, and
the conformer is then relaxed with MMFF94 (UFF where MMFF has no parameters, as
:mod:`chemsuite.chem.conformers.etkdg` does) while every bond turned so far is held there, so the
clash the turn makes is taken up by the rest of the molecule. A turn is kept only if it leaves
the conformer with fewer red bonds and turns no other bond red; otherwise it is put back and
the bond is reported as refused.

Only the torsions move and relax: atoms are neither added nor removed, so atom indices, and
the bonds the views name, are the conformer's own throughout.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from . import histogram
from .bonds import Torsion, torsions
from .graded import signed
from .library import Library, shipped
from .rotate import turned
from .score import RED, BondScore, Thresholds, score, strain

MAX_ITERS = 500  # minimization steps per turn
#: how far either side of the angle a held torsion may move while the rest of the molecule does
TOLERANCE = 0.1
FORCE = 1000.0  # kcal/mol/rad² on a held torsion: enough that it does not drift
MMFF94, UFF = "MMFF94", "UFF"


@dataclass(frozen=True)
class Turn:
    """One bond turned: its angles before and after, on [0, 360) as the score reads them."""

    bond: tuple[int, int]
    before: float
    after: float


@dataclass(frozen=True)
class Fixed:
    """What :func:`fix` made of one conformer. *mol* is a copy of the molecule with that
    conformer turned and relaxed (the other conformers untouched), or the molecule itself when
    nothing was kept. *refused* holds the red bonds that could not be fixed: no statistics, no
    peak to turn to, or a turn that made another bond red."""

    mol: Chem.Mol
    turns: tuple[Turn, ...]
    refused: tuple[tuple[int, int], ...]
    strain_before: float
    strain_after: float
    red_before: int
    red_after: int
    force_field: str  # "MMFF94", "UFF", or "" when neither has parameters

    @property
    def changed(self) -> bool:
        return bool(self.turns)


def peaks(hist: np.ndarray, floor: float) -> tuple[np.ndarray, np.ndarray]:
    """The angles of *hist*'s local maxima that reach *floor* of its highest point, and their
    relative heights. Each angle is refined between bin centers by fitting a parabola to the
    peak and its neighbors."""
    row = np.asarray(hist, np.float64)
    top = row.max() if row.size else 0.0
    if top <= 0.0:
        return np.empty(0), np.empty(0)
    rel = row / top
    before, after = np.roll(rel, 1), np.roll(rel, -1)
    found = np.flatnonzero((rel >= before) & (rel > after) & (rel >= floor))
    if not len(found):
        return np.empty(0), np.empty(0)
    low, high = rel[(found - 1) % histogram.BINS], rel[(found + 1) % histogram.BINS]
    curve = low - 2.0 * rel[found] + high
    shift = np.where(curve < 0.0, 0.5 * (low - high) / np.where(curve < 0.0, curve, 1.0), 0.0)
    angles = (histogram.CENTERS[found] + np.clip(shift, -0.5, 0.5) * histogram.WIDTH) % 360.0
    return angles, rel[found]


def nearest_peak(hist: np.ndarray, angle: float, floor: float) -> float | None:
    """The peak of *hist* closest to *angle* around the circle (the taller one of two equally
    close), or None when the histogram has no peak that reaches *floor*."""
    angles, heights = peaks(hist, floor)
    if not len(angles):
        return None
    away = np.abs((angles - angle + 180.0) % 360.0 - 180.0)
    best = int(np.lexsort((-heights, np.round(away, 6)))[0])
    return float(angles[best])


def _relax(mol: Chem.Mol, conf_id: int, held: dict, max_iters: int) -> str:
    """Minimize conformer *conf_id* in place with each quadruple of *held* kept at its angle.
    Returns the force field used, or "" when neither MMFF94 nor UFF has parameters for the
    molecule (the turn then stands on its own)."""
    properties = AllChem.MMFFGetMoleculeProperties(mol)
    if properties is not None and AllChem.MMFFHasAllMoleculeParams(mol):
        field = AllChem.MMFFGetMoleculeForceField(mol, properties, confId=conf_id)
        constrain, name = field.MMFFAddTorsionConstraint, MMFF94
    elif AllChem.UFFHasAllMoleculeParams(mol):
        field = AllChem.UFFGetMoleculeForceField(mol, confId=conf_id)
        constrain, name = field.UFFAddTorsionConstraint, UFF
    else:
        return ""
    for quad, angle in held.values():
        a, b, c, d = (int(i) for i in quad)
        # RDKit reads a constraint on (-180, 180); an angle at the far side of the circle is
        # written as the negative one, which is the same dihedral.
        degrees = signed(angle)
        degrees = degrees + 360.0 if degrees <= -180.0 + TOLERANCE else degrees
        degrees = degrees - 360.0 if degrees >= 180.0 - TOLERANCE else degrees
        constrain(a, b, c, d, False, degrees - TOLERANCE, degrees + TOLERANCE, FORCE)
    field.Minimize(maxIts=max_iters)
    return name


def _spoiled(before: dict[tuple[int, int], str], now: list[BondScore]) -> bool:
    """Whether a bond that was not red has turned red."""
    return any(s.grade == RED and before.get(s.bond) != RED for s in now)


def _angle_of(scores: list[BondScore], bond: tuple[int, int]) -> float:
    return next(s.angle for s in scores if s.bond == bond)


def fix(
    mol: Chem.Mol,
    library: Library | None = None,
    conf_id: int = -1,
    thresholds: Thresholds | None = None,
    *,
    max_iters: int = MAX_ITERS,
) -> Fixed:
    """Turn the red torsions of one conformer of *mol* to the nearest common angle, relaxing
    the molecule around each turn. The molecule handed in is never changed."""
    library = library or shipped()
    thresholds = thresholds or Thresholds()
    found = torsions(mol)
    start = score(mol, library, conf_id, thresholds, found=found)
    was = {s.bond: s.grade for s in start}
    work = mol
    turns: list[Turn] = []
    refused: list[tuple[int, int]] = []
    held: dict[tuple[int, int], tuple[tuple[int, ...], float]] = {}
    reds = sum(grade == RED for grade in was.values())
    field = ""
    for target in sorted((s for s in start if s.grade == RED), key=lambda s: -s.strain):
        turn = _turn_to(work, found, target, library, thresholds, conf_id)
        if turn is None:
            refused.append(target.bond)
            continue
        trial, quad, wanted = turn
        held[target.bond] = (quad, wanted)
        used = _relax(trial, conf_id, held, max_iters)
        now = score(trial, library, conf_id, thresholds, found=found)
        left = sum(s.grade == RED for s in now)
        if left >= reds or _spoiled(was, now):
            held.pop(target.bond)
            refused.append(target.bond)
            continue
        work, reds, field = trial, left, used or field
        turns.append(Turn(target.bond, target.angle, _angle_of(now, target.bond)))
    end = start if work is mol else score(work, library, conf_id, thresholds, found=found)
    return Fixed(
        work,
        tuple(turns),
        tuple(refused),
        strain(start),
        strain(end),
        sum(grade == RED for grade in was.values()),
        reds,
        field,
    )


def _turn_to(
    mol: Chem.Mol,
    found: list[Torsion],
    target: BondScore,
    library: Library,
    thresholds: Thresholds,
    conf_id: int,
) -> tuple[Chem.Mol, tuple[int, ...], float] | None:
    """A copy of *mol* with *target*'s bond at the nearest peak of its histogram, the
    quadruple turned and the angle turned to; None when there is no peak to turn to."""
    torsion = next(t for t in found if t.bond == target.bond)
    match = library.match(torsion)
    if match is None:
        return None
    quad = torsion.quads[match.position][0]  # the quadruple the bond's score reads
    hist = library.hist[match.row].astype(np.float64)
    wanted = nearest_peak(hist, target.angle, thresholds.green)
    if wanted is None:
        return None
    return turned(mol, conf_id, quad, wanted), quad, wanted
