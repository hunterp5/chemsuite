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
"""Measuring what a trajectory did: how far the protein, its pocket and the ligand moved.

A minimization needs no superposition — its restraints hold the complex where it started, so
the distance an atom moved *is* how far it moved. Dynamics is the opposite case: production is
unrestrained, so the whole complex translates and tumbles freely, and frames are written
unwrapped (:mod:`~.worker_md`), which keeps molecules whole but keeps that drift. Lysozyme
wanders several ångströms in a nanosecond and rotates as it goes, so an RMSD taken straight
against the first frame measures Brownian motion, not structure.

So every measurement here fits each frame rigidly onto the start first (Kabsch, through
:mod:`chemsuite.superpose.kabsch`) and only then measures:

* the protein on its α-carbons, fitted on the same — "did it unfold?"
* the pocket's heavy atoms, fitted on the α-carbons — "did the site hold its shape?"
* the ligand's heavy atoms, fitted on the **pocket**, not on the ligand — "did it stay put?"
  Fitting on the ligand itself would hide exactly the thing being asked about: a ligand that
  has left the pocket altogether still superposes on itself perfectly.

Qt-free and RDKit-free: numpy, the spec, and the Kabsch fit.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from chemsuite.superpose import kabsch

from .spec import PROTEIN, SystemSpec

#: Å: heavy atoms this near a small molecule's are its pocket. :mod:`~.minimise` measures
#: against the same shell, so the two reports mean the same thing by "pocket".
POCKET = 5.0

#: the α-carbon's atom name in every Amber form of an amino acid
ALPHA = "CA"


@dataclass(frozen=True)
class Motion:
    """How far a run moved, per frame, the rigid drift taken out.

    Each tuple holds one RMSD in ångströms per frame, in the trajectory's order. A selection
    with no atoms — a system with no ligand, say — gives an empty tuple, not zeros.
    """

    protein: tuple[float, ...] = ()  # α-carbons, fitted on themselves
    pocket: tuple[float, ...] = ()  # the pocket's heavy atoms, fitted on the α-carbons
    ligand: tuple[float, ...] = ()  # the ligand's heavy atoms, fitted on the pocket

    @property
    def frames(self) -> int:
        for series in (self.protein, self.pocket, self.ligand):
            if series:
                return len(series)
        return 0

    def last(self, series: tuple[float, ...]) -> float | None:
        """The final frame's value of *series*, or None when it holds nothing."""
        return series[-1] if series else None

    def worst(self, series: tuple[float, ...]) -> float | None:
        """The largest value in *series*, or None when it holds nothing. What a gate reads: a
        ligand that leaves and comes back has still left."""
        return max(series) if series else None

    def to_json(self) -> dict[str, list[float]]:
        return {
            "protein": list(self.protein),
            "pocket": list(self.pocket),
            "ligand": list(self.ligand),
        }


def alpha_carbons(system: SystemSpec) -> np.ndarray:
    """The indices of the protein's α-carbons: what a fold is judged on."""
    wanted = []
    for residue in system.residues:
        if residue.kind != PROTEIN:
            continue
        for i in range(residue.first, residue.first + residue.count):
            if system.name[i] == ALPHA:
                wanted.append(i)
    return np.array(wanted, dtype=int)


def ligand_heavy(system: SystemSpec, only: frozenset[str] | None = None) -> np.ndarray:
    """The indices of the heavy atoms of every small molecule in *system*, or of those whose
    residue label is in *only*. A system spec files a ligand and a crystallization additive
    alike as a small molecule, and five nitrates drifting off a lysozyme are not a ligand
    leaving its pocket: a caller that knows which is which passes the ligands' labels."""
    small = {molecule.residue for molecule in system.molecules}
    wanted = [
        i
        for index, residue in enumerate(system.residues)
        if index in small and (only is None or residue.label in only)
        for i in range(residue.first, residue.first + residue.count)
        if system.element[i] != 1
    ]
    return np.array(wanted, dtype=int)


def pocket_heavy(
    system: SystemSpec, start: np.ndarray, only: frozenset[str] | None = None
) -> np.ndarray:
    """The indices of the protein heavy atoms within :data:`POCKET` of a ligand heavy atom in
    the *start* coordinates — the site as it was before the run, so every frame is measured
    against one definition of it. *only* is :func:`ligand_heavy`'s."""
    ligand = ligand_heavy(system, only)
    if not len(ligand):
        return np.array([], dtype=int)
    heavy = np.array(
        [
            i
            for residue in system.residues
            if residue.kind == PROTEIN
            for i in range(residue.first, residue.first + residue.count)
            if system.element[i] != 1
        ],
        dtype=int,
    )
    if not len(heavy):
        return heavy
    near = cKDTree(start[ligand]).query(start[heavy], distance_upper_bound=POCKET)[0]
    return heavy[near <= POCKET]


def fitted(frame: np.ndarray, reference: np.ndarray, on: np.ndarray) -> np.ndarray:
    """*frame*, moved rigidly so that its atoms *on* sit best on *reference*'s."""
    transform, _rmsd = kabsch.fit(frame[on], reference[on])
    return frame @ transform[:3, :3].T + transform[:3, 3]


def displacement(
    frames: np.ndarray, reference: np.ndarray, of: np.ndarray, on: np.ndarray
) -> tuple[float, ...]:
    """The RMSD of the atoms *of* against *reference*, one value per frame, each frame first
    fitted on the atoms *on*. Empty when either selection is empty."""
    if not len(of) or not len(on):
        return ()
    out = []
    for frame in frames:
        moved = fitted(frame, reference, on)
        out.append(kabsch.rmsd(moved[of], reference[of]))
    return tuple(out)


def motion(
    system: SystemSpec,
    frames: np.ndarray,
    reference: np.ndarray,
    ligands: frozenset[str] | None = None,
) -> Motion:
    """What *frames* did, measured against *reference* (the run's own first coordinates).

    *frames* is ``(n_frames, n_atoms, 3)`` in ångströms, holding the system's own atoms —
    a stripped trajectory's atoms are the complex's, which is what makes it measurable without
    the water. *ligands*, the residue labels of the molecules that count as ligands, leaves
    additives out of both the ligand and the pocket; None counts every small molecule.
    """
    carbons = alpha_carbons(system)
    pocket = pocket_heavy(system, reference, ligands)
    ligand = ligand_heavy(system, ligands)
    return Motion(
        protein=displacement(frames, reference, carbons, carbons),
        pocket=displacement(frames, reference, pocket, carbons),
        ligand=displacement(frames, reference, ligand, pocket if len(pocket) else carbons),
    )
