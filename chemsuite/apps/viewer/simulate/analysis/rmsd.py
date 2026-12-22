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

"""RMSD and RMSF of any atoms, each frame fitted on any others (MD_ANALYSIS_PLAN, Definitions).

Every frame is fitted at once (a Kabsch fit per frame, the 3×3 SVDs batched), mass-unweighted,
as cpptraj's ``rms nomass`` and ``atomicfluct``:

* **RMSD** of the measured atoms against a reference, after fitting each frame's fit atoms onto
  the reference's. The reference is the first frame, the structure, or the **average**
  structure, found by fitting onto the first frame, averaging, and fitting onto the average
  until it moves less than :data:`SETTLED` Å (at most :data:`ROUNDS` times).
* **RMSF** of each measured atom about its mean position, the frames fitted on the fit atoms
  onto the average structure; per residue, the mean of its atoms'.
"""

from __future__ import annotations

import numpy as np

#: Å: the average structure is settled once a round moves it less than this
SETTLED = 1e-4
#: the most rounds of fitting onto the average
ROUNDS = 10
#: frames fitted at a time (bounds the memory a long run's fit takes)
CHUNK = 2048


def transforms(moving: np.ndarray, reference: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rotations ``(k, 3, 3)`` and translations ``(k, 3)`` that best move each of *moving*
    ``(k, m, 3)`` onto *reference* ``(m, 3)``: ``x @ R.T + t``."""
    moving = np.asarray(moving, dtype=np.float64)
    reference = np.asarray(reference, dtype=np.float64)
    p_mean = moving.mean(axis=1)
    q_mean = reference.mean(axis=0)
    p = moving - p_mean[:, None, :]
    q = reference - q_mean
    h = p.transpose(0, 2, 1) @ q  # (k, 3, 3); a batched product, not einsum's slow loop
    u, _s, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(np.einsum("kji,klj->kil", vt, u)))  # det(V Uᵀ)
    d[d == 0] = 1.0
    flip = np.ones((len(moving), 3))
    flip[:, 2] = d
    rotation = np.einsum("kji,kj,klj->kil", vt, flip, u)  # V diag(1, 1, d) Uᵀ
    translation = q_mean - np.einsum("kij,kj->ki", rotation, p_mean)
    return rotation, translation


def apply(points: np.ndarray, rotation: np.ndarray, translation: np.ndarray) -> np.ndarray:
    """*points* ``(k, m, 3)`` moved by each frame's transform."""
    return points @ rotation.transpose(0, 2, 1) + translation[:, None, :]


def fitted(frames: np.ndarray, reference: np.ndarray, on: np.ndarray, of: np.ndarray) -> np.ndarray:
    """The atoms *of* of every frame ``(k, n, 3)``, each frame fitted on the atoms *on* onto
    *reference* ``(n, 3)``: ``(k, len(of), 3)``, float64."""
    out = np.empty((len(frames), len(of), 3))
    target = np.asarray(reference, dtype=np.float64)[on]
    for start in range(0, len(frames), CHUNK):
        chunk = np.asarray(frames[start : start + CHUNK], dtype=np.float64)
        rotation, translation = transforms(chunk[:, on], target)
        out[start : start + len(chunk)] = apply(chunk[:, of], rotation, translation)
    return out


def average(frames: np.ndarray, on: np.ndarray) -> np.ndarray:
    """The average structure ``(n, 3)`` of *frames*, fitted on the atoms *on* (see the module
    docstring)."""
    every = np.arange(frames.shape[1])
    reference = np.asarray(frames[0], dtype=np.float64)
    for _ in range(ROUNDS):
        mean = fitted(frames, reference, on, every).mean(axis=0)
        moved = float(np.sqrt(((mean[on] - reference[on]) ** 2).sum(axis=1).mean()))
        reference = mean
        if moved < SETTLED:
            break
    return reference


def rmsd(frames: np.ndarray, reference: np.ndarray, of: np.ndarray, on: np.ndarray) -> np.ndarray:
    """The RMSD (Å) of the atoms *of* against *reference*, one per frame, each frame fitted on
    the atoms *on*."""
    moved = fitted(frames, reference, on, of)
    target = np.asarray(reference, dtype=np.float64)[of]
    return np.sqrt(((moved - target[None]) ** 2).sum(axis=2).mean(axis=1))


def rmsf(frames: np.ndarray, of: np.ndarray, on: np.ndarray) -> np.ndarray:
    """The RMSF (Å) of each atom *of* about its mean position, the frames fitted on the atoms
    *on* onto their average structure."""
    moved = fitted(frames, average(frames, on), on, of)
    return np.sqrt(((moved - moved.mean(axis=0)[None]) ** 2).sum(axis=2).mean(axis=0))


def per_residue(values: np.ndarray, residue_of: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The residues of the atoms whose *values* these are, in order, and each one's mean."""
    residues, inverse = np.unique(residue_of, return_inverse=True)
    sums = np.bincount(inverse, weights=values, minlength=len(residues))
    return residues, sums / np.bincount(inverse, minlength=len(residues))
