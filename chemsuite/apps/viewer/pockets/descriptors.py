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
"""What a pocket measures, from its alpha spheres alone.

Every descriptor here is geometry: how many spheres, how large, how much of the pocket is
apolar, how tightly its apolar spheres sit together, and what volume their union encloses.
None of them needs a residue scale, so none of them is waiting on a number chemsuite does not
have (see `docs/POCKET_PLAN.md` on the residue-based hydrophobicity and polarity scores, and
the druggability score, which P0 leaves out).

The volume is Monte Carlo over the union of the spheres — there is no closed form for the
union of overlapping spheres — with the sampling fixed by :attr:`~.model.Options.seed`, so two
runs of the same search give the same number. Its error falls as the square root of the
sample count: 20,000 samples put a pocket of a few hundred Å³ within about 2% of itself.
"""

from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

#: Å: how far apart two apolar alpha spheres may be, beyond the sum of their radii, and still
#: count as overlapping. Zero: the paper's own test is that they overlap, and the measurement
#: against fpocket's reported densities put this reading ahead of a fixed cutoff
#: (`docs/pockets/p3-review.md`).
TOUCHING = 0.0


def volume(xyz: np.ndarray, radius: np.ndarray, samples: int, seed: int) -> float:
    """The volume (Å³) of the union of the spheres *xyz* (m, 3) with radii *radius* (m), by
    *samples* Monte Carlo points from the sphere's bounding box, drawn from *seed*."""
    centers = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)
    radii = np.asarray(radius, dtype=np.float64).reshape(-1)
    if not len(centers):
        return 0.0
    low = (centers - radii[:, None]).min(axis=0)
    high = (centers + radii[:, None]).max(axis=0)
    box = float(np.prod(high - low))
    if box <= 0.0:
        return 0.0
    points = np.random.default_rng(seed).uniform(low, high, size=(samples, 3))
    inside = np.zeros(samples, dtype=bool)
    for center, r in zip(centers, radii, strict=True):
        inside |= np.sum((points - center) ** 2, axis=1) <= r**2
    return box * float(inside.mean())


def hydrophobic_density(
    xyz: np.ndarray, radius: np.ndarray, apolar: np.ndarray, slack: float = TOUCHING
) -> float:
    """The mean number of apolar alpha spheres one apolar sphere overlaps, itself not counted:
    how tightly the pocket's hydrophobic part is packed, and the first of the three descriptors
    the druggability score reads (:mod:`.score`).

    Two spheres overlap when their centers are nearer than the sum of their radii (plus *slack*,
    normally none), which is the test Schmidtke & Barril's descriptor is defined by. Zero for a
    pocket with fewer than two apolar spheres.
    """
    keep = np.asarray(apolar, dtype=bool).reshape(-1)
    centers = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)[keep]
    radii = np.asarray(radius, dtype=np.float64).reshape(-1)[keep]
    if len(centers) < 2:
        return 0.0
    reach = float(radii.max()) * 2.0 + slack
    tree = cKDTree(centers)
    counted = 0
    for one, (center, r) in enumerate(zip(centers, radii, strict=True)):
        near = np.asarray(tree.query_ball_point(center, reach), dtype=np.int64)
        near = near[near != one]
        if not len(near):
            continue
        apart = np.linalg.norm(centers[near] - center, axis=1)
        counted += int(np.count_nonzero(apart < radii[near] + r + slack))
    return counted / len(centers)


def measure(xyz: np.ndarray, radius: np.ndarray, apolar: np.ndarray, samples: int, seed: int):
    """Every descriptor of one pocket's spheres, as a dict of plain floats."""
    centers = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)
    radii = np.asarray(radius, dtype=np.float64).reshape(-1)
    is_apolar = np.asarray(apolar, dtype=bool).reshape(-1)
    if not len(radii):
        return {
            "spheres": 0.0,
            "apolar_spheres": 0.0,
            "apolar_share": 0.0,
            "mean_radius": 0.0,
            "radius_sd": 0.0,
            "volume": 0.0,
            "hydrophobic_density": 0.0,
        }
    return {
        "spheres": float(len(radii)),
        "apolar_spheres": float(is_apolar.sum()),
        "apolar_share": float(is_apolar.mean()),
        "mean_radius": float(radii.mean()),
        "radius_sd": float(radii.std()),
        "volume": volume(centers, radii, samples, seed),
        "hydrophobic_density": hydrophobic_density(centers, radii, is_apolar),
    }
