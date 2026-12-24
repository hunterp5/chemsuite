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

#: Å: how near one apolar alpha sphere must be to another to count toward the hydrophobic
#: density. chemsuite's own, a little above the joining distance, so that the measure says
#: something about packing rather than repeating the clustering.
NEARBY = 4.5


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


def hydrophobic_density(xyz: np.ndarray, apolar: np.ndarray, nearby: float = NEARBY) -> float:
    """The mean number of apolar alpha spheres within *nearby* Å of an apolar one (itself not
    counted): how tightly the pocket's hydrophobic part is packed. Zero without apolar
    spheres."""
    centers = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)[np.asarray(apolar, dtype=bool)]
    if len(centers) < 2:
        return 0.0
    tree = cKDTree(centers)
    return float(np.mean([len(found) - 1 for found in tree.query_ball_point(centers, nearby)]))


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
        "hydrophobic_density": hydrophobic_density(centers, is_apolar),
    }
