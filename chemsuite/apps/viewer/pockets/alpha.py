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
"""The alpha spheres: a sphere through four atoms that holds no fifth.

Delaunay's tessellation of the atom centers (scipy's, over Qhull) has exactly that property —
**the circumsphere of a Delaunay tetrahedron contains no other point of the set** — so the
spheres are its tetrahedra's circumspheres and nothing has to be checked against the other
atoms. The radius says where the sphere sits: small inside the packed protein, large out in
open solvent, and in between on the wall of a cavity. Keeping the ones between
:data:`~.model.SMALLEST` and :data:`~.model.LARGEST` leaves the walls alone (Le Guilloux,
Schmidtke & Tuffery, *BMC Bioinformatics* 10:168, 2009, §Methods).

Radii are of the atom *centers*, not of their van der Waals spheres: an alpha sphere's size is
a measure of how far apart its four atoms stand, which is what the bounds above are set for.
Hydrogens are left out by the caller (:mod:`.find`), so that a structure with them and one
without give the same spheres.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from scipy.spatial import Delaunay, QhullError

#: elements whose atoms count as apolar: carbon and sulfur.
APOLAR_ELEMENTS = (6, 16)
#: how many of an alpha sphere's four contact atoms must be apolar for the sphere to count as
#: apolar, and those are what a hydrophobic pocket is made of. Three, not four: measured against
#: the apolar proportion fpocket reports, where four gives a mean share of 0.07 against its 0.35
#: and three gives 0.35 (`docs/pockets/p3-review.md`).
APOLAR_CONTACTS = 3
#: a tetrahedron flatter than this, measured as its volume over the cube of its longest edge,
#: has no circumsphere worth solving for: it is dropped rather than solved near-singularly.
#: A regular tetrahedron's figure is about 0.118.
FLATTEST = 1e-6
#: Delaunay needs five points in general position for a three-dimensional tessellation
FEWEST_ATOMS = 5


@dataclass(frozen=True)
class Spheres:
    """The alpha spheres of one structure: centers (m, 3) and radii (m) in Å, the four atoms
    each touches (m, 4) as indices into the atoms it was given, and which are apolar (m)."""

    xyz: np.ndarray
    radius: np.ndarray
    contacts: np.ndarray
    apolar: np.ndarray

    def __len__(self) -> int:
        return len(self.radius)

    @classmethod
    def none(cls) -> Spheres:
        return cls(
            xyz=np.zeros((0, 3)),
            radius=np.zeros(0),
            contacts=np.zeros((0, 4), dtype=np.int64),
            apolar=np.zeros(0, dtype=bool),
        )


def tessellate(xyz: np.ndarray) -> np.ndarray:
    """The Delaunay tetrahedra of the points *xyz* (n, 3), as (t, 4) point indices.

    Fewer than :data:`FEWEST_ATOMS` points, or points that all lie in one plane, have no
    tessellation in three dimensions: there are no pockets in them, and none is an error.
    """
    points = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)
    if len(points) < FEWEST_ATOMS:
        return np.zeros((0, 4), dtype=np.int64)
    try:
        mesh = Delaunay(points)
    except QhullError:  # flat or otherwise degenerate input: no tetrahedra, not a failure
        return np.zeros((0, 4), dtype=np.int64)
    return np.asarray(mesh.simplices, dtype=np.int64).reshape(-1, 4)


def circumspheres(xyz: np.ndarray, tetrahedra: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The circumsphere of each tetrahedron: its center (t, 3) and radius (t), NaN where the
    tetrahedron is flatter than :data:`FLATTEST`.

    The center is equidistant from all four corners, so for each of the other three corners
    ``2 (p_i - p_0) · c = |p_i|² - |p_0|²`` — three linear equations solved for all the
    tetrahedra at once.
    """
    points = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)
    cells = np.asarray(tetrahedra, dtype=np.int64).reshape(-1, 4)
    centers = np.full((len(cells), 3), np.nan)
    radii = np.full(len(cells), np.nan)
    if not len(cells):
        return centers, radii
    corners = points[cells]  # (t, 4, 3)
    first = corners[:, 0, :]
    edges = corners[:, 1:, :] - first[:, None, :]  # (t, 3, 3)
    # how flat each tetrahedron is: six times its volume over the cube of its longest edge
    longest = np.sqrt(np.max(np.sum(edges**2, axis=2), axis=1))
    volume = np.abs(np.linalg.det(edges))
    solid = (longest > 0) & (volume > FLATTEST * np.where(longest > 0, longest, 1.0) ** 3)
    if not solid.any():
        return centers, radii
    right = np.sum(corners[solid, 1:, :] ** 2, axis=2) - np.sum(first[solid] ** 2, axis=1)[:, None]
    # (t, 3, 1), so that each tetrahedron's three equations are one column, not a stack
    found = np.linalg.solve(2.0 * edges[solid], right[:, :, None])[:, :, 0]
    centers[solid] = found
    radii[solid] = np.linalg.norm(found - first[solid], axis=1)
    return centers, radii


def alpha_spheres(
    xyz: np.ndarray,
    element: np.ndarray,
    smallest: float,
    largest: float,
    stop: Callable[[], None] | None = None,
) -> Spheres:
    """The alpha spheres of the atoms *xyz* (n, 3) of elements *element* (n) whose radius lies
    between *smallest* and *largest* Å.

    *stop* is called before and after the tessellation, the one slow step, and may raise to
    cancel the search.
    """
    points = np.asarray(xyz, dtype=np.float64).reshape(-1, 3)
    elements = np.asarray(element).reshape(-1)
    if len(elements) != len(points):
        raise ValueError("every atom needs its element")
    if stop is not None:
        stop()
    cells = tessellate(points)
    if stop is not None:
        stop()
    centers, radii = circumspheres(points, cells)
    keep = np.isfinite(radii) & (radii >= smallest) & (radii <= largest)
    if not keep.any():
        return Spheres.none()
    contacts = cells[keep]
    return Spheres(
        xyz=centers[keep],
        radius=radii[keep],
        contacts=contacts,
        apolar=np.isin(elements[contacts], APOLAR_ELEMENTS).sum(axis=1) >= APOLAR_CONTACTS,
    )
