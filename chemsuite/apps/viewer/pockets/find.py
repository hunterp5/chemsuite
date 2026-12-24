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
"""A structure's pockets: the whole search, from atoms to a ranked result.

**What is searched is the receptor**: the polymer, its ligands, waters and ions taken away
first (:attr:`~.model.Options.keep_hetero` keeps them), because a holo structure must be
searched as the apo form it would be docked into — otherwise a bound ligand fills its own site
and the pocket is not there to find. Hydrogens are left out always, so that a prepared
structure and a raw one give the same pockets.

**The ranking is by the number of alpha spheres**, the volume breaking a tie: the more of the
wall a cluster covers, the more room there is for a ligand. It is a geometric ranking and it
says nothing about whether a drug would bind: that is what each pocket's ``druggability``
measure is for (:mod:`.score`), which is worked out once every pocket is measured because two
of its descriptors are normalized over the pockets of the same protein. The ranking is left as
it is, since the P0 gates were measured against it.

*stop* is called between the steps and between pockets, and may raise to cancel; a search is
one whole-dataset result, so there is no partial to keep.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

from ..structure.model import AMINO, NUCLEIC, Structure
from . import alpha, cluster, descriptors, score
from .model import Options, Pocket, Pockets, frozen

#: the residue kinds a pocket is looked for in: the polymer, never what binds in it
RECEPTOR_KINDS = (AMINO, NUCLEIC)
#: the atomic number above which an atom is heavy; 0 is an atom of unknown element, which is
#: kept, because leaving it out would open a hole in the wall where it stands
HYDROGEN = 1


def receptor_atoms(structure: Structure, keep_hetero: bool) -> np.ndarray:
    """Which atoms of *structure* a search looks at: its heavy receptor atoms, and the heavy
    atoms of everything else as well with *keep_hetero*."""
    heavy = structure.element != HYDROGEN
    if keep_hetero:
        return heavy
    return heavy & np.isin(structure.atom_kind, RECEPTOR_KINDS)


def find_pockets(
    structure: Structure,
    options: Options | None = None,
    model: int = 0,
    stop: Callable[[], None] | None = None,
) -> Pockets:
    """The pockets of *structure*'s *model*, best first."""
    options = options or Options()
    atoms = np.flatnonzero(receptor_atoms(structure, options.keep_hetero))
    if len(atoms) < alpha.FEWEST_ATOMS:
        return Pockets.none(options)
    xyz = structure.xyz(model)[atoms]
    spheres = alpha.alpha_spheres(
        xyz, structure.element[atoms], options.smallest, options.largest, stop
    )
    parts = cluster.pockets_of(
        spheres,
        options.join,
        options.fewest_spheres,
        stop,
        rejoin=options.rejoin,
        touches=options.rejoin_touches,
        under=options.rejoin_under,
    )
    found = []
    for part in parts:
        if stop is not None:
            stop()
        found.append(_pocket(structure, atoms, spheres, part, options))
    _add_druggability(found)
    found.sort(key=lambda p: (-p.score, -p.measures["volume"]))
    return Pockets(found=tuple(found), options=options)


def _add_druggability(found: list[Pocket]) -> None:
    """Score every pocket of this protein for druggability, in place.

    It comes last because two of its three descriptors are normalized over the pockets of the
    same protein, so no pocket can be scored until they are all measured
    (:mod:`.score`, `docs/pockets/p3-review.md`). The ranking is untouched: it is the sphere
    count, which is what the P0 gates were measured against.
    """
    density = score.normalized([p.measures["hydrophobic_density"] for p in found])
    polarity = score.normalized([p.measures["polarity"] for p in found])
    for pocket, d1, d3 in zip(found, density, polarity, strict=True):
        pocket.measures["density_normalized"] = d1
        pocket.measures["polarity_normalized"] = d3
        pocket.measures["druggability"] = score.drug_score(
            d1, pocket.measures["hydrophobicity"], d3
        )


def _pocket(
    structure: Structure,
    atoms: np.ndarray,
    spheres: alpha.Spheres,
    part: np.ndarray,
    options: Options,
) -> Pocket:
    """One cluster of spheres, measured and named."""
    xyz, radius = spheres.xyz[part], spheres.radius[part]
    apolar = spheres.apolar[part]
    lining = atoms[np.unique(spheres.contacts[part].reshape(-1))]
    measures = descriptors.measure(xyz, radius, apolar, options.samples, options.seed)
    residues = np.unique(structure.residue_of[lining])
    names = [str(name) for name in structure.res_name[residues]]
    measures["lining_atoms"] = float(len(lining))
    measures["lining_residues"] = float(len(residues))
    measures["hydrophobicity"] = score.hydrophobicity(names)
    measures["polarity"] = score.polarity(names)
    return Pocket(
        sphere_xyz=frozen(np.ascontiguousarray(xyz)),
        sphere_radius=frozen(np.ascontiguousarray(radius)),
        apolar=frozen(np.ascontiguousarray(apolar)),
        atom_uids=frozen(np.ascontiguousarray(structure.uid[lining], dtype=np.int64)),
        measures=measures,
        score=measures["spheres"],
    )
