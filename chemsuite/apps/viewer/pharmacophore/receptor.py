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
"""A hypothesis from a complex: what the pocket actually asked of the ligand that is in it.

This is **interaction-only**, which is the difference from CDPKit's
``InteractionPharmacophoreGenerator`` (``docs/pharmacophore/h0-review.md``): a feature appears
where the complex shows an interaction, not for every acceptor the ligand happens to carry. It is
what a chemist draws in a pocket, and what LigandScout's structure-based mode produces.

Every interaction ``apps/viewer/ligands/interactions.find`` reports becomes a feature on the
**ligand** side, placed on the ligand's atom (a ring's center for the π interactions) and directed
at the partner:

=========================== ==========================================================
Hydrogen bond               D or A, whichever end the ligand is, directed at the partner
Salt bridge                 P or N, by the ligand's charge
π-stacking, cation–π        R on the ligand's ring with its normal, or P for a ligand cation
Hydrophobic contact         H
Halogen bond                XB, along C–X
Metal contact               ML
Water bridge                D or A, **off by default**
=========================== ==========================================================

Water bridges are off because they have no counterpart in any other engine's hypothesis and a
pocket's waters may or may not be kept on binding: they are offered (``water_bridges=True``) as
features the chemist can take or leave.

**Exclusion spheres** come from the pocket's own heavy atoms within :data:`EXCLUSION_NEAR` of the
ligand, waters left out (a water is displaceable), each of :data:`EXCLUSION_RADIUS`; one that
would swallow a ligand atom is dropped, so the ligand that made the hypothesis still fits it.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from chemsuite.apps.viewer.ligands import features as perceived
from chemsuite.apps.viewer.ligands import interactions, molecules
from chemsuite.apps.viewer.structure.model import AMINO, WATER, Structure
from chemsuite.chem.pharmacophore import perceive
from chemsuite.chem.pharmacophore.model import (
    ACCEPTOR,
    DONOR,
    FROM_RECEPTOR,
    HALOGEN,
    HYDROPHOBE,
    METAL,
    NAMES,
    NEGATIVE,
    POSITIVE,
    RING,
    Exclusion,
    Feature,
    Hypothesis,
)

#: pocket atoms this far from a ligand atom become exclusion spheres, Å. chemsuite's own
#: choice: 4.0 Å put 31 to 55 spheres around the five complexes of
#: ``docs/pharmacophore/h0-review.md``, where CDPKit's generator put 20 to 69
EXCLUSION_NEAR = 4.0
#: the radius of one, Å
EXCLUSION_RADIUS = 1.2
#: an atom nearer a ligand atom than this is a clash, not a wall, and is left out
EXCLUSION_CLEAR = 1.6


def residue_of_code(structure: Structure, code: str) -> int:
    """The residue of a ligand's three-letter code: the one with the most atoms where a
    structure holds several copies."""
    wanted = [
        residue
        for residue in range(structure.n_residues)
        if str(structure.res_name[residue]) == code
        and int(structure.res_kind[residue]) not in (AMINO, WATER)
    ]
    if not wanted:
        raise ValueError(f"no residue {code} in the structure")
    return max(wanted, key=lambda residue: _size(structure, residue))


def _size(structure: Structure, residue: int) -> int:
    span = structure.atoms_of(residue)
    return int(span.stop - span.start)


def from_complex(
    structure: Structure,
    ligand: int | str,
    active: np.ndarray | None = None,
    model: int = 0,
    smiles: dict[int, str] | None = None,
    water_bridges: bool = False,
    exclusions: bool = True,
    name: str = "",
    exclusion_radius: float = EXCLUSION_RADIUS,
    exclusion_near: float = EXCLUSION_NEAR,
) -> Hypothesis:
    """The hypothesis the bound *ligand* (a residue index, or its three-letter code) satisfies.

    *active*, *model* and *smiles* are passed straight through to
    :func:`~.features.features` and :func:`~.interactions.find`, so an altloc choice, an NMR
    model and a ligand's known bond orders all carry over. *exclusion_radius* is how wide each
    exclusion sphere is and *exclusion_near* how far from the ligand they are taken.
    """
    s = structure
    residue = residue_of_code(s, ligand) if isinstance(ligand, str) else int(ligand)
    if active is None:
        active = s.active()
    query = interactions.ligand_query(s, residue) & active & (s.element != 1)
    if not query.any():
        raise ValueError(f"{s.residue_label(residue)} has no atoms to work from")
    near = interactions.nearby(s, query, active, model)
    found = interactions.find(s, query, active, model, smiles)
    mine = perceived.features(s, query, active, model, smiles)
    theirs = perceived.features(s, near, active, model, smiles)
    xyz = s.xyz(model).astype(np.float64)
    neighbors = _neighbors(s)
    own = _own_features(s, residue, active, model, smiles)
    features: dict[tuple[str, tuple[int, ...]], Feature] = {}
    for k in range(len(found)):
        if not query[int(found.a[k])]:
            continue  # a water bridge's far leg: the ligand is not on this side of it
        asked = _asked(s, found, k, mine, theirs, xyz, neighbors, water_bridges)
        if asked is not None:
            key, feature = _place(asked, own, xyz, neighbors)
            features.setdefault(key, feature)
    entry = s.meta.get("id", "")
    return Hypothesis(
        name=name or (f"{s.res_name[residue]} in {entry}" if entry else str(s.res_name[residue])),
        features=tuple(features.values()),
        exclusions=(
            _exclusions(s, query, near, xyz, exclusion_radius, exclusion_near) if exclusions else ()
        ),
        made=FROM_RECEPTOR,
        source=f"{s.res_name[residue]} {s.residue_label(residue)}",
    )


def _own_features(
    s: Structure,
    residue: int,
    active: np.ndarray,
    model: int,
    smiles: dict[int, str] | None,
) -> dict[tuple[str, int], tuple[Feature, tuple[int, ...]]]:
    """The ligand's **own** perceived features (:func:`~.perceive.located`), by the type and the
    atom each covers.

    A hypothesis puts its features where these are, so a conformer of the same ligand perceived
    on its own meets them exactly: a hydrophobic contact on a phenyl's carbon becomes the ring's
    lumped center, not that carbon, which is where perception would look for it.
    """
    try:
        mol = molecules.to_mol(
            s, residue, smiles=(smiles or {}).get(residue), active=active, model=model
        ).mol
    except (ValueError, RuntimeError):
        return {}
    index = [s.index_of_uid[atom.GetIntProp("uid")] for atom in mol.GetAtoms()]
    out: dict[tuple[str, int], tuple[Feature, tuple[int, ...]]] = {}
    for feature, atoms in perceive.located(mol):
        mapped = tuple(sorted(index[atom] for atom in atoms))
        for atom in mapped:
            out.setdefault((feature.kind, atom), (feature, mapped))
    return out


@dataclass(frozen=True)
class _Asked:
    """What one interaction asks of a ligand: a type, the atoms it is on, a direction and a
    plain-words origin."""

    kind: str
    atoms: tuple[int, ...]
    direction: np.ndarray | None
    origin: str


def _place(
    asked: _Asked,
    own: dict[tuple[str, int], tuple[Feature, tuple[int, ...]]],
    xyz: np.ndarray,
    neighbors: dict[int, list[int]],
) -> tuple[tuple[str, tuple[int, ...]], Feature]:
    """One interaction's feature, on the ligand's own perceived feature where it has one.

    Where it has none — an ML on an atom perception does not call a ligator, a D on an oxygen it
    calls an acceptor only — the feature is still made, on the atom itself, but marked
    **optional**: nothing the ligand's own perception produces could ever meet it, so a required
    one would make the hypothesis unsatisfiable.
    """
    angle = perceive.cone(asked.kind, asked.atoms[0], neighbors)
    hit = next((own[(asked.kind, atom)] for atom in asked.atoms if (asked.kind, atom) in own), None)
    if hit is not None:
        feature, members = hit
        return (asked.kind, members), Feature.make(
            asked.kind,
            feature.center,
            asked.direction if asked.direction is not None else feature.vector,
            angle=angle,
            label=NAMES[asked.kind],
            origin=asked.origin,
        )
    return (asked.kind, tuple(sorted(asked.atoms))), Feature.make(
        asked.kind,
        xyz[list(asked.atoms)].mean(axis=0),
        asked.direction,
        angle=angle,
        label=NAMES[asked.kind],
        origin=f"{asked.origin} (not one of the ligand's own features)",
        optional=True,
    )


def _asked(
    s: Structure,
    found: interactions.Interactions,
    k: int,
    mine: perceived.Features,
    theirs: perceived.Features,
    xyz: np.ndarray,
    neighbors: dict[int, list[int]],
    water_bridges: bool,
) -> _Asked | None:
    """What one interaction asks of the ligand, or ``None`` where it asks nothing."""
    kind = int(found.kind[k])
    a, b = int(found.a[k]), int(found.b[k])
    origin = interactions.describe(s, found, k)
    towards = xyz[b] - xyz[a]
    if kind == interactions.HBOND or (kind == interactions.WATER_BRIDGE and water_bridges):
        return _Asked(_polar_side(found, k, a, b, mine, theirs, xyz), (a,), towards, origin)
    if kind == interactions.SALT_BRIDGE:
        return _Asked(POSITIVE if a in mine.positive else NEGATIVE, (a,), None, origin)
    if kind == interactions.HYDROPHOBIC:
        return _Asked(HYDROPHOBE, (a,), None, origin)
    if kind == interactions.HALOGEN:
        carbons = [n for n in neighbors.get(a, ()) if int(s.element[n]) == 6]
        return _Asked(HALOGEN, (a,), None if not carbons else xyz[a] - xyz[carbons[0]], origin)
    if kind == interactions.METAL:
        return _Asked(METAL, (a,), None, origin)
    if kind in (interactions.PI_STACK, interactions.CATION_PI):
        return _pi(a, mine, xyz, np.asarray(found.end[k], float), origin)
    return None


def _polar_side(
    found: interactions.Interactions,
    k: int,
    a: int,
    b: int,
    mine: perceived.Features,
    theirs: perceived.Features,
    xyz: np.ndarray,
) -> str:
    """Whether the ligand donates (D) or accepts (A). Where a hydrogen was seen, the line starts
    or ends at it and says so (``interactions._hbonds``); where none was, an atom that can donate
    is read as donating."""
    if not np.allclose(found.start[k], xyz[a], atol=1e-3):
        return DONOR
    if not np.allclose(found.end[k], xyz[b], atol=1e-3):
        return ACCEPTOR
    if a in mine.donors and b in theirs.acceptors | theirs.waters:
        return DONOR
    return ACCEPTOR


def _pi(
    a: int,
    mine: perceived.Features,
    xyz: np.ndarray,
    partner: np.ndarray,
    origin: str,
) -> _Asked | None:
    """π-stacking, and a cation–π the ligand's ring or its cation makes. ``a`` is the ligand's
    atom: a ring's first atom, or the cation."""
    ring = next((r for r in mine.rings if r[0] == a), None)
    if ring is None:
        return _Asked(POSITIVE, (a,), None, origin) if a in mine.positive else None
    points = xyz[list(ring)]
    center = points.mean(axis=0)
    normal = np.linalg.svd(points - center)[2][2]
    if normal @ (partner - center) < 0.0:
        normal = -normal  # pointed at the partner; the matcher reads it either way about
    return _Asked(RING, tuple(sorted(ring)), normal, origin)


def _neighbors(s: Structure) -> dict[int, list[int]]:
    out: dict[int, list[int]] = {}
    heavy = s.element != 1
    for a, b in s.bonds.tolist():
        if heavy[a] and heavy[b]:
            out.setdefault(a, []).append(b)
            out.setdefault(b, []).append(a)
    return out


def _exclusions(
    s: Structure,
    query: np.ndarray,
    near: np.ndarray,
    xyz: np.ndarray,
    radius: float = EXCLUSION_RADIUS,
    within: float = EXCLUSION_NEAR,
) -> tuple[Exclusion, ...]:
    """The pocket's heavy atoms as spheres, *radius* wide and taken *within* this far of the
    ligand: waters left out, as is any atom bonded to the ligand (a covalent anchor is not a
    wall) or closer to it than :data:`EXCLUSION_CLEAR`, which would swallow the ligand that
    made the hypothesis."""
    wall = near & (s.element != 1) & (s.res_kind[s.residue_of] != WATER)
    atoms = np.flatnonzero(wall)
    if not atoms.size:
        return ()
    bonded = {b for a, b in s.bonds.tolist() if query[a]} | {
        a for a, b in s.bonds.tolist() if query[b]
    }
    distance = cKDTree(xyz[query]).query(xyz[atoms])[0]
    keep = (distance > EXCLUSION_CLEAR) & (distance <= within)
    return tuple(
        Exclusion.make(xyz[atom], radius) for atom in atoms[keep].tolist() if atom not in bonded
    )
