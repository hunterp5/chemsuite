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
"""Functional groups put onto a structure in place of one of its atoms (the Editor pane).

Each group is a name and a SMILES in ``data/groups.json``, chemsuite's own, whose first atom is
the one that bonds to the structure. Its geometry is built once with RDKit (ETKDG, then MMFF
where it has parameters) and kept, so placing the same group again costs only the transform.

:func:`place` replaces a terminal atom — a hydrogen, or any atom with one bond — with the
group: the group's first atom takes the direction the replaced atom had from its neighbor, at
the covalent bond length of the two elements, and the group is turned about that bond to the
angle that keeps it furthest from the rest of the structure. A residue that carries hydrogens
of its own — a prepared ligand — takes the group's hydrogens with it, so the result is ready to
minimise; one with none takes the heavy atoms alone, and Structure ▸ Prepare adds the
hydrogens.

The placed atoms are named by element and a number free in their residue (``C1``, ``O2``), and
take uids above every existing one, so selections and measurements follow the atoms.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, replace
from functools import cache
from importlib import resources

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

from . import edit
from .model import AROMATIC, Structure

#: how far round the new bond the group is turned while looking for room
TURNS = 12
#: a placed atom no nearer than this to the rest of the structure, where a turn can manage it
ROOM = 2.0
_SEED = 0xC5  # the embedding is the same on every machine and every run
_ORDERS = {
    Chem.BondType.SINGLE: 1,
    Chem.BondType.DOUBLE: 2,
    Chem.BondType.TRIPLE: 3,
    Chem.BondType.AROMATIC: AROMATIC,
}


@dataclass(frozen=True)
class Group:
    """A group as built: the elements, the positions (the first atom at the origin, pointing
    along +x from the structure), the bonds between them and their orders, and each atom's
    formal charge.

    The heavy atoms come first, the first of them the one that bonds to the structure, and the
    group's hydrogens follow: :attr:`n_heavy` divides them, and :meth:`heavy_atoms` is the group
    without them, for a structure that carries none."""

    name: str
    element: np.ndarray  # uint8
    xyz: np.ndarray  # float64 (m, 3)
    bonds: np.ndarray  # int64 (k, 2)
    order: np.ndarray  # int8 (k,)
    charge: np.ndarray  # int8 (m,)
    n_heavy: int = 0

    @property
    def n_atoms(self) -> int:
        return len(self.element)

    def heavy_atoms(self) -> Group:
        """The group's heavy atoms alone, its hydrogens and their bonds left out."""
        if self.n_heavy >= self.n_atoms:
            return self
        kept = (self.bonds < self.n_heavy).all(axis=1)
        return replace(
            self,
            element=self.element[: self.n_heavy],
            xyz=self.xyz[: self.n_heavy],
            bonds=self.bonds[kept],
            order=self.order[kept],
            charge=self.charge[: self.n_heavy],
        )


@cache
def catalogue() -> dict[str, str]:
    """Every group the pane offers: its name -> its SMILES, in the order it is shown."""
    text = (
        resources.files("chemsuite.apps.viewer.structure").joinpath("data/groups.json").read_text()
    )
    return {one["name"]: one["smiles"] for one in json.loads(text)["groups"]}


def names() -> tuple[str, ...]:
    """The groups' names, in the order the pane shows them."""
    return tuple(catalogue())


@cache
def built(name: str) -> Group:
    """Group *name* as heavy atoms with a geometry. Raises :class:`~.edit.EditError` when the
    name is not one of :func:`names` or its geometry cannot be built."""
    smiles = catalogue().get(name)
    if smiles is None:
        raise edit.EditError(f"There is no group called {name}")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise edit.EditError(f"{name} cannot be built")
    return _embedded(name, mol)


def _embedded(name: str, mol: Chem.Mol) -> Group:
    """*mol* (its ``*`` the bond to the structure) embedded in 3D and turned so the atom that
    bonds sits at the origin with that bond along -x, the group reaching along +x."""
    stand_in = next((a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0), -1)
    if stand_in < 0:
        raise edit.EditError(f"{name} has nowhere to bond")
    with_h = Chem.AddHs(mol)
    parameters = AllChem.ETKDGv3()
    parameters.randomSeed = _SEED
    with rdBase.BlockLogs():  # the ``*`` has no force-field type, which it need not have
        if AllChem.EmbedMolecule(with_h, parameters) != 0:
            raise edit.EditError(f"{name} cannot be built")
        if AllChem.MMFFHasAllMoleculeParams(with_h):
            AllChem.MMFFOptimizeMolecule(with_h)
    xyz = np.array(with_h.GetConformer().GetPositions(), float)
    joined = [n.GetIdx() for n in with_h.GetAtomWithIdx(stand_in).GetNeighbors()]
    if len(joined) != 1:
        raise edit.EditError(f"{name} has nowhere to bond")
    first = joined[0]
    heavy = [a.GetIdx() for a in with_h.GetAtoms() if a.GetAtomicNum() > 1]
    heavy = [first, *(i for i in heavy if i != first)]  # the atom that bonds comes first
    hydrogens = [a.GetIdx() for a in with_h.GetAtoms() if a.GetAtomicNum() == 1]
    kept = [*heavy, *hydrogens]  # the hydrogens follow, for a structure that has its own
    where = {old: new for new, old in enumerate(kept)}
    points = _aligned(xyz, first, stand_in)[kept]
    pairs, orders = [], []
    for bond in with_h.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in where and j in where:
            pairs.append((where[i], where[j]))
            orders.append(_ORDERS.get(bond.GetBondType(), 1))
    return Group(
        name=name,
        element=np.array([with_h.GetAtomWithIdx(i).GetAtomicNum() for i in kept], np.uint8),
        xyz=points,
        bonds=np.array(pairs, np.int64).reshape(-1, 2),
        order=np.array(orders, np.int8),
        charge=np.array([with_h.GetAtomWithIdx(i).GetFormalCharge() for i in kept], np.int8),
        n_heavy=len(heavy),
    )


def _aligned(xyz: np.ndarray, first: int, stand_in: int) -> np.ndarray:
    """*xyz* moved so atom *first* is at the origin and the direction from *stand_in* to it
    is +x."""
    moved = xyz - xyz[first]
    return moved @ _rotation(_unit(moved[first] - moved[stand_in]), np.array([1.0, 0.0, 0.0])).T


def _unit(vector: np.ndarray) -> np.ndarray:
    length = float(np.linalg.norm(vector))
    if length < 1e-9:
        return np.array([1.0, 0.0, 0.0])
    return vector / length


def _rotation(source: np.ndarray, target: np.ndarray) -> np.ndarray:
    """The rotation matrix taking the unit vector *source* onto the unit vector *target*."""
    axis = np.cross(source, target)
    cosine = float(np.clip(source @ target, -1.0, 1.0))
    length = float(np.linalg.norm(axis))
    if length < 1e-9:  # the same direction, or exactly opposite
        if cosine > 0:
            return np.eye(3)
        other = np.array([1.0, 0.0, 0.0]) if abs(source[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        axis = _unit(np.cross(source, other))
        return _turn(axis, np.pi)
    return _turn(axis / length, float(np.arccos(cosine)))


def _turn(axis: np.ndarray, angle: float) -> np.ndarray:
    """Rodrigues' rotation about the unit vector *axis* by *angle* radians."""
    x, y, z = axis
    cross = np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])
    return np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * (cross @ cross)


def bond_length(a: int, b: int) -> float:
    """The single-bond length between atomic numbers *a* and *b*: their covalent radii."""
    table = Chem.GetPeriodicTable()
    return float(table.GetRcovalent(int(a)) + table.GetRcovalent(int(b)))


def place(s: Structure, atom: int, name: str, model: int = 0) -> Structure:
    """*s* with group *name* in place of *atom*, which must have exactly one bond. The group is
    laid out on model *model*'s geometry and stands at those positions in every model."""
    atom = int(atom)
    if not 0 <= atom < s.n_atoms:
        raise edit.EditError("That atom is not in the structure")
    joined = s.bonds[(s.bonds == atom).any(axis=1)]
    if len(joined) != 1:
        raise edit.EditError(
            f"{s.atom_label(atom)} has {len(joined)} bonds: a group goes in place of an atom "
            "with one"
        )
    anchor = int(joined[0, 0] if joined[0, 1] == atom else joined[0, 1])
    residue = int(s.residue_of[atom])
    group = built(name)
    if not (s.element[s.atoms_of(residue)] == 1).any():
        group = group.heavy_atoms()  # a residue with no hydrogens of its own takes none
    xyz = np.asarray(s.coords[model], float)
    direction = _unit(xyz[atom] - xyz[anchor])
    start = xyz[anchor] + direction * bond_length(int(s.element[anchor]), int(group.element[0]))
    points = _roomiest(s, group, anchor, atom, xyz, direction, start)
    names = _free_names(s, residue, group.element)
    kept = int(s.uid[atom])
    grown = edit.add_atoms(
        s,
        residues=np.full(group.n_atoms, residue),
        names=names,
        elements=group.element,
        xyz=points.astype(np.float32),
        bonds=np.concatenate([[[anchor, s.n_atoms]], group.bonds + s.n_atoms]),
        order=np.concatenate([[1], group.order]),
        charge=group.charge,
    )
    gone = np.zeros(grown.n_atoms, bool)
    gone[grown.index_of_uid[kept]] = True
    return edit.delete(grown, gone)


def _roomiest(
    s: Structure,
    group: Group,
    anchor: int,
    atom: int,
    xyz: np.ndarray,
    direction: np.ndarray,
    start: np.ndarray,
) -> np.ndarray:
    """The group's positions, turned about the new bond to the angle that holds it furthest
    from the rest of the structure (the first angle with :data:`ROOM` to spare). The room is
    measured on the heavy atoms, which is what :data:`ROOM` is set for; the group's hydrogens
    follow them."""
    onto = _rotation(np.array([1.0, 0.0, 0.0]), direction)
    others = np.setdiff1d(np.arange(s.n_atoms), np.array([anchor, atom]))
    rest = xyz[others]
    heavy = group.n_heavy or group.n_atoms
    best, furthest = None, -1.0
    for step in range(TURNS):
        turned = group.xyz @ (_turn(direction, 2 * np.pi * step / TURNS) @ onto).T + start
        if best is None and not len(rest):
            return turned
        room = float(np.linalg.norm(turned[:heavy, None, :] - rest[None, :, :], axis=2).min())
        if room > furthest:
            best, furthest = turned, room
        if room >= ROOM:
            break
    return best if best is not None else group.xyz @ onto.T + start


def _free_names(s: Structure, residue: int, elements: np.ndarray) -> np.ndarray:
    """A name for each new atom: its element and the lowest number free in the residue."""
    table = Chem.GetPeriodicTable()
    taken = {str(n) for n in s.name[s.atoms_of(residue)]}
    out = []
    for z in elements:
        symbol = table.GetElementSymbol(int(z)).upper()
        number = 1
        while f"{symbol}{number}" in taken:
            number += 1
        name = f"{symbol}{number}"
        taken.add(name)
        out.append(name)
    return np.array(out, dtype=s.name.dtype)
