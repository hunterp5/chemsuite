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
"""Annotation points, and projected features only where a partner's place is known."""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem

from chemsuite.apps.viewer.ligands import interactions, molecules
from chemsuite.apps.viewer.pharmacophore import receptor
from chemsuite.apps.viewer.pharmacophore.annotate import annotate
from chemsuite.apps.viewer.structure.model import AMINO
from chemsuite.chem.pharmacophore import model as m
from chemsuite.chem.pharmacophore import perceive

from .conftest import embedded


def _points(mol, kind: str, projected: bool):
    return [a for a in annotate(mol) if kind in a.kinds and a.projected == projected]


@pytest.mark.parametrize("hydrogens", [True, False])
def test_a_hydroxyl_is_one_point_and_projects_nothing(hydrogens) -> None:
    """Its hydrogen turns freely, so where a partner sits is not known: a projected point
    would be a guess."""
    mol = embedded("Oc1ccccc1")
    mol = mol if hydrogens else Chem.RemoveHs(mol)
    (oxygen,) = [a for a in annotate(mol) if a.atoms == (0,) and not a.projected]
    assert {m.DONOR, m.ACCEPTOR} <= set(oxygen.kinds)
    assert not _points(mol, m.DONOR, True)
    assert not _points(mol, m.ACCEPTOR, True)
    rings = _points(mol, m.RING, True)
    assert len(rings) == 2  # either face of the ring
    (ring,) = _points(mol, m.RING, False)
    for one in rings:
        assert float(np.linalg.norm(one.center - ring.center)) == pytest.approx(m.REACH[m.RING])


def test_a_carbonyl_projects_its_two_lone_pairs_in_plane() -> None:
    mol = Chem.RemoveHs(embedded("CC(C)=O"))
    xyz = mol.GetConformer().GetPositions()
    pairs = _points(mol, m.ACCEPTOR, True)
    assert len(pairs) == 2
    bond = xyz[3] - xyz[1]
    normal = np.cross(xyz[0] - xyz[1], xyz[2] - xyz[1])
    for one in pairs:
        along = one.center - xyz[3]
        assert float(np.linalg.norm(along)) == pytest.approx(m.REACH[m.ACCEPTOR])
        cosine = along @ bond / np.linalg.norm(along) / np.linalg.norm(bond)
        assert np.degrees(np.arccos(cosine)) == pytest.approx(60.0, abs=1e-6)
        assert abs(along @ normal / np.linalg.norm(normal)) == pytest.approx(0.0, abs=1e-6)


def test_an_amide_nh_projects_one_donor() -> None:
    mol = Chem.RemoveHs(embedded("CC(=O)NC"))
    (donor,) = _points(mol, m.DONOR, True)
    assert donor.atoms == (3,)
    assert donor.features[0].projected and donor.features[0].direction is not None


def test_points_of_several_types_at_one_place_are_one_point() -> None:
    mol = embedded("Oc1ccccc1")
    centers = [tuple(np.round(a.center, 3)) + (a.projected,) for a in annotate(mol)]
    assert len(centers) == len(set(centers))


def test_projected_points_point_at_the_partners_a_real_pocket_has(egfr) -> None:
    """Every protein hydrogen-bond partner of an atom that projects is inside the cone that
    atom's feature claims, and the nearest projected point is inside its own sphere's reach of
    it: the gate that a projection is not a guess. (A hinge bond runs some 30° off the
    bisector, so the partner is not *on* the point; a crystallization additive is no partner.)"""
    s = egfr
    residue = receptor.residue_of_code(s, "80U")
    mol = molecules.to_mol(s, residue).mol
    uid_of = {atom.GetIdx(): int(atom.GetIntProp("uid")) for atom in mol.GetAtoms()}
    index_of = {int(u): k for k, u in enumerate(s.uid)}
    active = s.active()
    query = interactions.ligand_query(s, residue) & active & (s.element != 1)
    found = interactions.find(s, query, active, 0, None)
    xyz = s.xyz(0).astype(float)
    partners: dict[int, list[np.ndarray]] = {}
    for k in range(len(found)):
        a, b = int(found.a[k]), int(found.b[k])
        if int(found.kind[k]) != interactions.HBOND or not query[a]:
            continue
        if int(s.res_kind[int(s.residue_of[b])]) != AMINO:
            continue  # the protein's partners, not an additive's or a water's
        partners.setdefault(a, []).append(xyz[b])
    projected = [
        (feature, atoms)
        for feature, atoms in perceive.projected(mol)
        if feature.kind in (m.DONOR, m.ACCEPTOR)
    ]
    checked = 0
    for atom, places in partners.items():
        mine = [f for f, atoms in projected if index_of[uid_of[atoms[0]]] == atom]
        if not mine:
            continue  # a one-neighbor atom whose partner could be anywhere on a cone
        for place in places:
            along = place - xyz[atom]
            off = min(np.degrees(np.arccos(f.vector @ along / np.linalg.norm(along))) for f in mine)
            assert off <= m.ANGLE[mine[0].kind], s.atom_label(atom)
            nearest = min(float(np.linalg.norm(f.point - place)) for f in mine)
            assert nearest < 2 * mine[0].tolerance, s.atom_label(atom)
            checked += 1
    assert checked >= 3


def test_a_metal_type_is_offered_only_near_a_metal() -> None:
    """Perception puts a metal-binding type on nearly every O and N; given where the metals
    are, it is kept only within contact distance of one."""
    from chemsuite.apps.viewer.ligands.interactions import METAL_MAX
    from chemsuite.apps.viewer.pharmacophore.annotate import near_metals

    mol = Chem.RemoveHs(embedded("CC(=O)O"))
    every = annotate(mol)
    assert any(m.METAL in p.kinds for p in every)
    assert not any(m.METAL in p.kinds for p in annotate(mol, metals=np.zeros((0, 3))))
    oxygen = mol.GetConformer().GetPositions()[2]
    beside = oxygen + np.array([METAL_MAX - 0.1, 0.0, 0.0])
    kept = [p for p in near_metals(every, beside[None]) if m.METAL in p.kinds]
    assert [p.atoms for p in kept] == [(2,)]
    assert len(near_metals(every, beside[None])) == len(every)  # no point lost its others
