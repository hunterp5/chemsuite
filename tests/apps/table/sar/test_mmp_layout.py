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

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem

from chemsuite.apps.table.sar.mmp_layout import group_layout


@pytest.fixture(autouse=True)
def app_depiction():
    """CoordGen preferred, as the app sets it (``core.depict``); fresh layouts each test."""
    from rdkit.Chem import rdDepictor

    prefer = rdDepictor.GetPreferCoordGen()
    rdDepictor.SetPreferCoordGen(True)
    group_layout.cache_clear()
    yield
    rdDepictor.SetPreferCoordGen(prefer)


def _xy(mol: Chem.Mol) -> np.ndarray:
    return mol.GetConformer().GetPositions()[:, :2]


def _attach(mol: Chem.Mol) -> int:
    return next(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0)


def _atom(mol: Chem.Mol, symbol: str) -> int:
    return next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == symbol)


@pytest.mark.parametrize(
    "group", ["[*:1][H]", "[*:1]C", "[*:1]CC", "[*:1]c1cccc(Cl)c1", "[*:1]C1CC1", "[*:1]OC"]
)
def test_a_group_points_right_from_its_attachment_with_branches_above(group) -> None:
    mol = group_layout(group)
    xy = _xy(mol)
    attach = _attach(mol)
    first = mol.GetAtomWithIdx(attach).GetNeighbors()[0].GetIdx()
    assert np.allclose(xy[attach], 0) and xy[first, 0] > 0 and abs(xy[first, 1]) < 1e-6
    assert (xy[:, 1] > 1e-3).sum() >= (xy[:, 1] < -1e-3).sum()
    assert all(atom.GetAtomMapNum() == 0 for atom in mol.GetAtoms())


@pytest.mark.parametrize(
    ("before", "after"),
    [("[*:1][H]", "[*:1]C"), ("[*:1][H]", "[*:1]Cl"), ("[*:1]C", "[*:1]O")],
)
def test_one_atom_for_another_sits_in_the_same_place(before, after) -> None:
    a, b = group_layout(before), group_layout(after, before)
    other = lambda m: next(x.GetIdx() for x in m.GetAtoms() if x.GetAtomicNum() != 0)  # noqa: E731
    assert np.allclose(_xy(a)[other(a)], _xy(b)[other(b)], atol=1e-6)


def test_a_ring_substituent_changed_stays_on_the_same_side() -> None:
    a = group_layout("[*:1]c1cccc(Cl)c1")
    b = group_layout("[*:1]c1cccc(F)c1", "[*:1]c1cccc(Cl)c1")
    assert np.allclose(_xy(a)[_atom(a, "Cl")], _xy(b)[_atom(b, "F")], atol=1e-6)
    a = group_layout("[*:1]c1ccccc1Cl")
    b = group_layout("[*:1]c1ccccc1OC", "[*:1]c1ccccc1Cl")
    assert np.allclose(_xy(a)[_atom(a, "Cl")], _xy(b)[_atom(b, "O")], atol=1e-6)


def test_a_longer_chain_continues_the_shorter_one() -> None:
    a = group_layout("[*:1]CC")
    b = group_layout("[*:1]C(C)C", "[*:1]CC")
    ends = [i for i in range(a.GetNumAtoms()) if a.GetAtomWithIdx(i).GetAtomicNum() == 6]
    for i in ends:  # each carbon of ethyl has a carbon of isopropyl on it
        assert np.isclose(np.linalg.norm(_xy(b) - _xy(a)[i], axis=1), 0, atol=1e-6).any()


def test_the_to_group_follows_the_from_group_where_its_own_layout_would_not() -> None:
    # Drawn on its own, 2,5-difluorophenyl has its ortho F up; after 3-chlorophenyl, the F
    # where the Cl was (the 5-position, meta) goes up instead, on the Cl.
    a = group_layout("[*:1]c1cccc(Cl)c1")
    b = group_layout("[*:1]c1cc(F)ccc1F", "[*:1]c1cccc(Cl)c1")
    fluorines = [x.GetIdx() for x in b.GetAtoms() if x.GetSymbol() == "F"]
    assert np.isclose(np.linalg.norm(_xy(b)[fluorines] - _xy(a)[_atom(a, "Cl")], axis=1), 0).any()
    # 3-Me-4-Cl to 3-Me-5-Cl: the methyl stays where it was, so the Cl moves below it
    a = group_layout("[*:1]c1ccc(Cl)c(C)c1")
    b = group_layout("[*:1]c1cc(C)cc(Cl)c1", "[*:1]c1ccc(Cl)c(C)c1")
    methyl = lambda m: next(  # noqa: E731
        x.GetIdx() for x in m.GetAtoms() if x.GetSymbol() == "C" and x.GetDegree() == 1
    )
    assert np.allclose(_xy(a)[methyl(a)], _xy(b)[methyl(b)], atol=1e-6)
    assert _xy(b)[_atom(b, "Cl"), 1] < 0


def test_a_chain_carries_on_from_the_like_atom_not_a_branch() -> None:
    # after 1-hydroxypropan-2-yl, cyclohexylmethyl goes on from the CH2 (up), not the CH3
    a = group_layout("[*:1]C(C)CO")
    b = group_layout("[*:1]CC1CCCCC1", "[*:1]C(C)CO")
    oxygen_side = _xy(a)[_atom(a, "O"), 1]
    assert oxygen_side > 0 and (_xy(b)[2:, 1] > 0).all()


def test_groups_sharing_only_the_first_atom_are_drawn_the_standard_way() -> None:
    plain = group_layout("[*:1]C(=O)N")
    assert np.allclose(_xy(group_layout("[*:1]C(=O)N", "[*:1][H]")), _xy(plain), atol=1e-3)


def test_turning_and_mirroring_keep_the_stereocenters() -> None:
    for group, reference in [
        ("[*:1]C[C@H](C)O", None),
        ("[*:1]C[C@@H](C)O", None),
        ("[*:1]C[C@@H](C)N", "[*:1]C[C@H](C)O"),
    ]:
        mol = Chem.Mol(group_layout(group, reference))
        expected = Chem.MolFromSmiles(group)
        Chem.WedgeMolBonds(mol, mol.GetConformer())
        for atom in mol.GetAtoms():
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        Chem.AssignChiralTypesFromBondDirs(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        Chem.AssignStereochemistry(expected, cleanIt=True, force=True)
        drawn = [a.GetPropsAsDict().get("_CIPCode") for a in mol.GetAtoms()]
        wanted = [a.GetPropsAsDict().get("_CIPCode") for a in expected.GetAtoms()]
        assert [c for c in drawn if c] == [c for c in wanted if c]


def test_an_unreadable_group_is_none() -> None:
    assert group_layout("not a group") is None
    assert group_layout("not a group", "[*:1]C") is None
