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
"""Functional groups put in place of an atom: their geometry, their bonds and what is refused."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.structure import edit, groups
from chemsuite.apps.viewer.structure.edit import EditError
from chemsuite.apps.viewer.structure.model import AROMATIC, Structure


def terminal_atom(s: Structure, residue_name: str) -> tuple[int, int]:
    """A one-bonded atom of the named residue, and the atom it is bonded to."""
    (residue,) = [r for r in range(s.n_residues) if str(s.res_name[r]) == residue_name]
    span = s.atoms_of(residue)
    counts = np.bincount(s.bonds.ravel(), minlength=s.n_atoms)
    atom = next(i for i in range(span.start, span.stop) if counts[i] == 1)
    joined = s.bonds[(s.bonds == atom).any(axis=1)][0]
    return atom, int(joined[0] if joined[1] == atom else joined[1])


def placed(before: Structure, after: Structure) -> np.ndarray:
    """The atoms *after* holds that *before* did not (by uid)."""
    return np.array([i for i in range(after.n_atoms) if int(after.uid[i]) >= before.next_uid])


def test_every_group_in_the_catalogue_builds() -> None:
    assert len(groups.names()) == len(set(groups.names())) >= 20
    for name in groups.names():
        group = groups.built(name)
        assert group.n_atoms >= 1
        assert len(group.bonds) == len(group.order)
        assert np.allclose(group.xyz[0], 0)  # the atom that bonds is at the origin
        assert 1 <= group.n_heavy <= group.n_atoms
        assert (group.element[: group.n_heavy] > 1).all()  # the heavy atoms come first
        assert (group.element[group.n_heavy :] == 1).all()  # then the hydrogens
        heavy = group.heavy_atoms()
        assert heavy.n_atoms == group.n_heavy and (heavy.element > 1).all()
        assert (heavy.bonds < group.n_heavy).all()


def test_a_carboxyl_takes_the_place_of_a_terminal_atom(lysozyme) -> None:
    atom, anchor = terminal_atom(lysozyme, "JZ4")
    gone = int(lysozyme.uid[atom])
    made = groups.place(lysozyme, atom, "Carboxyl")
    new = placed(lysozyme, made)
    assert len(new) == 3  # C, O, O
    assert made.n_atoms == lysozyme.n_atoms - 1 + 3
    assert gone not in made.index_of_uid  # the atom it replaced went
    kept = set(made.uid.tolist()) - set(made.uid[new].tolist())
    assert kept == set(lysozyme.uid.tolist()) - {gone}  # every other atom kept its uid
    # the new atoms joined the residue the replaced atom was in
    assert len(set(made.residue_of[new].tolist())) == 1
    # bonded to the anchor at about a C–C bond's length
    joined = made.index_of_uid[int(lysozyme.uid[anchor])]
    first = new[0]
    assert (made.bonds[(made.bonds == joined).any(axis=1)] == first).any()
    length = float(np.linalg.norm(made.coords[0][first] - made.coords[0][joined]))
    assert 1.4 < length < 1.65
    # one C=O and one C–O inside the group
    inside = np.isin(made.bonds, new).all(axis=1)
    assert sorted(made.order[inside].tolist()) == [1, 2]


def test_a_phenyl_is_flat_and_aromatic_and_clear_of_the_protein(lysozyme) -> None:
    atom, _anchor = terminal_atom(lysozyme, "JZ4")
    made = groups.place(lysozyme, atom, "Phenyl")
    new = placed(lysozyme, made)
    assert len(new) == 6
    inside = np.isin(made.bonds, new).all(axis=1)
    assert made.order[inside].tolist() == [AROMATIC] * 6
    ring = made.coords[0][new]
    centre = ring.mean(axis=0)
    normal = np.linalg.svd(ring - centre)[2][-1]
    assert np.abs((ring - centre) @ normal).max() < 0.05  # flat
    rest = np.setdiff1d(np.arange(made.n_atoms), new)
    far = np.linalg.norm(ring[:, None, :] - made.coords[0][rest][None, :, :], axis=2).min()
    assert far > 1.3  # the turn about the new bond found room


def test_a_nitro_group_carries_its_formal_charges(lysozyme) -> None:
    atom, _anchor = terminal_atom(lysozyme, "JZ4")
    made = groups.place(lysozyme, atom, "Nitro")
    new = placed(lysozyme, made)
    assert sorted(made.charge[new].tolist()) == [-1, 0, 1]


def test_the_new_atoms_are_named_freely_in_their_residue(lysozyme) -> None:
    atom, _anchor = terminal_atom(lysozyme, "JZ4")
    made = groups.place(lysozyme, atom, "Ethyl")
    new = placed(lysozyme, made)
    residue = int(made.residue_of[new[0]])
    names = [str(n) for n in made.name[made.atoms_of(residue)]]
    assert len(names) == len(set(names))  # no name twice in the residue
    assert all(str(made.name[i]).startswith("C") for i in new)


def test_a_group_takes_its_hydrogens_only_where_the_residue_has_its_own(lysozyme) -> None:
    """A prepared ligand's group arrives ready to minimise; a deposit's takes heavy atoms
    alone, since a part-protonated residue would be read wrongly by the force field."""
    atom, _anchor = terminal_atom(lysozyme, "JZ4")
    bare = groups.place(lysozyme, atom, "Methyl")
    assert (bare.element[placed(lysozyme, bare)] > 1).all()  # no hydrogens in the deposit

    with_h = lysozyme.with_coords(lysozyme.coords)  # the ligand carrying one hydrogen
    residue = int(lysozyme.residue_of[atom])
    with_h = edit.add_atoms(
        with_h,
        residues=np.array([residue]),
        names=np.array(["HX"]),
        elements=np.array([1], np.uint8),
        xyz=lysozyme.xyz()[atom : atom + 1].astype(np.float32) + 1.0,
        bonds=np.array([[_anchor, lysozyme.n_atoms]]),
        order=np.array([1], np.int8),
    )
    atom = int(with_h.index_of_uid[int(lysozyme.uid[atom])])
    made = groups.place(with_h, atom, "Methyl")
    new = placed(with_h, made)
    assert sorted(made.element[new].tolist()) == [1, 1, 1, 6]
    carbon = new[made.element[new] > 1][0]
    lengths = np.linalg.norm(made.xyz()[new[made.element[new] == 1]] - made.xyz()[carbon], axis=1)
    assert ((lengths > 0.9) & (lengths < 1.2)).all(), lengths  # C-H, not a stretched guess


def test_a_group_needs_an_atom_with_one_bond(lysozyme) -> None:
    atom, anchor = terminal_atom(lysozyme, "JZ4")
    with pytest.raises(EditError, match="one"):
        groups.place(lysozyme, anchor, "Methyl")  # more than one bond
    with pytest.raises(EditError, match="no group"):
        groups.place(lysozyme, atom, "Nonesuch")
    with pytest.raises(EditError, match="not in the structure"):
        groups.place(lysozyme, lysozyme.n_atoms, "Methyl")


def test_a_group_stands_in_every_model(nmr) -> None:
    counts = np.bincount(nmr.bonds.ravel(), minlength=nmr.n_atoms)
    atom = int(np.flatnonzero((counts == 1) & (nmr.element == 1))[0])  # a hydrogen
    made = groups.place(nmr, atom, "Methyl")
    new = placed(nmr, made)
    assert made.n_models == nmr.n_models > 1
    for model in range(made.n_models):
        assert np.allclose(made.coords[model][new], made.coords[0][new])
