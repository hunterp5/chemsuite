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

"""The water and ions solvation added, as a structure drawn where the protein is, and periodic
images: each molecule whole, at its image nearest the complex."""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from chemsuite.macromolecule.simulate import solvent
from chemsuite.macromolecule.simulate.periodic import nearest_images
from chemsuite.macromolecule.simulate.spec import ION, PROTEIN, WATER, Residue, SystemSpec
from chemsuite.macromolecule.structure import model
from chemsuite.macromolecule.structure.model import Structure
from tests.macromolecule.conftest import load

D = 50.0
#: a rhombic dodecahedron of distance D, in OpenMM's reduced form
DODECAHEDRON = ((D, 0.0, 0.0), (0.0, D, 0.0), (D / 2, D / 2, D * math.sqrt(2) / 2))


@pytest.fixture
def crambin() -> Structure:
    """Crambin as read (this folder's own ``crambin`` is prepared for a run)."""
    return load("1crn.cif.gz")


def solvated(s: Structure) -> tuple[SystemSpec, np.ndarray]:
    """*s* as one residue, then two waters, a sodium and a four-site water (its charge site
    element 0), as addSolvent would leave them; the water at the end sits a box vector away."""
    n = s.n_atoms
    xyz = [s.coords[0].astype(np.float64)]
    uid = list(map(int, s.uid))
    element, name = list(map(int, s.element)), list(map(str, s.name))
    residues = [Residue("PROT", "A", 1, "", PROTEIN, "A/PROT 1", 0, n)]
    bonds: list[tuple[int, int, int]] = []
    center = s.coords[0].mean(axis=0)
    added = [("HOH", WATER, [8, 1, 1], ["O", "H1", "H2"], np.zeros(3)),
             ("HOH", WATER, [8, 1, 1], ["O", "H1", "H2"], np.array([5.0, 0.0, 0.0])),
             ("NA", ION, [11], ["NA"], np.array([0.0, 6.0, 0.0])),
             ("HOH", WATER, [8, 1, 1, 0], ["O", "H1", "H2", "EPW"],
              np.array(DODECAHEDRON[0]) + [0.0, 0.0, 4.0])]  # fmt: skip
    first = n
    for k, (res, kind, elements, names, at) in enumerate(added):
        count = len(elements)
        residues.append(Residue(res, "W", k + 1, "", kind, f"W/{res} {k + 1}", first, count))
        uid += [-1] * count
        element += elements
        name += names
        place = center + at + np.array([[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0], [0.1, 0.1, 0]])
        xyz.append(place[:count])
        if count >= 3:
            bonds += [(first, first + 1, 1), (first, first + 2, 1)]
        first += count
    system = SystemSpec(tuple(uid), tuple(element), tuple(name), (0,) * len(uid),
                        tuple(residues), tuple(bonds), box=DODECAHEDRON)  # fmt: skip
    return system, np.concatenate(xyz)


def test_the_added_solvent_is_a_structure_of_waters_and_ions(crambin) -> None:
    system, xyz = solvated(crambin)
    found = solvent.solvent_structure(system, xyz)
    assert found is not None
    s = found.structure
    assert s.n_atoms == 3 + 3 + 1 + 3  # the four-site water's charge site is not drawn
    assert list(s.res_name) == ["HOH", "HOH", "NA", "HOH"]
    assert list(s.res_kind) == [model.WATER, model.WATER, model.ION, model.WATER]
    assert len(s.bonds) == 6 and set(s.order) == {1}
    assert found.atoms[0] == crambin.n_atoms and list(found.starts) == [0, 3, 6, 7, 10]
    assert np.allclose(s.coords[0], xyz[found.atoms])
    assert np.array_equal(s.name[-3:], ["O", "H1", "H2"])


def test_a_system_with_nothing_added_has_no_solvent(crambin) -> None:
    system, xyz = solvated(crambin)
    n = crambin.n_atoms
    bare = SystemSpec(system.uid[:n], system.element[:n], system.name[:n], system.formal[:n],
                      system.residues[:1], (), box=DODECAHEDRON)  # fmt: skip
    assert solvent.solvent_structure(bare, xyz[:n]) is None
    placed = solvent.place(bare, xyz[:n], crambin, crambin.coords[0])
    assert placed.solvent is None and np.allclose(placed.transform, np.eye(4), atol=1e-4)


def test_the_solvent_is_placed_where_the_protein_is_drawn(crambin) -> None:
    system, xyz = solvated(crambin)  # in the worker's frame, the box's
    rotation = Rotation.from_euler("xyz", [30, -50, 70], degrees=True).as_matrix()
    drawn = crambin.coords[0] @ rotation.T + [12.0, -3.0, 40.0]  # the protein as the viewer has it
    shown = crambin.with_coords(drawn)
    placed = solvent.place(system, xyz, shown, drawn)
    n = crambin.n_atoms
    assert np.allclose(solvent.moved(xyz[:n], placed.transform), drawn, atol=1e-3)
    s = placed.solvent
    assert s is not None
    # the first waters keep their place beside the protein; the last came back by a box
    # vector, whole; all of it moved with the protein
    expected = xyz[n : n + 10].copy()
    expected[7:] -= DODECAHEDRON[0]
    assert np.allclose(s.coords[0], solvent.moved(expected, placed.transform), atol=1e-3)
    assert np.allclose(placed.center, xyz[:n].mean(axis=0))


def test_too_few_matching_atoms_place_nothing(crambin) -> None:
    system, xyz = solvated(crambin)
    shown = crambin.with_coords(crambin.coords[0])
    transform = solvent.placement(xyz[:2], np.array([10**9, 10**9 + 1]), shown, shown.coords[0])
    assert np.array_equal(transform, np.eye(4))


@pytest.mark.parametrize(
    "vectors",
    [
        ((D, 0, 0), (0, D, 0), (0, 0, D)),
        DODECAHEDRON,
        (
            (D, 0, 0),
            (D / 3, 2 * math.sqrt(2) * D / 3, 0),
            (-D / 3, math.sqrt(2) * D / 3, math.sqrt(6) * D / 3),
        ),  # fmt: skip
    ],
    ids=["cube", "dodecahedron", "octahedron"],
)
def test_each_molecule_goes_whole_to_its_image_nearest_the_center(vectors) -> None:
    box = np.array(vectors, float)
    rng = np.random.default_rng(7)
    center = np.array([3.0, -2.0, 5.0])
    first = rng.uniform(-3 * D, 3 * D, size=(200, 3))
    xyz = np.repeat(first, 2, axis=0)
    xyz[1::2] += [0.9, 0.3, 0.0]  # each molecule two atoms
    starts = np.arange(0, 401, 2)
    out = nearest_images(xyz, starts, box, center)
    shift = out - xyz
    assert np.allclose(shift[0::2], shift[1::2])  # moved whole
    k = np.linalg.solve(box.T, shift[0::2].T).T
    assert np.allclose(k, np.round(k), atol=1e-6)  # by lattice vectors
    lattice = np.array(list(itertools.product((-1, 0, 1), repeat=3)), float) @ box
    distance = np.linalg.norm(out[0::2, None] - center + lattice[None], axis=2)
    assert (np.linalg.norm(out[0::2] - center, axis=1) <= distance.min(axis=1) + 1e-6).all()
