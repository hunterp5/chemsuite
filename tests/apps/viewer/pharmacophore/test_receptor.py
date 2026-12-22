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
"""A hypothesis from a complex: the features are the interactions the pocket actually makes."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.chem import interactions as it
from chemsuite.apps.viewer.pharmacophore import model as m
from chemsuite.apps.viewer.pharmacophore import receptor
from chemsuite.apps.viewer.structure import io
from chemsuite.apps.viewer.structure.model import Structure


def _by_kind(found: m.Hypothesis) -> dict[str, list[m.Feature]]:
    out: dict[str, list[m.Feature]] = {}
    for feature in found.features:
        out.setdefault(feature.kind, []).append(feature)
    return out


def _atom(s: Structure, name: str) -> int:
    return int(np.flatnonzero(s.name == name)[0])


def test_the_egfr_pocket(egfr) -> None:
    """80U's hinge hydrogen bonds, its hydrophobic contacts and the halogen bond to Leu788."""
    found = receptor.from_complex(egfr, "80U")
    assert found.made == m.FROM_RECEPTOR
    assert found.counts() == {m.DONOR: 1, m.ACCEPTOR: 3, m.HYDROPHOBE: 4, m.HALOGEN: 1}
    assert "80U" in found.name and "80U" in found.source
    halogen = _by_kind(found)[m.HALOGEN][0]
    assert "LEU 788" in halogen.origin
    xyz = egfr.xyz().astype(float)
    chlorine = _atom(egfr, "CLA")
    assert halogen.center == pytest.approx(tuple(xyz[chlorine]), abs=1e-3)
    bonded = [b for a, b in egfr.bonds.tolist() if a == chlorine]
    bonded += [a for a, b in egfr.bonds.tolist() if b == chlorine]
    (carbon,) = [atom for atom in bonded if egfr.element[atom] == 6]
    along = xyz[chlorine] - xyz[carbon]
    assert np.array(halogen.direction) @ along / np.linalg.norm(along) > 0.99


def test_a_hydrogen_bond_is_directed_at_its_partner(egfr) -> None:
    found = receptor.from_complex(egfr, "80U")
    xyz = egfr.xyz().astype(float)
    for feature in _by_kind(found)[m.ACCEPTOR] + _by_kind(found)[m.DONOR]:
        start = np.array(feature.center)
        atom = int(np.argmin(np.linalg.norm(xyz - start, axis=1)))
        assert np.linalg.norm(xyz[atom] - start) < 1e-3  # on a ligand atom
        assert feature.direction is not None


def test_atp_is_charged_and_holds_two_manganese(kinase) -> None:
    """A charged pair that is also a hydrogen bond is read as the bond, so Lys72 holds the
    phosphates through two acceptors and Lys168, nearer than ``HBOND_MIN``, is the one ionic
    feature left."""
    found = receptor.from_complex(kinase, "ATP")
    kinds = _by_kind(found)
    (ionic,) = kinds[m.NEGATIVE]
    assert "LYS 168" in ionic.origin and ionic.origin.startswith("Salt Bridge")
    by_lys72 = [f for f in kinds[m.ACCEPTOR] if "LYS 72" in f.origin]
    assert len(by_lys72) == 2 and all("Hydrogen Bond" in f.origin for f in by_lys72)
    assert len(kinds[m.METAL]) == 4
    assert all(f.direction is None for f in kinds[m.NEGATIVE] + kinds[m.METAL])
    assert all("MN" in f.origin for f in kinds[m.METAL])


def test_a_hydrophobic_pocket(lysozyme) -> None:
    """JZ4 in T4 lysozyme: one hydrogen bond and a cage of hydrophobic contacts, six of them,
    which become four features — the ones on the phenol's ring share the ring's lumped
    hydrophobe, which is the feature perception would look for."""
    found = receptor.from_complex(lysozyme, "JZ4")
    assert found.counts() == {m.DONOR: 1, m.HYDROPHOBE: 4}
    xyz = lysozyme.xyz().astype(float)
    off_atom = [
        f for f in found.features if np.linalg.norm(xyz - np.array(f.center), axis=1).min() > 0.5
    ]
    assert len(off_atom) == 1 and off_atom[0].kind == m.HYDROPHOBE  # the ring's own center


def test_water_bridges_are_offered_and_not_assumed(kinase) -> None:
    without = receptor.from_complex(kinase, "ATP")
    with_water = receptor.from_complex(kinase, "ATP", water_bridges=True)
    assert len(with_water.features) > len(without.features)
    assert {f.origin for f in without.features} <= {f.origin for f in with_water.features}
    assert any("Water Bridge" in f.origin for f in with_water.features)
    assert all(f.kind in (m.DONOR, m.ACCEPTOR) for f in with_water.features
               if "Water Bridge" in f.origin)  # fmt: skip


def test_the_exclusion_spheres_are_the_pocket_and_leave_the_ligand_room(egfr) -> None:
    found = receptor.from_complex(egfr, "80U")
    assert len(found.exclusions) > 20
    ligand = egfr.xyz().astype(float)[
        it.ligand_query(egfr, receptor.residue_of_code(egfr, "80U")) & (egfr.element != 1)
    ]
    for exclusion in found.exclusions:
        distance = np.linalg.norm(ligand - np.array(exclusion.center), axis=1)
        assert distance.min() > exclusion.radius  # no ligand atom inside a wall
        assert distance.min() <= receptor.EXCLUSION_NEAR
    assert receptor.from_complex(egfr, "80U", exclusions=False).exclusions == ()


def test_a_ligand_with_no_such_code(egfr) -> None:
    with pytest.raises(ValueError, match="no residue ZZZ"):
        receptor.from_complex(egfr, "ZZZ")


def _stacked_rings() -> Structure:
    """A benzene parallel to a phenylalanine's ring, 3.6 Å above it: π-stacking."""

    def ring(z: float, radius: float = 1.39):
        return [
            (radius * np.cos(k * np.pi / 3), radius * np.sin(k * np.pi / 3), z) for k in range(6)
        ]

    lines = []

    def atom(record: str, name: str, residue: str, seq: int, xyz, element: str) -> str:
        return (f"{record:<6}{len(lines) + 1:>5} {name:^4} {residue:>3} A{seq:>4}    "
                f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00 20.00          "
                f"{element:>2}")  # fmt: skip

    for name, point in zip(["CG", "CD1", "CE1", "CZ", "CE2", "CD2"], ring(0.0), strict=True):
        lines.append(atom("ATOM", name, "PHE", 10, point, "C"))
    for name, point, element in (("CB", (0.0, -2.9, 0.0), "C"), ("CA", (0.0, -4.4, 0.0), "C"),
                                 ("N", (1.2, -5.2, 0.0), "N"), ("C", (-1.2, -5.2, 0.0), "C"),
                                 ("O", (-2.3, -4.7, 0.0), "O")):  # fmt: skip
        lines.append(atom("ATOM", name, "PHE", 10, point, element))
    for k, point in enumerate(ring(3.6)):
        lines.append(atom("HETATM", f"C{k + 1}", "BNZ", 1, point, "C"))
    return io.parse("\n".join(lines) + "\nEND\n", "pdb")


def test_a_stacked_ring_becomes_a_ring_feature_with_its_normal() -> None:
    found = receptor.from_complex(_stacked_rings(), "BNZ")
    ring = _by_kind(found)[m.RING]
    assert len(ring) == 1
    assert ring[0].center == pytest.approx((0.0, 0.0, 3.6), abs=1e-3)  # the ring's own center
    # square to the ring and pointed at the partner it stacks on, which is below it
    assert ring[0].direction == pytest.approx((0.0, 0.0, -1.0), abs=1e-3)
    assert "π-Stacking" in ring[0].origin


def test_the_exclusion_spheres_take_a_radius_and_a_reach(egfr) -> None:
    """What the dialog's More Options sets: how wide each wall is and how far out they are
    taken."""
    default = receptor.from_complex(egfr, "80U")
    narrow = receptor.from_complex(egfr, "80U", exclusion_radius=0.8)
    assert {round(one.radius, 3) for one in narrow.exclusions} == {0.8}
    assert len(narrow.exclusions) >= len(default.exclusions)  # a smaller wall swallows less
    close = receptor.from_complex(egfr, "80U", exclusion_near=3.0)
    assert 0 < len(close.exclusions) < len(default.exclusions)
    ligand = egfr.xyz().astype(float)[
        it.ligand_query(egfr, receptor.residue_of_code(egfr, "80U")) & (egfr.element != 1)
    ]
    for exclusion in close.exclusions:
        assert np.linalg.norm(ligand - np.array(exclusion.center), axis=1).min() <= 3.0
