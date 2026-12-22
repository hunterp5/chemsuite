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
"""Matching a molecule against a hypothesis: the pose, the pairing and what rejects it.

The first test is the plan's **gate 1**: a native ligand's own conformer must meet its own
receptor-derived hypothesis with RMSD ≈ 0 (``docs/pharmacophore/h1-review.md``).
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.chem import ligands
from chemsuite.apps.viewer.pharmacophore import match as mt
from chemsuite.apps.viewer.pharmacophore import model as m
from chemsuite.apps.viewer.pharmacophore import perceive, receptor

from .conftest import embedded


def _rotation(seed: int) -> np.ndarray:
    axis = np.random.default_rng(seed).normal(size=3)
    axis /= np.linalg.norm(axis)
    angle = 1.1
    cross = np.array([[0.0, -axis[2], axis[1]],
                      [axis[2], 0.0, -axis[0]],
                      [-axis[1], axis[0], 0.0]])  # fmt: skip
    return (
        np.eye(3) * np.cos(angle)
        + np.sin(angle) * cross
        + (1.0 - np.cos(angle)) * np.outer(axis, axis)
    )


def _moved(mol, transform: np.ndarray):
    """*mol* with its conformer moved by a 4×4, and the coordinates it had."""
    before = np.array(mol.GetConformer().GetPositions())
    after = before @ transform[:3, :3].T + transform[:3, 3]
    conformer = mol.GetConformer()
    for atom in range(mol.GetNumAtoms()):
        conformer.SetAtomPosition(atom, after[atom].tolist())
    return before, after


def _native(structure, code: str):
    residue = receptor.residue_of_code(structure, code)
    return receptor.from_complex(structure, residue), ligands.to_mol(structure, residue).mol


@pytest.mark.parametrize("code", ["80U"])
def test_gate_one_a_ligand_meets_its_own_pocket_s_hypothesis(egfr, code) -> None:
    hypothesis, mol = _native(egfr, code)
    found = mt.match_molecule(hypothesis, mol)
    assert found is not None
    assert found.rmsd == pytest.approx(0.0, abs=1e-6)
    assert len(found.pairs) >= hypothesis.needed
    xyz = np.array(mol.GetConformer().GetPositions())
    assert found.moved(xyz) == pytest.approx(xyz, abs=1e-6)  # it is already where it belongs
    assert found.score > 0.8


def test_gate_one_again_with_charges_and_metals(kinase) -> None:
    hypothesis, mol = _native(kinase, "ATP")
    found = mt.match_molecule(hypothesis, mol)
    assert found is not None
    assert found.rmsd == pytest.approx(0.0, abs=1e-6)
    assert len(found.pairs) == len(hypothesis.enabled)
    assert found.score == pytest.approx(1.0)


def test_a_moved_pose_is_found_and_put_back(kinase) -> None:
    hypothesis, mol = _native(kinase, "ATP")
    transform = np.eye(4)
    transform[:3, :3] = _rotation(5)
    transform[:3, 3] = [14.0, -6.0, 9.0]
    before, after = _moved(mol, transform)
    found = mt.match_molecule(hypothesis, mol)
    assert found is not None
    assert found.rmsd == pytest.approx(0.0, abs=1e-6)
    assert found.moved(after) == pytest.approx(before, abs=1e-4)


def test_the_answer_is_the_same_every_time(egfr) -> None:
    hypothesis, mol = _native(egfr, "80U")
    first, second = mt.match_molecule(hypothesis, mol), mt.match_molecule(hypothesis, mol)
    assert first is not None and second is not None
    assert first.pairs == second.pairs
    assert first.transform == pytest.approx(second.transform)


def test_a_molecule_of_the_wrong_sort_does_not_match(kinase) -> None:
    hypothesis, _mol = _native(kinase, "ATP")
    benzene = embedded("c1ccccc1")
    assert mt.match_molecule(hypothesis, benzene) is None


# -- the rules, on features placed by hand ------------------------------------------------------


def _triangle() -> m.Hypothesis:
    """Three features 5 Å apart, which is the least that fixes a rigid body."""
    return m.Hypothesis(
        features=(
            m.Feature.make(m.HYDROPHOBE, (0.0, 0.0, 0.0)),
            m.Feature.make(m.HYDROPHOBE, (5.0, 0.0, 0.0)),
            m.Feature.make(m.DONOR, (0.0, 4.0, 0.0), (0.0, 1.0, 0.0)),
        )
    )


def _probe(*features: m.Feature) -> list[m.Feature]:
    return list(features)


def test_three_features_are_matched_and_the_fit_is_exact() -> None:
    hypothesis = _triangle()
    probe = _probe(*(replace(f, origin="probe") for f in hypothesis.features))
    found = mt.match(hypothesis, probe)
    assert found is not None
    assert found.rmsd == pytest.approx(0.0, abs=1e-9)
    assert found.score == pytest.approx(1.0)
    assert sorted(found.pairs) == [(0, 0), (1, 1), (2, 2)]


def test_a_feature_out_of_its_cone_is_not_paired() -> None:
    hypothesis = _triangle()
    turned = replace(hypothesis.features[2], direction=(0.0, -1.0, 0.0))  # 180° out
    probe = _probe(hypothesis.features[0], hypothesis.features[1], turned)
    found = mt.match(hypothesis, probe)
    assert found is None  # all three are required and the donor's vector points away
    lenient = replace(hypothesis, features=(
        hypothesis.features[0], hypothesis.features[1],
        replace(hypothesis.features[2], optional=True),
    ))  # fmt: skip
    found = mt.match(lenient, probe)
    assert found is not None and len(found.pairs) == 2


def test_a_direction_switched_off_asks_nothing_and_is_not_lost() -> None:
    """Unticking Direction in the panel widens the cone to :data:`ANY_DIRECTION` rather than
    dropping the vector, so the same pose that the cone turned away now fits and the direction
    can be switched back on."""
    hypothesis = _triangle()
    turned = replace(hypothesis.features[2], direction=(0.0, -1.0, 0.0))  # 180° out
    probe = _probe(hypothesis.features[0], hypothesis.features[1], turned)
    assert mt.match(hypothesis, probe) is None
    off = replace(hypothesis.features[2], angle=m.ANY_DIRECTION)
    assert not off.directed and off.direction == hypothesis.features[2].direction
    found = mt.match(replace(hypothesis, features=(*hypothesis.features[:2], off)), probe)
    assert found is not None and len(found.pairs) == 3


def test_a_probe_with_no_direction_of_its_own_is_not_refused() -> None:
    """An unknown direction is no reason against a match: a planar acceptor, or a hydroxyl whose
    hydrogen was never placed, has none to offer."""
    hypothesis = _triangle()
    blind = replace(hypothesis.features[2], direction=None)
    found = mt.match(hypothesis, _probe(hypothesis.features[0], hypothesis.features[1], blind))
    assert found is not None and len(found.pairs) == 3


def test_an_exclusion_sphere_rejects_a_pose_that_otherwise_fits() -> None:
    hypothesis = _triangle()
    probe = _probe(*hypothesis.features)
    heavy = np.array([[0.0, 0.0, 0.0], [5.0, 0.0, 0.0], [0.0, 4.0, 0.0], [2.5, 2.0, 6.0]])
    assert mt.match(hypothesis, probe, heavy) is not None
    walled = replace(
        hypothesis, exclusions=(m.Exclusion.make((2.5, 2.0, 6.0), 1.2),)
    )  # right on the last atom
    assert mt.match(walled, probe, heavy) is None
    assert mt.match(walled, probe) is not None  # without the atoms there is nothing to clash


def test_a_small_clash_is_nudged_out_of_the_wall() -> None:
    hypothesis = _triangle()
    probe = _probe(*hypothesis.features)
    heavy = np.array([[0.0, 0.0, 0.0], [5.0, 0.0, 0.0], [0.0, 4.0, 0.0], [2.5, 2.0, 6.0]])
    just_touching = replace(
        hypothesis, exclusions=(m.Exclusion.make((2.5, 2.0, 6.5), 0.6),)
    )  # 0.5 Å into a 0.6 Å sphere: a nudge clears it
    found = mt.match(just_touching, probe, heavy)
    assert found is not None
    assert 0.0 < float(np.linalg.norm(found.transform[:3, 3])) <= mt.NUDGE_MAX
    assert len(found.pairs) >= just_touching.needed


def test_n_of_m_matching() -> None:
    hypothesis = _triangle()
    probe = _probe(hypothesis.features[0], hypothesis.features[1])  # the donor is missing
    assert mt.match(hypothesis, probe) is None
    assert mt.match(replace(hypothesis, required=2), probe) is not None


def test_a_hypothesis_nothing_could_meet() -> None:
    hypothesis = _triangle()
    assert mt.match(hypothesis, []) is None
    assert mt.match(m.Hypothesis(), [m.Feature.make(m.DONOR, (0, 0, 0))]) is None


def test_the_best_conformer_is_the_one_picked() -> None:
    mol = embedded("c1ccc(O)cc1CCCCc1ccccc1")
    AllChem.EmbedMultipleConfs(mol, numConfs=12, randomSeed=11)
    reference = perceive.perceive(mol, mol.GetConformers()[3].GetId())
    hypothesis = m.Hypothesis(features=tuple(f for f in reference if f.kind in (m.RING, m.DONOR)))
    picked = mt.best_conformer(hypothesis, mol)
    assert picked is not None
    conformer, found = picked
    assert conformer == mol.GetConformers()[3].GetId()
    assert found.score == pytest.approx(1.0)


def test_a_projected_feature_is_met_by_a_projected_probe_only() -> None:
    """A Don2 is where the partner sits: the probe's donor on its atom does not meet it, its
    projection does, and one turned away puts its projection elsewhere."""
    hypothesis = _triangle()
    donor = hypothesis.features[2]
    out = donor.projecting(True)
    asked = replace(hypothesis, features=(*hypothesis.features[:2], out))
    assert mt.match(asked, _probe(*hypothesis.features)) is None
    found = mt.match(asked, _probe(*hypothesis.features, out))
    assert found is not None and len(found.pairs) == 3
    turned = replace(donor, direction=(1.0, 0.0, 0.0)).projecting(True)
    assert mt.match(asked, _probe(*hypothesis.features, turned)) is None


def test_a_molecule_meets_the_projected_features_taken_from_it() -> None:
    mol = embedded("CC(=O)Nc1ccccc1")
    features = perceive.perceive(mol)
    projected = tuple(f for f, _atoms in perceive.projected(mol))
    assert any(f.kind == m.DONOR for f in projected)
    hypothesis = m.Hypothesis(features=(*features, *projected))
    found = mt.match_molecule(hypothesis, mol)
    assert found is not None
    assert len(found.pairs) == len(hypothesis.features)
    assert found.rmsd == pytest.approx(0.0, abs=1e-6)
