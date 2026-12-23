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

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.pharmacophore import receptor
from chemsuite.chem.pharmacophore import match as mt
from chemsuite.chem.pharmacophore import model as m
from chemsuite.chem.pharmacophore import perceive
from tests.apps.viewer.pharmacophore.conftest import embedded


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
    return receptor.from_complex(structure, residue), molecules.to_mol(structure, residue).mol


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


# -- the cheap screen a library is filtered by --------------------------------------------------


def test_possible_never_drops_a_molecule_that_matches() -> None:
    """The library prefilter's one promise: whatever it says no to could not have matched. Here
    it is held over a hypothesis built from one ligand and a small set of others."""
    target = embedded("CC(=O)Nc1ccc(O)cc1")  # paracetamol
    hypothesis = perceive.hypothesis(target)
    library = [
        "CC(=O)Nc1ccc(O)cc1",  # itself
        "CC(=O)Oc1ccccc1C(=O)O",  # aspirin
        "c1ccccc1",  # benzene
        "CCCCCC",  # hexane
        "O",  # water
        "NCCc1ccc(O)c(O)c1",  # dopamine
        "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",  # caffeine
    ]
    for smiles in library:
        mol = embedded(smiles)
        matched = mt.match_molecule(hypothesis, mol) is not None
        if matched:
            assert mt.possible(hypothesis, perceive.counts(mol)), smiles


def test_possible_says_no_when_a_type_is_missing_altogether() -> None:
    hypothesis = m.Hypothesis(
        features=(
            m.Feature.make(m.DONOR, (0.0, 0.0, 0.0)),
            m.Feature.make(m.ACCEPTOR, (4.0, 0.0, 0.0)),
            m.Feature.make(m.RING, (0.0, 4.0, 0.0)),
        )
    )
    assert mt.possible(hypothesis, {m.DONOR: 1, m.ACCEPTOR: 2, m.RING: 1})
    assert not mt.possible(hypothesis, {m.DONOR: 1, m.ACCEPTOR: 2})  # no ring at all
    assert not mt.possible(hypothesis, {m.DONOR: 1, m.ACCEPTOR: 2, m.HYDROPHOBE: 9})
    assert not mt.possible(hypothesis, {})


def test_possible_counts_only_as_many_of_a_type_as_the_hypothesis_asks_for() -> None:
    """Two donors wanted and one to hand is one pair short, however many rings are spare."""
    hypothesis = m.Hypothesis(
        features=(
            m.Feature.make(m.DONOR, (0.0, 0.0, 0.0)),
            m.Feature.make(m.DONOR, (4.0, 0.0, 0.0)),
            m.Feature.make(m.RING, (0.0, 4.0, 0.0)),
        )
    )
    assert not mt.possible(hypothesis, {m.DONOR: 1, m.RING: 5})
    assert mt.possible(hypothesis, {m.DONOR: 2, m.RING: 1})


def test_an_optional_feature_and_a_required_count_loosen_the_screen() -> None:
    features = (
        m.Feature.make(m.DONOR, (0.0, 0.0, 0.0)),
        m.Feature.make(m.ACCEPTOR, (4.0, 0.0, 0.0)),
        m.Feature.make(m.RING, (0.0, 4.0, 0.0)),
    )
    strict = m.Hypothesis(features=features)
    assert not mt.possible(strict, {m.DONOR: 1, m.ACCEPTOR: 1})
    assert mt.possible(m.Hypothesis(features=features, required=2), {m.DONOR: 1, m.ACCEPTOR: 1})
    loose = m.Hypothesis(features=(*features[:2], replace(features[2], optional=True)))
    assert mt.possible(loose, {m.DONOR: 1, m.ACCEPTOR: 1})


def test_a_disabled_feature_is_not_asked_for_by_the_screen_either() -> None:
    features = (
        m.Feature.make(m.DONOR, (0.0, 0.0, 0.0)),
        m.Feature.make(m.ACCEPTOR, (4.0, 0.0, 0.0)),
        replace(m.Feature.make(m.RING, (0.0, 4.0, 0.0)), disabled=True),
    )
    assert mt.possible(m.Hypothesis(features=features), {m.DONOR: 1, m.ACCEPTOR: 1})


def test_a_projected_feature_is_counted_as_within_reach() -> None:
    """A projected point is placed from a partner's geometry, not perceived, so a count cannot
    rule it out and the screen must not pretend otherwise."""
    hypothesis = m.Hypothesis(
        features=(
            m.Feature.make(m.ACCEPTOR, (0.0, 0.0, 0.0), (1.0, 0.0, 0.0)).projecting(True),
            m.Feature.make(m.RING, (0.0, 4.0, 0.0)),
        )
    )
    assert mt.possible(hypothesis, {m.RING: 1})
    assert not mt.possible(hypothesis, {m.HYDROPHOBE: 1})


def test_a_hypothesis_that_wants_a_hydrophobe_on_a_heteroaromatic_ring_is_met() -> None:
    """What H8 found on DUD-E's CDK2: a hypothesis from another program puts a hydrophobe over a
    pyrimidine, which our own perception calls aromatic and nothing else. The matched side offers
    a hydrophobe there, so the feature can be met; a hypothesis of ours is unchanged."""
    mol = embedded("Cc1ccncc1")
    ring = next(f for f in perceive.perceive(mol) if f.kind == m.RING)
    foreign = m.Hypothesis(features=(m.Feature.make(m.HYDROPHOBE, ring.center),))
    assert mt.possible(foreign, perceive.counts(mol))
    found = mt.match_molecule(foreign, mol, conformer=0)
    assert found is not None and len(found.pairs) == 1


# -- one place, several directions ---------------------------------------------------------------


def coincident(kind: str, center, directions) -> tuple[m.Feature, ...]:
    """What a pharmacophore taken from a complex holds: one ligand atom, one feature per partner
    it reaches, all at the same place."""
    return tuple(m.Feature.make(kind, center, along) for along in directions)


def test_features_of_one_type_at_one_place_are_one_feature_with_several_directions() -> None:
    """CDPKit's THRB pharmacophore has three donors on one atom of eleven features. They are
    alternatives — no molecule has three donors in one place — so asking for all eleven asks for
    the impossible, and before this the whole library missed."""
    mol = embedded("CC(=O)Nc1ccc(O)cc1")
    donor = next(f for f in perceive.perceive(mol) if f.kind == m.DONOR)
    ring = next(f for f in perceive.perceive(mol) if f.kind == m.RING)
    away = tuple(-v for v in donor.direction)
    hypothesis = m.Hypothesis(
        features=(
            *coincident(m.DONOR, donor.center, (donor.direction, away)),
            ring,
            m.Feature.make(
                m.ACCEPTOR, next(f.center for f in perceive.perceive(mol) if f.kind == m.ACCEPTOR)
            ),
        )
    )
    assert len(hypothesis.enabled) == 4
    assert len(mt._merged(hypothesis.enabled)) == 3  # the two donors are one place
    assert hypothesis.needed == 4  # the file asks for all four

    found = mt.match_molecule(hypothesis, mol, conformer=0)
    assert found is not None, "a place reached two ways must be met by meeting one of them"
    assert len(found.pairs) == 3  # three places, not four features
    assert {target for target, _probe in found.pairs} <= set(range(4))


def test_a_place_is_met_by_whichever_of_its_directions_fits() -> None:
    """The molecule's own donor points one way; the hypothesis offers that way and its opposite,
    and either alone decides the match."""
    mol = embedded("CC(=O)Nc1ccc(O)cc1")
    perceived = perceive.perceive(mol)
    donor = next(f for f in perceived if f.kind == m.DONOR)
    ring = next(f for f in perceived if f.kind == m.RING)
    acceptor = next(f for f in perceived if f.kind == m.ACCEPTOR)
    away = tuple(-v for v in donor.direction)
    rest = (ring, m.Feature.make(m.ACCEPTOR, acceptor.center))

    wrong_way = m.Hypothesis(features=(m.Feature.make(m.DONOR, donor.center, away), *rest))
    both_ways = m.Hypothesis(
        features=(*coincident(m.DONOR, donor.center, (away, donor.direction)), *rest)
    )
    missed = mt.match_molecule(wrong_way, mol, conformer=0)
    assert missed is None or len(missed.pairs) < 3  # the donor's direction is not met
    assert len(mt.match_molecule(both_ways, mol, conformer=0).pairs) == 3


def test_features_far_enough_apart_are_still_their_own() -> None:
    """Only one place merges: two donors a bond apart are two things to satisfy."""
    apart = coincident(m.DONOR, (0.0, 0.0, 0.0), ((1.0, 0.0, 0.0),)) + coincident(
        m.DONOR, (mt.SAME_PLACE * 2.0, 0.0, 0.0), ((1.0, 0.0, 0.0),)
    )
    assert len(mt._merged(apart)) == 2
    together = coincident(m.DONOR, (0.0, 0.0, 0.0), ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0)))
    assert len(mt._merged(together)) == 1
    mixed = (m.Feature.make(m.DONOR, (0.0, 0.0, 0.0)), m.Feature.make(m.ACCEPTOR, (0.0, 0.0, 0.0)))
    assert len(mt._merged(mixed)) == 2  # one place, two types: two features
