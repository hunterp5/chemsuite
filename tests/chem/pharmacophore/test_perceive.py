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
"""Perceiving a molecule's features in 3D."""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.chem.pharmacophore import model as m
from chemsuite.chem.pharmacophore import perceive
from tests.apps.viewer.pharmacophore.conftest import embedded


def _kinds(mol: Chem.Mol) -> dict[str, int]:
    out: dict[str, int] = {}
    for feature in perceive.perceive(mol):
        out[feature.kind] = out.get(feature.kind, 0) + 1
    return out


def _of(mol: Chem.Mol, kind: str) -> list:
    return [f for f in perceive.perceive(mol) if f.kind == kind]


def test_every_definition_is_smarts_and_a_known_type() -> None:
    definitions = perceive.definitions()
    assert len(definitions) > 20
    assert {d.kind for d in definitions} == set(m.TYPES)
    for definition in definitions:
        assert definition.pattern.GetNumAtoms() > max(definition.atoms)


def test_benzene_is_one_ring_and_one_hydrophobe() -> None:
    benzene = embedded("c1ccccc1")
    assert _kinds(benzene) == {m.RING: 1, m.HYDROPHOBE: 1}
    ring = _of(benzene, m.RING)[0]
    xyz = benzene.GetConformer().GetPositions()[:6]
    assert ring.center == pytest.approx(tuple(xyz.mean(axis=0)), abs=1e-6)
    normal = np.array(ring.direction)
    assert abs(normal @ (xyz[0] - xyz.mean(axis=0))) < 1e-6  # square to the ring


def test_a_phenyl_is_not_six_hydrophobes() -> None:
    """A lumped hydrophobe swallows the single atoms inside it."""
    assert _kinds(embedded("c1ccccc1C"))[m.HYDROPHOBE] == 1


def test_aspirin() -> None:
    kinds = _kinds(embedded("CC(=O)Oc1ccccc1C(=O)O"))
    assert kinds[m.ACCEPTOR] == 4  # both carbonyls, the ester oxygen, the acid's hydroxyl
    assert kinds[m.DONOR] == 1  # the acid
    assert kinds[m.NEGATIVE] == 1
    assert kinds[m.RING] == kinds[m.HYDROPHOBE] == 1


def test_a_donor_points_where_its_hydrogen_does() -> None:
    aniline = embedded("Nc1ccccc1")
    donor = _of(aniline, m.DONOR)[0]
    xyz = aniline.GetConformer().GetPositions()
    nitrogen = int(np.argmin(np.linalg.norm(xyz - np.array(donor.center), axis=1)))
    hydrogens = [
        n.GetIdx() for n in aniline.GetAtomWithIdx(nitrogen).GetNeighbors() if n.GetAtomicNum() == 1
    ]
    assert len(hydrogens) == 2
    middle = xyz[hydrogens].mean(axis=0) - xyz[nitrogen]
    cosine = np.array(donor.direction) @ middle / np.linalg.norm(middle)
    assert cosine > 0.99


def test_a_hydroxyls_hydrogen_spins_so_its_heavy_atoms_decide() -> None:
    """Its hydrogen was placed, not seen, so a hydroxyl's donor direction is the bisector —
    the same proxy the interaction code uses — and so points where its lone pair does."""
    methanol = embedded("CO")
    donor = _of(methanol, m.DONOR)[0]
    acceptor = _of(methanol, m.ACCEPTOR)[0]
    assert donor.direction == pytest.approx(acceptor.direction)


def test_a_halogen_bond_donor_points_along_the_carbon_bond() -> None:
    chlorobenzene = embedded("c1ccc(Cl)cc1")
    halogen = _of(chlorobenzene, m.HALOGEN)[0]
    xyz = chlorobenzene.GetConformer().GetPositions()
    chlorine = int(np.argmin(np.linalg.norm(xyz - np.array(halogen.center), axis=1)))
    carbon = chlorobenzene.GetAtomWithIdx(chlorine).GetNeighbors()[0].GetIdx()
    along = xyz[chlorine] - xyz[carbon]
    assert np.array(halogen.direction) @ along / np.linalg.norm(along) > 0.999
    assert m.HALOGEN not in _kinds(embedded("c1ccc(F)cc1"))  # fluorine makes none


def test_charges_are_found_whatever_the_protonation_state() -> None:
    """The patterns match a group neutral and ionized alike, so no pKa model is needed."""
    for smiles in ("CCN", "CC[NH3+]"):
        assert _kinds(embedded(smiles))[m.POSITIVE] == 1
    for smiles in ("CC(=O)O", "CC(=O)[O-]"):
        assert _kinds(embedded(smiles))[m.NEGATIVE] == 1


def test_perception_does_not_depend_on_spelled_out_hydrogens() -> None:
    for smiles in ("CC(=O)Oc1ccccc1C(=O)O", "CCCCCC", "CC(C)(C)c1ccccc1", "CCN(CC)CC"):
        implied = Chem.MolFromSmiles(smiles)
        AllChem.EmbedMolecule(implied, randomSeed=0xF00D)
        assert _kinds(implied) == _kinds(embedded(smiles)), smiles


def test_a_molecule_with_no_coordinates_is_refused() -> None:
    with pytest.raises(ValueError, match="3D coordinates"):
        perceive.perceive(Chem.MolFromSmiles("CCO"))


def test_a_hypothesis_of_a_ligand_alone_has_no_exclusion_spheres() -> None:
    found = perceive.hypothesis(embedded("c1ccccc1O"), name="phenol", source="a test")
    assert found.made == m.FROM_LIGAND
    assert found.name == "phenol" and found.source == "a test"
    assert found.exclusions == ()
    assert found.features and found.needed == len(found.features)


def test_part_of_a_ligand_gives_the_features_wholly_inside_it() -> None:
    """Picking atoms in the viewer prunes the ligand's own features: a ring's needs the whole
    ring, an acceptor only its one atom."""
    mol = embedded("c1ccccc1O")
    whole = perceive.located(mol)
    ring = next(atoms for feature, atoms in whole if feature.kind == m.RING)
    oxygen = next(atoms for feature, atoms in whole if feature.kind in (m.DONOR, m.ACCEPTOR))
    found = perceive.within(mol, set(ring) | set(oxygen), name="part", source="a selection")
    assert found.made == m.FROM_SELECTION
    assert found.name == "part" and found.source == "a selection"
    assert found.exclusions == ()
    assert {f.kind for f in found.features} >= {m.RING, m.DONOR}
    assert perceive.within(mol, oxygen).features  # the acceptor's own atom is enough
    short = perceive.within(mol, set(ring) - {ring[0]})  # a ring short of one atom is no ring
    assert all(f.kind != m.RING for f in short.features)
    assert perceive.within(mol, ()).features == ()


def test_counts_need_no_conformer_and_agree_with_what_a_probe_offers() -> None:
    """The cheap count a library screen filters by is the matching perception with the
    coordinates left out: exactly what :func:`probe` goes on to place, so the screen can never
    drop a molecule the matcher would hit."""
    for smiles in ("c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O", "NCCc1ccc(O)c(O)c1", "Clc1ccc(Br)cc1",
                   "c1ccncc1", "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",
                   "NS(=O)(=O)c1ccc(Nc2nccc(-c3cnc4ccccn34)n2)cc1"):  # fmt: skip
        flat = Chem.MolFromSmiles(smiles)
        assert not flat.GetNumConformers()
        assert perceive.counts(flat) == _counts_of(perceive.probe(embedded(smiles))), smiles


def _counts_of(features) -> dict[str, int]:
    out: dict[str, int] = {}
    for feature in features:
        out[feature.kind] = out.get(feature.kind, 0) + 1
    return out


def test_a_probe_puts_a_hydrophobe_on_an_aromatic_ring_that_has_none() -> None:
    """The SMARTS call only an all-carbon ring hydrophobic; other programs sum their atoms'
    hydrophobicity and call a heteroaromatic ring hydrophobic too, so a hypothesis of theirs puts
    a hydrophobe there. A molecule being matched offers one (the user's call, 2026-12-23)."""
    pyridine = embedded("c1ccncc1")
    assert _kinds(pyridine).get(m.HYDROPHOBE, 0) == 0  # none perceived for a hypothesis
    probed = _counts_of(perceive.probe(pyridine))
    assert probed[m.HYDROPHOBE] == 1 and probed[m.RING] == 1
    added = [f for f in perceive.probe(pyridine) if f.origin == perceive.AROMATIC_RING]
    ring = _of(pyridine, m.RING)[0]
    assert len(added) == 1
    assert added[0].center == pytest.approx(ring.center, abs=1e-9)  # at the ring's own center
    assert added[0].direction is None  # a hydrophobe points nowhere


def test_a_ring_that_is_already_hydrophobic_gains_nothing() -> None:
    """Benzene's ring is a hydrophobe by the SMARTS, so a probe does not count it twice."""
    benzene = embedded("c1ccccc1")
    assert _counts_of(perceive.probe(benzene)) == {m.RING: 1, m.HYDROPHOBE: 1}
    assert all(f.origin != perceive.AROMATIC_RING for f in perceive.probe(benzene))


def test_a_probe_donates_along_each_hydrogen_of_an_amine() -> None:
    """An NH2's bisector sits about 57° off **both** its N-H bonds, further than the 50° a
    donor's cone allows, so a primary amine could never meet a directed donor. A probe offers
    one donor a hydrogen instead, each pointing along its own bond."""
    aniline = embedded("Nc1ccccc1")
    xyz = aniline.GetConformer().GetPositions()
    donors = [f for f in perceive.probe(aniline) if f.kind == m.DONOR]
    assert len(donors) == 2
    assert len({f.center for f in donors}) == 1  # one place, two ways out of it
    nitrogen = int(np.argmin(np.linalg.norm(xyz - np.array(donors[0].center), axis=1)))
    bonds = [
        (xyz[n.GetIdx()] - xyz[nitrogen]) / np.linalg.norm(xyz[n.GetIdx()] - xyz[nitrogen])
        for n in aniline.GetAtomWithIdx(nitrogen).GetNeighbors()
        if n.GetAtomicNum() == 1
    ]
    for bond in bonds:  # every N-H has a donor of its own lying along it
        assert max(np.array(f.direction) @ bond for f in donors) > 0.99
    averaged = _of(aniline, m.DONOR)[0]  # what a hypothesis still carries
    assert all(np.degrees(np.arccos(np.array(averaged.direction) @ bond)) > 50 for bond in bonds)


def test_a_freely_turning_hydrogen_still_donates_one_way() -> None:
    """A hydroxyl, a thiol or an ammonium was given its hydrogens by a generator, so where they
    were placed says nothing and splitting them would invent directions."""
    for smiles in ("CO", "CS", "CC[NH3+]"):
        assert len([f for f in perceive.probe(embedded(smiles)) if f.kind == m.DONOR]) == 1


def test_what_a_hypothesis_is_built_from_is_not_what_a_probe_offers() -> None:
    """H1's hypotheses are unchanged: the extra hydrophobe is only ever on the matched side."""
    caffeine = embedded("CN1C=NC2=C1C(=O)N(C)C(=O)N2C")
    assert perceive.hypothesis(caffeine).features == perceive.perceive(caffeine)
    assert len(perceive.probe(caffeine)) > len(perceive.perceive(caffeine))


def test_counting_a_molecule_without_a_conformer_is_cheap_and_whole() -> None:
    flat = Chem.MolFromSmiles("c1ccccc1")
    assert perceive.counts(flat) == {m.RING: 1, m.HYDROPHOBE: 1}
    assert perceive.counts(Chem.MolFromSmiles("CCO")) == {m.DONOR: 1, m.ACCEPTOR: 1, m.METAL: 1}
    assert perceive.counts(Chem.MolFromSmiles("CC(=O)[O-]")) == {
        m.ACCEPTOR: 2,
        m.NEGATIVE: 1,
        m.METAL: 2,
    }


def test_hydrogens_do_not_change_what_is_counted() -> None:
    """Perception matches on the hydrogen-suppressed copy, so a molecule counts the same spelled
    either way — which is what lets a library file be counted as it is read."""
    smiles = "CC(=O)Nc1ccc(O)cc1"
    assert perceive.counts(Chem.MolFromSmiles(smiles)) == perceive.counts(
        Chem.AddHs(Chem.MolFromSmiles(smiles))
    )
