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
"""Ligands as RDKit molecules with bond orders, in their bound pose."""

from __future__ import annotations

import numpy as np
from rdkit import Chem

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.structure import bond_orders
from chemsuite.apps.viewer.structure.bonds import template_smiles

from ..conftest import only_ligand, without_file_components


def canonical(smiles: str) -> str:
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def flat(mol: Chem.Mol) -> str:
    copy = Chem.Mol(mol)
    Chem.RemoveStereochemistry(copy)
    return Chem.MolToSmiles(copy)


def carbon_centers(mol: Chem.Mol) -> list[str]:
    centers = Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)
    return sorted(label for i, label in centers if mol.GetAtomWithIdx(i).GetSymbol() == "C")


def test_a_cofactor_takes_its_bond_orders_and_stereo_from_the_dictionary(kinase) -> None:
    template = Chem.MolFromSmiles(template_smiles("ATP"))
    for structure, source in ((kinase, molecules.FILE),
                              (without_file_components(kinase), molecules.TEMPLATE)):  # fmt: skip
        ligand = molecules.to_mol(structure, only_ligand(structure))
        assert ligand.source == source and not ligand.guessed
        assert flat(ligand.mol) == flat(template)
        # the ribose's stereocenters come from the pose (a phosphate's are only resonance)
        assert carbon_centers(ligand.mol) == carbon_centers(template)


def test_a_given_smiles_comes_first(lysozyme) -> None:
    smiles = "CCCc1ccccc1O"
    ligand = molecules.to_mol(lysozyme, only_ligand(lysozyme), smiles=smiles)
    assert ligand.source == molecules.SMILES
    assert Chem.MolToSmiles(ligand.mol) == canonical(smiles)


def test_a_smiles_that_does_not_fit_is_passed_over(lysozyme) -> None:
    ligand = molecules.to_mol(lysozyme, only_ligand(lysozyme), smiles="c1ccccc1")
    assert ligand.source == molecules.FILE
    bare = without_file_components(lysozyme)
    ligand = molecules.to_mol(bare, only_ligand(bare), smiles="c1ccccc1")
    assert ligand.source == molecules.GEOMETRY and ligand.guessed


def test_without_a_template_the_geometry_gives_the_bond_orders(lysozyme, thrombin) -> None:
    lysozyme = without_file_components(lysozyme)
    jz4 = molecules.to_mol(lysozyme, only_ligand(lysozyme))
    assert jz4.guessed
    assert Chem.MolToSmiles(jz4.mol) == canonical("CCCc1ccccc1O")  # 2-propylphenol
    ppack = molecules.to_mol(thrombin, only_ligand(thrombin))
    # the file's own 0G6 has the chlorine that left on binding His57, and does not flag it
    assert ppack.guessed
    assert flat(ppack.mol) == canonical("CC(O)C(CCCN=C(N)N)NC(=O)C1CCCN1C(=O)C(N)Cc1ccccc1")


def test_the_geometry_alone_recovers_atp(kinase) -> None:
    residue = only_ligand(kinase)
    bare = Chem.RemoveHs(molecules.to_mol(kinase, residue).mol)
    single = Chem.RWMol(bare)
    for bond in single.GetBonds():
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)
    for atom in single.GetAtoms():
        atom.SetIsAromatic(False)
        atom.SetNoImplicit(True)
    guessed = bond_orders.guess(single.GetMol())
    assert flat(guessed) == flat(Chem.MolFromSmiles(template_smiles("ATP")))


def test_the_pose_atoms_and_uids_are_kept(kinase) -> None:
    residue = only_ligand(kinase)
    mol = molecules.to_mol(kinase, residue).mol
    span = kinase.atoms_of(residue)
    heavy = [i for i in range(span.start, span.stop) if kinase.element[i] != 1]
    assert mol.GetNumAtoms() == len(heavy)
    uids = [atom.GetIntProp("uid") for atom in mol.GetAtoms()]
    assert uids == kinase.uid[heavy].tolist()
    assert np.allclose(mol.GetConformer().GetPositions(), kinase.coords[0][heavy], atol=1e-4)
    info = mol.GetAtomWithIdx(0).GetMonomerInfo()
    assert (info.GetResidueName(), info.GetChainId(), info.GetResidueNumber()) == ("ATP", "E", 355)
    assert mol.GetProp("_Name") == "E/ATP 355"


class _Phosphates:
    """A ligand pKa model with one other form: every P–OH an anion, far the best."""

    name, mean = "phosphates", 6.0

    def microstates(self, mol: Chem.Mol, lower: int, upper: int):
        from chemsuite.chem.ionization.unipka.microstates import Microstate

        h = [a.GetTotalNumHs() for a in mol.GetAtoms()]
        q = [a.GetFormalCharge() for a in mol.GetAtoms()]
        for a in mol.GetAtoms():
            if a.GetAtomicNum() == 8 and h[a.GetIdx()] and any(
                    n.GetAtomicNum() == 15 for n in a.GetNeighbors()):  # fmt: skip
                h[a.GetIdx()] -= 1
                q[a.GetIdx()] -= 1
        drawn = Microstate(tuple(a.GetTotalNumHs() for a in mol.GetAtoms()),
                           tuple(a.GetFormalCharge() for a in mol.GetAtoms()), "")  # fmt: skip
        return {sum(drawn.charges): [drawn], sum(q): [Microstate(tuple(h), tuple(q), "")]}

    def free_energy(self, mol: Chem.Mol) -> float:
        return 100.0 * Chem.GetFormalCharge(mol)  # each anion 100 kT better


def test_the_prepared_form_has_the_structures_own_hydrogens_and_charges(kinase) -> None:
    from chemsuite.apps.viewer.prepare import pipeline

    options = pipeline.Options(waters=pipeline.NONE)
    s = pipeline.prepare(kinase, options, ligand_model=_Phosphates()).structure
    residue = only_ligand(s)
    mol = molecules.prepared_form(s, residue).mol
    span = s.atoms_of(residue)
    atoms = list(range(span.start, span.stop))
    assert mol.GetNumAtoms() == len(atoms)  # every hydrogen is an atom, none added
    by_uid = {atom.GetIntProp("uid"): atom for atom in mol.GetAtoms()}
    assert set(by_uid) == set(s.uid[atoms].tolist())
    positions = mol.GetConformer().GetPositions()
    for i in atoms:
        atom = by_uid[int(s.uid[i])]
        assert atom.GetAtomicNum() == s.element[i] and atom.GetFormalCharge() == s.charge[i]
        assert np.allclose(positions[atom.GetIdx()], s.xyz()[i], atol=1e-4)
        assert atom.GetMonomerInfo().GetName().strip() == s.name[i]
    assert sum(a.GetNumImplicitHs() for a in mol.GetAtoms()) == 0
    assert Chem.GetFormalCharge(mol) == int(s.charge[atoms].sum()) < 0  # ATP's phosphates


def test_a_ligand_bonded_to_the_protein_has_no_form_of_its_own(egfr) -> None:
    import pytest

    residue = [r for r in molecules.ligand_residues(egfr).tolist() if egfr.res_name[r] == "80U"][0]
    with pytest.raises(molecules.FormError, match="CYS 797"):
        molecules.prepared_form(egfr, residue)


def test_a_hydrogen_short_is_an_error_not_a_radical(kinase) -> None:
    import pytest

    from chemsuite.apps.viewer.prepare import pipeline
    from chemsuite.apps.viewer.structure import edit

    s = pipeline.prepare(kinase, pipeline.Options(waters=pipeline.NONE)).structure
    residue = only_ligand(s)
    span = s.atoms_of(residue)
    one_h = [i for i in range(span.start, span.stop) if s.element[i] == 1][0]
    gone = np.zeros(s.n_atoms, dtype=bool)
    gone[one_h] = True
    with pytest.raises(molecules.FormError, match="missing a hydrogen"):
        molecules.prepared_form(edit.delete(s, gone), residue)


def test_an_aromatic_sulfur_is_not_a_radical() -> None:
    """RDKit gives a thiophene's S a radical when its hydrogen count is fixed (4G0C's
    acetazolamide, a thiadiazole, failed to build)."""
    from rdkit.Chem import AllChem

    from chemsuite.apps.viewer.structure import io

    mol = Chem.AddHs(Chem.MolFromSmiles("Cc1cccs1"))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    for atom in mol.GetAtoms():
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f" {atom.GetSymbol()}{atom.GetIdx() + 1:<2}"[:4])
        info.SetResidueName("MTH")
        info.SetResidueNumber(1)
        info.SetChainId("A")
        info.SetIsHeteroAtom(True)
        atom.SetMonomerInfo(info)
    s = io.parse(Chem.MolToPDBBlock(mol), "pdb")
    form = molecules.prepared_form(s, only_ligand(s)).mol
    assert Chem.MolToSmiles(Chem.RemoveHs(form)) == canonical("Cc1cccs1")


def test_a_prepared_ligands_smiles_carries_its_protonation(kinase) -> None:
    """Copying a prepared ligand's SMILES gives the protomer Prepare chose, not the neutral
    drawing: ATP's phosphates are deprotonated in the structure, so they are in the SMILES."""
    from chemsuite.apps.viewer.prepare import pipeline

    s = pipeline.prepare(kinase, pipeline.Options(waters=pipeline.NONE)).structure
    residue = only_ligand(s)
    span = s.atoms_of(residue)
    charge = int(s.charge[span.start : span.stop].sum())
    assert charge < 0  # ATP's phosphates
    smiles = molecules.smiles_of(s, residue)
    assert "[H]" not in smiles  # hydrogens as counts, which is what makes the charges legible
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None and Chem.GetFormalCharge(mol) == charge
    assert "[O-]" in smiles
    # and it is the same molecule the heavy-atom form draws, protonation aside
    neutral = molecules.to_mol(s, residue).mol
    assert mol.GetNumAtoms() == neutral.GetNumAtoms()


def test_a_ligand_with_no_prepared_form_still_has_a_smiles(egfr) -> None:
    """A covalent ligand is no molecule on its own, so there is no protomer to read: the
    heavy-atom form is written instead, since copying must always give a SMILES."""
    residue = [r for r in molecules.ligand_residues(egfr).tolist() if egfr.res_name[r] == "80U"][0]
    smiles = molecules.smiles_of(egfr, residue)
    assert Chem.MolFromSmiles(smiles) is not None
    assert smiles == Chem.MolToSmiles(molecules.to_mol(egfr, residue).mol)
