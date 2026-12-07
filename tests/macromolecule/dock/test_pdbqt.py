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
"""The PDBQT files Vina reads and writes (Meeko)."""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

from chemsuite.macromolecule.dock import pdbqt
from chemsuite.macromolecule.structure.model import AMINO


def test_the_receptor_is_the_polymer_and_what_meeko_can_type(pocket) -> None:
    receptor = pocket.receptor
    lines = [line for line in receptor.pdbqt.splitlines() if line.startswith("ATOM")]
    assert len(lines) > 500
    assert all(line.split()[-1] for line in lines)  # every atom carries an AutoDock type
    # the ligand and the crystallisation additives are not part of a receptor
    assert "80U" in receptor.dropped
    assert not any(line[17:20].strip() == "80U" for line in lines)
    assert all(name == name.strip().upper() for name in receptor.dropped)


def test_the_caps_preparation_puts_at_cut_ends_stay_in_the_receptor(pocket) -> None:
    s = pocket.structure
    caps = {str(n) for n in s.res_name} & {"ACE", "NME"}
    assert caps == {"ACE", "NME"}  # the pocket is cut out of EGFR: it has caps
    lines = [line for line in pocket.receptor.pdbqt.splitlines() if line.startswith("ATOM")]
    written = {line[17:20].strip() for line in lines}
    assert caps <= written and not caps & set(pocket.receptor.dropped)


def test_the_receptor_can_be_narrowed_to_a_part_of_the_protein(pocket) -> None:
    s = pocket.structure
    near = np.isin(s.atom_kind, [AMINO]) & (s.atom_chain == 0)
    narrowed = pdbqt.receptor(s, keep=near)
    assert 0 < len(narrowed.pdbqt.splitlines()) <= len(pocket.receptor.pdbqt.splitlines())
    assert "80U" not in narrowed.dropped  # it was not asked for in the first place


def test_a_receptor_meeko_knows_nothing_of_is_an_error(pocket) -> None:
    s = pocket.structure
    ligand_only = s.residue_of == pocket.residue
    with pytest.raises(pdbqt.PdbqtError, match="receptor"):
        pdbqt.receptor(s, keep=ligand_only)


def test_meeko_never_has_to_download_a_template(pocket) -> None:
    """Every residue that goes into a receptor is one Meeko already has (it fetches otherwise)."""
    known = pdbqt.known_residues()
    assert {"ALA", "HIS", "HOH", "ZN"} <= known
    assert "80U" not in known and "NO3" not in known
    assert all(str(name).strip().upper() in known for name in pocket.structure.res_name[
        np.isin(pocket.structure.res_kind, pdbqt.RECEPTOR_KINDS)
        & ~np.isin(pocket.structure.res_name, list(pocket.receptor.dropped))
    ])  # fmt: skip


def test_a_ligand_survives_the_round_trip_through_pdbqt(pocket) -> None:
    text = pdbqt.ligand(pocket.mol)
    assert text.startswith("REMARK") or "ROOT" in text
    assert "TORSDOF" in text
    (back,) = pdbqt.poses(text)
    heavy, grown = Chem.RemoveHs(pocket.mol), Chem.RemoveHs(back)
    assert grown.GetNumAtoms() == heavy.GetNumAtoms()
    assert Chem.MolToSmiles(grown) == Chem.MolToSmiles(heavy)  # bond orders and all
    # Meeko writes the atoms in its own order (the torsion tree's root first), so the pose is
    # compared where it stands, not atom for atom
    assert rdMolAlign.CalcRMS(grown, heavy) < 0.01


def test_a_pose_is_the_isomer_its_geometry_is() -> None:
    """Docked with its center left undefined, each pose is still one isomer: its tags say which,
    so its SMILES and InChI do too."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(O)c1ccccc1"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    (pose,) = pdbqt.poses(pdbqt.ligand(mol))
    expected = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(expected)
    assert "@" in Chem.MolToSmiles(pose)
    assert Chem.MolToSmiles(Chem.RemoveHs(pose)) == Chem.MolToSmiles(Chem.RemoveHs(expected))


def test_a_ligand_with_no_pose_cannot_be_docked() -> None:
    flat = Chem.MolFromSmiles("CCO")
    with pytest.raises(pdbqt.PdbqtError, match="3D"):
        pdbqt.ligand(flat)


def test_hydrogens_are_added_when_a_pose_has_none() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1O"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    text = pdbqt.ligand(Chem.RemoveHs(mol))
    assert "HD" in text  # the hydroxyl's polar hydrogen is there to donate


def test_output_that_is_not_a_pose_is_an_error() -> None:
    with pytest.raises(pdbqt.PdbqtError):
        pdbqt.poses("not a PDBQT file at all\n")


# -- flexible side chains -----------------------------------------------------------------------
def _backbone(s) -> np.ndarray:
    """The atoms a turning side chain leaves where they are."""
    return np.isin(
        np.array([str(n).strip() for n in s.name]), ["N", "CA", "C", "O", "OXT", "H", "HA"]
    )


def _gatekeepers(s) -> list[int]:
    """EGFR's M790, M793 and C797: the side chains that line the 5GNK pocket."""
    wanted = {"790", "793", "797"}
    return [r for r in range(s.n_residues) if str(s.res_seq[r]) in wanted]


def test_a_rigid_receptor_has_no_flexible_part(pocket) -> None:
    assert pocket.receptor.flexible == ""
    assert pocket.receptor.not_flexible == ()


def test_the_chosen_side_chains_are_written_apart_from_the_rigid_receptor(pocket) -> None:
    s = pocket.structure
    chosen = _gatekeepers(s)
    assert len(chosen) == 3
    made = pdbqt.receptor(s, flexres=chosen)
    assert made.not_flexible == ()
    # each one is its own block, naming the residue it came from
    assert made.flexible.count("BEGIN_RES") == 3
    for residue in chosen:
        assert f"{s.res_name[residue]} A {s.res_seq[residue]}" in made.flexible
    # and a side chain written as flexible is no longer part of the rigid receptor
    assert len(made.pdbqt.splitlines()) < len(pocket.receptor.pdbqt.splitlines())


def test_a_side_chain_that_cannot_turn_is_named_rather_than_turned(pocket) -> None:
    s = pocket.structure
    rigid = {"GLY", "ALA", "PRO"}
    asked = [r for r in range(s.n_residues) if str(s.res_name[r]).strip() in rigid][:3]
    assert asked, "the pocket should hold a glycine, alanine or proline"
    made = pdbqt.receptor(s, flexres=[*asked, pocket.residue])
    refused = dict(made.not_flexible)
    assert len(refused) == len(asked) + 1
    assert all("no side chain to turn" in refused[s.residue_label(r)] for r in asked)
    assert "amino acid" in refused[s.residue_label(pocket.residue)]
    assert made.flexible == ""


def test_a_side_chain_outside_the_receptor_is_not_turned(pocket) -> None:
    s = pocket.structure
    chosen = _gatekeepers(s)
    # keep only the first chain's backbone region, so the gatekeepers are left out
    nothing = np.zeros(s.n_atoms, bool)
    nothing[s.atoms_of(chosen[0])] = True
    made = pdbqt.receptor(s, keep=~nothing, flexres=[chosen[0]])
    assert dict(made.not_flexible)[s.residue_label(chosen[0])] == "it is not part of the receptor"


def test_each_pose_keeps_the_side_chains_where_vina_put_them() -> None:
    block = (
        "BEGIN_RES MET A 790\n"
        "ROOT\n"
        "ATOM      1  CA  MET A 790      32.275  17.976  42.842  1.00  0.00    +0.17 C\n"
        "ENDROOT\n"
        "ATOM      2  CB  MET A 790      31.000  18.500  43.000  1.00  0.00    +0.04 C\n"
        "END_RES MET A 790\n"
    )
    text = f"MODEL 1\n{block}ENDMDL\nMODEL 2\n{block}ENDMDL\n"
    blocks = pdbqt.side_chain_blocks(text)
    assert len(blocks) == 2
    atoms = pdbqt.side_chains(blocks[0])
    assert atoms[("A", "790", "CA")].tolist() == [32.275, 17.976, 42.842]
    assert atoms[("A", "790", "CB")].tolist() == [31.0, 18.5, 43.0]
    assert set(atoms) == {("A", "790", "CA"), ("A", "790", "CB")}


def test_a_rigid_run_leaves_no_side_chain_blocks() -> None:
    assert pdbqt.side_chain_blocks("MODEL 1\nATOM      1  C   LIG\nENDMDL\n") == [""]
    assert pdbqt.side_chains("") == {}


def test_a_pose_puts_the_side_chains_where_vina_moved_them(pocket) -> None:
    s = pocket.structure
    chosen = _gatekeepers(s)
    # a pose that moved one gatekeeper's CB a long way, and nothing else
    residue = chosen[0]
    span = s.atoms_of(residue)
    names = [str(s.name[i]).strip() for i in range(span.start, span.stop)]
    cb = span.start + names.index("CB")
    moved_to = s.xyz(0)[cb] + np.array([2.0, 0.0, 0.0])
    chain = str(s.chain_name[int(s.chain_of[residue])]).strip()
    block = (
        f"BEGIN_RES {s.res_name[residue]} {chain} {s.res_seq[residue]}\n"
        f"ATOM      1  CB  {s.res_name[residue]} {chain} {s.res_seq[residue]}"
        f"    {moved_to[0]:8.3f}{moved_to[1]:8.3f}{moved_to[2]:8.3f}  1.00  0.00    +0.04 C\n"
        f"END_RES\n"
    )
    after, placed, stale = pdbqt.with_side_chains(s, block)
    assert placed.sum() == 1 and placed[cb]
    assert np.allclose(after.xyz(0)[cb], moved_to)
    # nothing else moved
    shifted = np.linalg.norm(after.xyz(0) - s.xyz(0), axis=1) > 1e-6
    assert shifted.tolist() == placed.tolist()
    # what Vina did not report, in the residue it moved, is stale: the backbone never is, and
    # neither is anything Vina placed itself
    assert stale.any()
    assert np.array_equal(stale, np.isin(s.residue_of, [residue]) & ~placed & ~_backbone(s))
    stale_names = {str(s.name[i]).strip() for i in np.flatnonzero(stale)}
    assert not {"N", "CA", "C", "O", "H", "HA"} & stale_names
    assert not stale[placed].any()


def test_a_rigid_pose_leaves_the_structure_exactly_as_it_was(pocket) -> None:
    after, placed, stale = pdbqt.with_side_chains(pocket.structure, "")
    assert after is pocket.structure
    assert not placed.any() and not stale.any()


def test_a_side_chain_for_a_residue_the_protein_has_not_got_is_passed_over(pocket) -> None:
    block = (
        "BEGIN_RES SER Z 999\n"
        "ATOM      1  CB  SER Z 999       1.000   2.000   3.000  1.00  0.00    +0.04 C\n"
        "END_RES\n"
    )
    after, placed, stale = pdbqt.with_side_chains(pocket.structure, block)
    assert after is pocket.structure and not placed.any() and not stale.any()
