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
"""The bundled AutoDock Vina binary."""

from __future__ import annotations

import json

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

from chemsuite.core.jobs import CancelToken
from chemsuite.macromolecule.dock import pdbqt, vina


def _output(affinity: float = -9.191) -> str:
    """An output PDBQT as Vina writes one: Meeko's ligand with Vina's result line added."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    result = f"REMARK VINA RESULT:   {affinity:8.3f}      0.000      1.234"
    return "\n".join(["MODEL 1", result, *pdbqt.ligand(mol).splitlines(), "ENDMDL"]) + "\n"


def test_the_binary_ships_with_its_licence_and_its_hashes() -> None:
    licence = vina.BIN / "LICENSE-AutoDock-Vina.txt"
    assert "Apache License" in licence.read_text(encoding="utf-8")
    assert "AutoDock Vina" in (vina.BIN / "NOTICE").read_text(encoding="utf-8")
    pinned = json.loads((vina.BIN / "checksums.json").read_text(encoding="utf-8"))
    assert set(pinned["files"]) == set(vina.BINARIES.values())


def test_the_bundled_binary_runs_and_says_what_it_is() -> None:
    assert vina.executable().exists()
    assert vina.version().startswith("AutoDock Vina v")


def test_an_unknown_scoring_function_is_refused(pocket) -> None:
    with pytest.raises(vina.VinaError, match="scoring"):
        vina.dock_one(pdbqt.Receptor(""), pocket.mol, pocket.box, vina.Options(scoring="glide"))


def test_a_cancelled_run_stops_the_binary(pocket) -> None:
    from chemsuite.core.jobs import Cancelled

    cancel = CancelToken()
    cancel.cancel()
    with pytest.raises(Cancelled):
        vina.dock_one(
            pocket.receptor, pocket.mol, pocket.box, vina.Options(exhaustiveness=32), cancel
        )


def test_the_affinities_come_from_the_output() -> None:
    (pose,) = vina._poses(_output(-9.191))
    assert (pose.rank, pose.affinity, pose.rmsd_lb, pose.rmsd_ub) == (1, -9.191, 0.0, 1.234)
    assert Chem.MolToSmiles(Chem.RemoveHs(pose.mol)) == "CCO"


def test_an_output_whose_scores_are_missing_is_an_error() -> None:
    silent = _output().replace("REMARK VINA RESULT", "REMARK NOTHING")
    with pytest.raises(vina.VinaError, match="scores"):
        vina._poses(silent)


@pytest.mark.slow
def test_docking_a_ligand_back_into_its_own_pocket_finds_its_pose(pocket) -> None:
    """The real binary, at the lowest exhaustiveness there is: poses, ranked, inside the box."""
    poses = vina.dock_one(
        pocket.receptor, pocket.mol, pocket.box, vina.Options(exhaustiveness=1, poses=3)
    )
    assert poses
    assert [p.rank for p in poses] == list(range(1, len(poses) + 1))
    assert poses == sorted(poses, key=lambda p: p.affinity)
    for pose in poses:
        heavy = Chem.RemoveHs(pose.mol)
        assert pocket.box.holds(heavy.GetConformer().GetPositions())
        assert heavy.GetNumAtoms() == Chem.RemoveHs(pocket.mol).GetNumAtoms()
    assert poses[0].affinity < -5  # a 35-atom inhibitor in its own pocket


def test_a_pose_can_be_scored_where_it_stands(pocket) -> None:
    crystal = vina.score_only(pocket.receptor, pocket.mol)
    assert -20 < crystal < 0
    pushed = Chem.Mol(pocket.mol)
    conformer = pushed.GetConformer()
    for i in range(pushed.GetNumAtoms()):
        x, y, z = conformer.GetAtomPosition(i)
        conformer.SetAtomPosition(i, (x + 30.0, y, z))
    assert vina.score_only(pocket.receptor, pushed) > crystal  # nowhere near the protein


@pytest.mark.bench
def test_the_top_pose_is_the_crystal_pose(pocket) -> None:
    """Redocking 80U into 5GNK at Vina's own default: within 2 Å of where the crystal has it."""
    poses = vina.dock_one(pocket.receptor, pocket.mol, pocket.box)
    rmsd = rdMolAlign.CalcRMS(Chem.RemoveHs(poses[0].mol), Chem.RemoveHs(pocket.mol))
    assert rmsd < 2.0


# -- flexible side chains -----------------------------------------------------------------------
def test_a_rigid_receptor_is_docked_without_the_flex_flag(pocket, monkeypatch) -> None:
    seen: list[list[str]] = []

    def watch(command, cancel, cwd=None):
        seen.append(command)
        raise vina.VinaError("stopped on purpose")

    monkeypatch.setattr(vina, "_run", watch)
    with pytest.raises(vina.VinaError):
        vina.dock_one(pocket.receptor, pocket.mol, pocket.box)
    assert not any(arg.startswith("--flex") for arg in seen[0])


def test_a_flexible_receptor_passes_its_side_chains_as_a_file(pocket, monkeypatch) -> None:
    made = pdbqt.receptor(pocket.structure, flexres=_flexible(pocket.structure))
    assert made.flexible
    written: list[str] = []

    def watch(command, cancel, cwd=None):
        written.append((cwd / "flex.pdbqt").read_text(encoding="utf-8"))
        raise vina.VinaError("stopped on purpose")

    monkeypatch.setattr(vina, "_run", watch)
    with pytest.raises(vina.VinaError):
        vina.dock_one(made, pocket.mol, pocket.box)
    assert written[0] == made.flexible


def _flexible(s) -> list[int]:
    return [r for r in range(s.n_residues) if str(s.res_seq[r]) in {"790", "793", "797"}]


@pytest.mark.slow
def test_a_flexible_run_moves_the_side_chains_it_was_given(pocket) -> None:
    """The real binary with --flex: the gatekeepers come back where Vina put them."""
    s = pocket.structure
    made = pdbqt.receptor(s, flexres=_flexible(s))
    poses = vina.dock_one(made, pocket.mol, pocket.box, vina.Options(exhaustiveness=1, poses=3))
    assert poses
    assert all(pose.sidechains for pose in poses)
    atoms = pdbqt.side_chains(poses[0].sidechains)
    assert {chain for chain, _seq, _name in atoms} == {"A"}
    assert {seq for _chain, seq, _name in atoms} == {"790", "793", "797"}
    # the names are the structure's own, which is what matches a side chain back to it
    where = {pdbqt.monomer_key(s, r): r for r in range(s.n_residues)}
    moved = 0.0
    for (chain, seq, name), point in atoms.items():
        residue = where[f"{chain}:{seq}"]
        span = s.atoms_of(residue)
        names = [str(s.name[i]).strip() for i in range(span.start, span.stop)]
        assert name in names, f"{name} is not an atom of {s.residue_label(residue)}"
        was = s.xyz(0)[span.start + names.index(name)]
        moved = max(moved, float(np.linalg.norm(was - point)))
    assert moved > 0.5, "no side chain moved at all"

    # put back into the structure, only the side chains move, and the only atoms left stale
    # are the non-polar hydrogens Meeko merges away and Vina therefore never reports
    after, placed, stale = pdbqt.with_side_chains(s, poses[0].sidechains)
    shifted = np.linalg.norm(after.xyz(0) - s.xyz(0), axis=1) > 1e-6
    assert shifted.sum() and not shifted[~placed].any()
    stale_names = {str(s.name[i]).strip() for i in np.flatnonzero(stale)}
    assert stale_names and all(name.startswith("H") for name in stale_names)


@pytest.mark.slow
def test_a_rigid_run_leaves_every_pose_without_side_chains(pocket) -> None:
    poses = vina.dock_one(
        pocket.receptor, pocket.mol, pocket.box, vina.Options(exhaustiveness=1, poses=2)
    )
    assert poses and all(pose.sidechains == "" for pose in poses)
