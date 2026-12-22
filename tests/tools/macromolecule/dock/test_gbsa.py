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
"""Rescore Poses… with MM/GBSA (``docs/GBSA_PLAN.md``, G2): the pose put back into the prepared
protein, and the run that comes out.

The scoring itself is the engine's (``tests/macromolecule/simulate/test_gbsa.py``, which runs
OpenMM); these tests are the bridge — that the complex a pose makes is one the force field can
be built over at all, and that the run the document keeps says it is a ΔE and not an affinity.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import VIEWER
from chemsuite.macromolecule.prepare import pipeline
from chemsuite.macromolecule.simulate import build
from chemsuite.macromolecule.simulate import gbsa as engine
from chemsuite.macromolecule.simulate.spec import MOLECULE
from chemsuite.macromolecule.structure import store
from chemsuite.macromolecule.workspace.poses import MMGBSA, MMGBSA_SCORE, RESCORED, Pose
from chemsuite.tools.macromolecule import tool
from chemsuite.tools.macromolecule.dock import dock_dialog, gbsa
from chemsuite.tools.macromolecule.prepare import prepare_dialog
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[3] / "data" / "protein"


def posed(smiles: str, ligand: str = "ethanol", rank: int = 1, affinity: float = -8.5) -> Pose:
    """A pose of *smiles*, embedded with its hydrogens as docking leaves them."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=5)
    return Pose(ligand, rank, affinity, 0.0, 0.0, Chem.MolToMolBlock(mol))


def result(total: float, fallbacks: tuple[str, ...] = ()) -> engine.GbsaResult:
    """A score whose terms add up to *total*, as the engine reports one."""
    delta = engine.Energy(vdw=total, elec=-2.0, gb=3.0, sa=-1.0)  # the three cancel
    return engine.GbsaResult(delta, delta, engine.Energy(), engine.Energy(), fallbacks)


@pytest.fixture
def prepared(window, qtbot, monkeypatch):
    """Crambin in the document, prepared: the one thing MM/GBSA insists on."""
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = ToolContext(window, VIEWER)
    job = tool.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    asset = window.workspace.table.assets["1CRN"]
    options = pipeline.Options()
    done = pipeline.prepare(store.as_structure(asset.payload), options)
    workspace = tool.macromolecule_workspace(ctx)
    workspace.session().edit("Prepare", {"1CRN": done.structure})
    workspace.set_prepared(prepare_dialog.record_of("1CRN", done, options))
    return window


# -- the pose in the protein ---------------------------------------------------------------------
def test_a_pose_goes_into_the_prepared_protein_as_its_own_last_residue(prepared) -> None:
    s = store.as_structure(prepared.workspace.table.assets["1CRN"].payload)
    pose = posed("CCO")
    made = gbsa.complex_of(s, pose)
    assert made.residue == made.structure.n_residues - 1 == s.n_residues
    assert made.structure.res_name[made.residue] == gbsa.LIGAND_NAME
    assert made.structure.n_atoms == s.n_atoms + 9  # ethanol with its hydrogens
    assert made.smiles == "CCO"  # the hydrogens as counts: what the builder fits
    mol = gbsa.ligand_of(pose)
    placed = made.structure.xyz(0)[s.n_atoms :]
    assert np.allclose(placed, mol.GetConformer().GetPositions(), atol=1e-3)
    names = made.structure.name[s.n_atoms :].tolist()
    assert names[:3] == ["C1", "C2", "O1"] and len(set(names)) == len(names)


def test_the_complex_is_one_the_force_field_can_be_built_over(prepared) -> None:
    """The point of the whole exercise: a pose that does not read as a molecule cannot be
    scored, and bond orders guessed from the geometry are refused by the builder."""
    s = store.as_structure(prepared.workspace.table.assets["1CRN"].payload)
    record = tool.macromolecule_workspace(ToolContext(prepared, VIEWER)).prepared("1CRN")
    made = gbsa.complex_of(s, posed("c1ccccc1O", "phenol"))
    system = build.system_spec(
        made.structure, record.states_on(made.structure), {made.residue: made.smiles}
    )
    assert system.residues[made.residue].kind == MOLECULE
    assert system.residues[made.residue].count == 13  # phenol with its hydrogens
    assert [m.residue for m in system.molecules] == [made.residue]
    whole, receptor, ligand = engine.split(system, made.residue)
    assert len(ligand.atoms) == 13 and len(whole.atoms) == len(receptor.atoms) + 13


def test_a_charged_pose_is_scored_as_the_protomer_that_was_docked(prepared) -> None:
    s = store.as_structure(prepared.workspace.table.assets["1CRN"].payload)
    made = gbsa.complex_of(s, posed("CC(=O)[O-]", "acetate"))
    charges = made.structure.charge[s.n_atoms :]
    assert charges.sum() == -1 and made.smiles == "CC(=O)[O-]"
    record = tool.macromolecule_workspace(ToolContext(prepared, VIEWER)).prepared("1CRN")
    system = build.system_spec(
        made.structure, record.states_on(made.structure), {made.residue: made.smiles}
    )
    assert system.residues[made.residue].kind == MOLECULE


def test_a_pose_that_cannot_be_read_is_refused_and_not_guessed_at(prepared) -> None:
    s = store.as_structure(prepared.workspace.table.assets["1CRN"].payload)
    with pytest.raises(gbsa.PoseError):
        gbsa.complex_of(s, Pose("junk", 1, -1.0, 0.0, 0.0, "not a molblock"))
    empty = Pose(
        "empty",
        1,
        -1.0,
        0.0,
        0.0,
        "\n     RDKit\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n",
    )
    with pytest.raises(gbsa.PoseError):
        gbsa.complex_of(s, empty)  # no atoms: nothing to score


# -- what the charge model is asked for ------------------------------------------------------
def test_two_poses_of_one_ligand_are_one_molecule_to_the_charge_model() -> None:
    """The charges are a graph model's, so the ligand's nine poses pay for them once."""
    one, two = posed("CCO"), posed("CCO", rank=2, affinity=-7.1)
    assert gbsa.graph_key(gbsa.ligand_of(one)) == gbsa.graph_key(gbsa.ligand_of(two))
    other = posed("CC(=O)[O-]", "acetate")
    assert gbsa.graph_key(gbsa.ligand_of(other)) != gbsa.graph_key(gbsa.ligand_of(one))


# -- the run that comes out --------------------------------------------------------------------
def test_the_run_is_ranked_by_delta_e_with_its_terms_and_its_caveat() -> None:
    poses = [posed("CCO", "ethanol"), posed("CCCl", "chloro"), posed("CCC", "propane")]
    scores = [result(-5.0), result(-12.0, ("Cl",)), None]
    run = gbsa.scored_poses("1CRN", poses, scores)
    assert run.scoring == MMGBSA and run.kind == RESCORED and run.score_name == MMGBSA_SCORE
    assert run.failed == 1 and [pose.ligand for pose in run.poses] == ["chloro", "ethanol"]
    best = run.poses[0]
    assert best.rank == 1 and best.affinity == pytest.approx(-12.0)
    assert best.terms == (("vdW", -12.0), ("Elec", -2.0), ("GB", 3.0), ("SA", -1.0))
    assert "no parameters for Cl" in best.note and run.poses[1].note == ""
    assert run.poses[1].molblock == poses[0].molblock  # the pose itself is untouched


def test_rescoring_keeps_the_run_with_the_protein_and_says_what_it_scored(
    prepared, qtbot, monkeypatch
) -> None:
    monkeypatch.setattr(gbsa, "ready", lambda: "")
    monkeypatch.setattr(gbsa, "simulator", lambda: _NoWorker())
    scores = iter([result(-9.0), result(-4.0)])
    monkeypatch.setattr(gbsa, "score_pose", lambda *a, **k: next(scores))
    ctx = ToolContext(prepared, VIEWER)
    poses = [posed("CCO", "ethanol"), posed("CCO", "ethanol", rank=2, affinity=-7.1)]
    job = gbsa.rescore_kept(ctx, "1CRN", poses)
    qtbot.waitUntil(lambda: not job.running, timeout=60_000)
    runs = tool.macromolecule_workspace(ctx).runs("1CRN")
    assert len(runs) == 1 and runs[-1].scoring == MMGBSA and runs[-1].number == 1
    assert [pose.affinity for pose in runs[-1].poses] == [-9.0, -4.0]


def test_rescoring_does_nothing_without_poses_or_without_a_prepared_protein(
    prepared, monkeypatch
) -> None:
    monkeypatch.setattr(gbsa, "ready", lambda: "")
    ctx = ToolContext(prepared, VIEWER)
    assert gbsa.rescore_kept(ctx, "1CRN", []) is None
    assert gbsa.problem(ctx, "1CRN") == ""
    assert gbsa.problem(ctx, "nothing") == "There is no such protein"
    monkeypatch.setattr(gbsa, "ready", lambda: "OpenMM is not set up")
    assert gbsa.problem(ctx, "1CRN") == "OpenMM is not set up"
    assert gbsa.rescore_kept(ctx, "1CRN", [posed("CCO")]) is None


def test_an_unprepared_protein_is_told_to_prepare_rather_than_half_scored(
    window, qtbot, monkeypatch
) -> None:
    from chemsuite.app.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    monkeypatch.setattr(gbsa, "ready", lambda: "")
    ctx = ToolContext(window, VIEWER)
    job = tool.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    assert gbsa.problem(ctx, "1CRN").startswith("Prepare 1CRN first")


# -- the dialog ----------------------------------------------------------------------------------
def test_mmgbsa_is_offered_in_rescore_poses_only_where_it_can_run(prepared, monkeypatch) -> None:
    monkeypatch.setattr(gbsa, "ready", lambda: "")
    dialog = dock_dialog.RescoreDialog(ToolContext(prepared, VIEWER))
    assert dialog.scoring.buttons[MMGBSA].isEnabled()
    dialog.scoring.set_value(MMGBSA)
    assert not dialog.source.buttons[dock_dialog.TABLE].isEnabled()  # poses, not rows
    assert dialog.source.value() == dock_dialog.KEPT
    dialog.close()


def test_without_openmm_mmgbsa_cannot_be_chosen(prepared, monkeypatch) -> None:
    monkeypatch.setattr(gbsa, "ready", lambda: "OpenMM is not set up")
    dialog = dock_dialog.RescoreDialog(ToolContext(prepared, VIEWER))
    button = dialog.scoring.buttons[MMGBSA]
    assert not button.isEnabled() and button.toolTip() == "OpenMM is not set up"
    assert not button.isChecked() and dialog.source.buttons[dock_dialog.TABLE].isEnabled()
    dialog.close()


class _NoWorker:
    """A worker that is never asked anything: the scoring itself is stood in for."""

    def close(self) -> None:
        pass
