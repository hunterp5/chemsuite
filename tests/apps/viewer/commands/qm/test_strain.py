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
"""Simulation ▸ Ligand Strain…: the number per pose, and the column it lands in.

The strain itself is the engine's (``tests/apps/viewer/qm/``); these tests are the bridge —
that the poses chosen are the ones asked for, that a pose xtb will not do is counted while the
rest go on, that cancelling keeps what was finished, and that the run comes back with the
column and nothing else about it changed.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.commands import structures
from chemsuite.apps.viewer.commands.qm import strain as command
from chemsuite.apps.viewer.commands.window import macromolecule_workspace, open_viewer
from chemsuite.apps.viewer.qm import strain as engine
from chemsuite.apps.viewer.workspace.poses import DockedPoses, Pose, PoseStrain
from tests.apps.viewer.qm.conftest import BANNER, fake_xtb
from tests.both_apps import save_and_reopen, viewer_context
from tests.gui import gui

pytestmark = gui
DATA = Path(__file__).resolve().parents[4] / "data" / "protein"


def posed(smiles: str, ligand: str, rank: int = 1, affinity: float = -8.5) -> Pose:
    """A pose of *smiles* with the hydrogens docking leaves on it."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=5) == 0
    return Pose(ligand, rank, affinity, 0.0, 0.0, Chem.MolToMolBlock(mol))


def a_run() -> DockedPoses:
    """Two ligands, two poses each, as a docking run leaves them."""
    return DockedPoses(
        "1CRN",
        (
            posed("CCO", "ethanol", 1, -8.5),
            posed("CCO", "ethanol", 2, -7.5),
            posed("c1ccccc1O", "phenol", 1, -9.0),
            posed("c1ccccc1O", "phenol", 2, -8.0),
        ),
    )


@pytest.fixture
def docked(window, qtbot, tmp_path, monkeypatch):
    """An open viewer with a protein docked into, and a stand-in xtb behind the strain.

    The protein is really opened, because a run whose protein has gone is dropped on the way
    out of the document and the saving tests below would prove nothing without it.
    """
    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = viewer_context(window)
    open_viewer(ctx)
    job = structures.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    macromolecule_workspace(ctx).add_docked(a_run())
    # -42.0 wherever the pose's own energy is taken — a single point, or the constrained
    # optimization a preparation makes — and -42.1 at the free minimum, so the strain is the
    # same 0.1 Hartree whichever preparation is the default
    program = fake_xtb(
        tmp_path,
        f"""
        held = "--input" in sys.argv
        if "--opt" in sys.argv:
            Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
            print({BANNER!r}.format(energy=-42.0 if held else -42.1))
        else:
            print({BANNER!r}.format(energy=-42.0))
        """,
    )
    monkeypatch.setattr(command, "program", lambda _ctx, threads=1: program)
    return window


def finished(qtbot, job):
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)


def kept_run(window) -> DockedPoses:
    return macromolecule_workspace(viewer_context(window)).docked("1CRN", 1)


# -- the number ----------------------------------------------------------------------------------
def test_every_pose_comes_back_with_its_strain(docked, qtbot) -> None:
    ctx = viewer_context(docked)
    job = command.measure_poses(ctx, kept_run(docked))
    finished(qtbot, job)
    run = kept_run(docked)
    assert all(pose.strain is not None for pose in run.poses)
    assert run.strained
    found = run.poses[0].strain
    assert found.kcal == pytest.approx(0.1 * 627.5094740631, rel=1e-6)
    assert found.method == "gfn2" and found.solvent == ""


def test_the_poses_keep_their_rank_and_affinity(docked, qtbot) -> None:
    """Strain is not a score: it does not replace the affinity and does not re-rank."""
    before = kept_run(docked)
    finished(qtbot, command.measure_poses(viewer_context(docked), before))
    after = kept_run(docked)
    assert [(p.ligand, p.rank, p.affinity) for p in after.poses] == [
        (p.ligand, p.rank, p.affinity) for p in before.poses
    ]
    assert [p.molblock for p in after.poses] == [p.molblock for p in before.poses]


def test_only_the_poses_asked_for_are_measured(docked, qtbot) -> None:
    run = kept_run(docked)
    finished(qtbot, command.measure_poses(viewer_context(docked), run, [0, 2]))
    after = kept_run(docked)
    assert [pose.strain is not None for pose in after.poses] == [True, False, True, False]


def test_the_best_pose_of_each_ligand_is_found_by_rank(docked) -> None:
    run = kept_run(docked)
    assert command.best_per_ligand(run) == [0, 2]
    turned = DockedPoses("1CRN", tuple(reversed(run.poses)), number=1)
    assert command.best_per_ligand(turned) == [1, 3], "by rank, not by place in the list"


def test_a_pose_xtb_will_not_do_is_counted_and_the_rest_go_on(docked, qtbot) -> None:
    """One unreadable pose in a set must not lose the others."""
    ctx = viewer_context(docked)
    run = kept_run(docked)
    broken = run.poses[1:2][0]
    macromolecule_workspace(ctx).replace_docked(
        DockedPoses(
            "1CRN",
            (
                run.poses[0],
                Pose(broken.ligand, 2, -7.5, 0.0, 0.0, "not a molblock"),
                *run.poses[2:],
            ),
            number=1,
        )
    )
    job = command.measure_poses(ctx, kept_run(docked))
    finished(qtbot, job)
    after = kept_run(docked)
    assert [pose.strain is not None for pose in after.poses] == [True, False, True, True]
    assert "1 that xtb could not do" in (job.summary or "")


def test_nothing_is_started_when_there_is_no_xtb(docked, monkeypatch) -> None:
    ctx = viewer_context(docked)
    monkeypatch.setattr(command, "problem", lambda _ctx: "No xtb is set up yet.")
    assert command.measure_poses(ctx, kept_run(docked)) is None


def test_a_run_with_no_poses_chosen_starts_nothing(docked) -> None:
    ctx = viewer_context(docked)
    assert command.measure_poses(ctx, kept_run(docked), []) is None


# -- what is said and kept -------------------------------------------------------------------
def test_the_summary_names_the_worst_strain(docked, qtbot) -> None:
    job = command.measure_poses(viewer_context(docked), kept_run(docked))
    finished(qtbot, job)
    said = job.summary or ""
    assert "4 poses measured" in said and "worst 62.8 kcal/mol" in said


def test_a_run_removed_while_the_job_ran_is_not_put_back(docked, qtbot) -> None:
    ctx = viewer_context(docked)
    run = kept_run(docked)
    job = command.measure_poses(ctx, run)
    macromolecule_workspace(ctx).drop_docked("1CRN", 1)
    finished(qtbot, job)
    assert macromolecule_workspace(ctx).docked("1CRN", 1) is None


def test_the_strain_comes_back_with_the_document(docked, qtbot, tmp_path) -> None:
    finished(qtbot, command.measure_poses(viewer_context(docked), kept_run(docked)))
    before = kept_run(docked)
    save_and_reopen(docked, qtbot, tmp_path)
    assert kept_run(docked) == before


def test_a_pose_never_measured_reads_back_as_never_measured(docked, qtbot, tmp_path) -> None:
    """A strain with no number is no strain at all: an unmeasured pose must not read back as
    one measured at zero, which is the number a perfect pose has."""
    finished(qtbot, command.measure_poses(viewer_context(docked), kept_run(docked), [0]))
    save_and_reopen(docked, qtbot, tmp_path)
    run = kept_run(docked)
    assert run.poses[0].strain is not None and run.poses[1].strain is None
    assert run.strained


# -- the preparation -----------------------------------------------------------------------------
def test_the_measured_preparation_is_the_default_and_is_recorded(docked, qtbot) -> None:
    """Which preparation is used was measured on real docked poses, not argued
    (``docs/qm/x1-review.md``); every number records the one that made it."""
    assert command.StrainSettings().prepare in engine.PREPARATIONS
    finished(qtbot, command.measure_poses(viewer_context(docked), kept_run(docked), [0]))
    found = kept_run(docked).poses[0].strain
    assert isinstance(found, PoseStrain)
    assert found.prepared == command.StrainSettings().prepare


def test_cancelling_keeps_the_poses_already_measured(window, qtbot, tmp_path, monkeypatch) -> None:
    """Per-row work keeps its finished rows: a chemist who stops a long run keeps what it did."""
    import threading

    from chemsuite.ui.shell import graphics

    monkeypatch.setattr(graphics, "_problem", None)
    ctx = viewer_context(window)
    open_viewer(ctx)
    job_ = structures.open_protein(ctx, [str(DATA / "1crn.cif.gz")])
    qtbot.waitUntil(lambda: not job_.running, timeout=30_000)
    macromolecule_workspace(ctx).add_docked(a_run())

    started, release = threading.Event(), threading.Event()
    real = command.strain_of

    def slow(ligand, molblock, engine_, settings, cancel=None):
        found = real(ligand, molblock, engine_, settings, cancel)
        started.set()
        release.wait(30)  # held open so the cancel lands while poses are still unmeasured
        return found

    program = fake_xtb(
        tmp_path,
        f"""
        held = "--input" in sys.argv
        if "--opt" in sys.argv:
            Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
            print({BANNER!r}.format(energy=-42.0 if held else -42.1))
        else:
            print({BANNER!r}.format(energy=-42.0))
        """,
    )
    monkeypatch.setattr(command, "program", lambda _ctx, threads=1: program)
    monkeypatch.setattr(command, "strain_of", slow)
    # one at a time, so what is finished when the cancel lands is knowable
    monkeypatch.setattr(command, "child_workers", lambda: 1)

    job = command.measure_poses(ctx, kept_run(window), [0, 1, 2, 3])
    try:
        assert started.wait(30)
        job.cancel()
    finally:
        release.set()
    finished(qtbot, job)
    run = kept_run(window)
    measured = [pose for pose in run.poses if pose.strain is not None]
    assert measured, "the poses that finished before the cancel are kept"
    assert len(measured) < len(run.poses), "and the rest are left unmeasured"
    assert run.strained
