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
"""Many ligands, with either engine: order, progress, failures, cancel and how many at once.

The binaries themselves are tested in ``test_vina.py`` and ``test_gnina.py``; here they are
stood in for, so these tests are about what :mod:`chemsuite.apps.viewer.dock.run` does with
their results. **No test here runs gnina**, which is never installed on a test machine.
"""

from __future__ import annotations

import time

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.apps.viewer.dock import gnina, run, vina
from chemsuite.apps.viewer.dock.box import Box
from chemsuite.apps.viewer.dock.pdbqt import Receptor
from chemsuite.apps.viewer.dock.vina import Pose
from chemsuite.core.jobs import Canceled, CancelToken
from chemsuite.core.jobs.parallel import child_workers

BOX = Box((0.0, 0.0, 0.0), (10.0, 10.0, 10.0))
RECEPTOR = Receptor("receptor")


def _mol(smiles: str = "CCO", seed: int = 1) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=seed)
    return mol


@pytest.fixture
def stub(monkeypatch) -> list[Chem.Mol]:
    """Vina stood in for: each ligand gets one pose whose affinity says which ligand it was."""
    order: list[Chem.Mol] = []

    def fake(receptor, mol, box, options=None, cancel=None, cache=None, files=None):
        order.append(mol)
        if mol.GetNumAtoms() < 4:
            raise vina.VinaError("too small to dock")
        return [Pose(mol, 1, -float(mol.GetNumAtoms())), Pose(mol, 2, -1.0)]

    monkeypatch.setattr(run, "dock_one", fake)
    return order


def test_every_ligand_comes_back_in_the_order_it_was_given(stub) -> None:
    mols = [_mol("CCO"), _mol("c1ccccc1"), _mol("CCCCO")]
    seen: list[tuple[int, int]] = []
    results = run.dock_many(RECEPTOR, mols, BOX, progress=lambda k, n: seen.append((k, n)))
    assert [d.index for d in results] == [0, 1, 2]
    assert [len(d.poses) for d in results] == [2, 2, 2]
    assert [round(-d.best.affinity) for d in results] == [m.GetNumAtoms() for m in mols]
    assert seen[-1] == (3, 3) and len(seen) == 3


def test_a_ligand_vina_will_not_dock_is_an_error_beside_the_others(stub) -> None:
    results = run.dock_many(RECEPTOR, [_mol("CCO"), Chem.AddHs(Chem.MolFromSmiles("O"))], BOX)
    assert results[0].poses and not results[0].error
    assert results[1].error == "too small to dock" and results[1].best is None


def test_the_receptor_is_written_once_for_the_whole_run(monkeypatch) -> None:
    """Every ligand of a run is docked against one receptor file, written before the first of
    them and gone with the run: it is the whole protein, and writing it per ligand copied the
    whole of it for every ligand in a library."""
    seen: list[vina.Written] = []

    def fake(receptor, mol, box, options=None, cancel=None, cache=None, files=None):
        seen.append(files)
        assert files.receptor.read_text(encoding="utf-8") == "rigid part"
        assert files.flexible is not None  # the --flex file is written beside it
        assert files.flexible.read_text(encoding="utf-8") == "ATOM  flex"
        return [Pose(mol, 1, -7.0)]

    monkeypatch.setattr(run, "dock_one", fake)
    receptor = Receptor("rigid part", flexible="ATOM  flex")
    results = run.dock_many(receptor, [_mol("CCO"), _mol("CCCCO"), _mol("c1ccccc1")], BOX)
    assert len(results) == 3
    assert len({f.receptor for f in seen}) == 1  # one file, not one a ligand
    assert not seen[0].receptor.exists()  # the folder goes when the run does


def test_a_rigid_receptor_is_written_without_a_flex_file(monkeypatch) -> None:
    """Nothing is passed as ``--flex`` unless the receptor has flexible side chains."""
    seen: list[vina.Written] = []

    def fake(receptor, mol, box, options=None, cancel=None, cache=None, files=None):
        seen.append(files)
        return [Pose(mol, 1, -7.0)]

    monkeypatch.setattr(run, "dock_one", fake)
    run.dock_many(RECEPTOR, [_mol("CCO")], BOX)
    assert seen[0].flexible is None


def test_a_ligand_with_no_3d_is_an_error_not_a_crash() -> None:
    (result,) = run.dock_many(RECEPTOR, [Chem.MolFromSmiles("CCO")], BOX)
    assert "3D" in result.error


def test_nothing_to_dock_is_nothing_to_do(stub) -> None:
    assert run.dock_many(RECEPTOR, [], BOX) == []


def test_a_cancel_keeps_the_ligands_that_finished(monkeypatch) -> None:
    cancel = CancelToken()

    def fake(receptor, mol, box, options=None, cancel=None, cache=None, files=None):
        if mol.GetNumAtoms() > 9 and cancel is not None:  # benzene, the second, cancels the run
            cancel.cancel()
        return [Pose(mol, 1, -1.0)]

    monkeypatch.setattr(run, "dock_one", fake)
    mols = [_mol("CCO"), _mol("c1ccccc1"), _mol("CCO"), _mol("CCO")]
    with pytest.raises(Canceled) as stopped:
        run.dock_many(RECEPTOR, mols, BOX, cancel=cancel, workers=1)
    kept = stopped.value.partial
    # what finished is kept, in order, and the rest was never started
    assert [d.index for d in kept] == list(range(len(kept)))
    assert 0 < len(kept) < len(mols)


def test_rescoring_gives_one_pose_a_ligand(monkeypatch) -> None:
    def fake(receptor, mol, box=None, options=None, cancel=None, cache=None, files=None):
        return -7.5

    monkeypatch.setattr(run, "score_only", fake)
    results = run.rescore_many(RECEPTOR, [_mol("CCO"), _mol("CCCO")])
    assert [d.best.affinity for d in results] == [-7.5, -7.5]
    assert all(len(d.poses) == 1 and d.best.rank == 1 for d in results)


# -- gnina, the other engine ---------------------------------------------------------------
GNINA = gnina.Program("/usr/local/bin/gnina")


def _gnina_pose(mol: Chem.Mol, rank: int, score: float) -> Pose:
    return Pose(mol, rank, -7.0, cnn_score=score, cnn_affinity=score * 10)


def test_gnina_docks_the_run_when_its_options_are_the_ones_given(monkeypatch) -> None:
    """The engine is the options a run is handed: gnina's send the ligands to gnina, with the
    configured program, and never to the bundled Vina."""
    seen: list[gnina.Program | None] = []

    def fake(receptor, mol, box, options=None, cancel=None, program=None, files=None):
        seen.append(program)
        assert isinstance(options, gnina.Options)
        assert files is not None  # the same receptor file the whole run shares
        return [_gnina_pose(mol, 1, 0.9)]

    monkeypatch.setattr(gnina, "dock_one", fake)
    monkeypatch.setattr(run, "dock_one", _no_vina)
    results = run.dock_many(
        RECEPTOR, [_mol("CCO"), _mol("CCCO")], BOX, gnina.Options(), program=GNINA
    )
    assert [d.best.cnn_score for d in results] == [0.9, 0.9]
    assert seen == [GNINA, GNINA]


def test_a_ligand_gnina_will_not_dock_is_an_error_beside_the_others(monkeypatch) -> None:
    def fake(receptor, mol, box, options=None, cancel=None, program=None, files=None):
        if mol.GetNumAtoms() < 4:
            raise gnina.GninaError("Gnina wrote no poses.")
        return [_gnina_pose(mol, 1, 0.5)]

    monkeypatch.setattr(gnina, "dock_one", fake)
    mols = [_mol("CCO"), Chem.AddHs(Chem.MolFromSmiles("O"))]
    results = run.dock_many(RECEPTOR, mols, BOX, gnina.Options(), program=GNINA)
    assert results[0].poses and not results[0].error
    assert results[1].error == "Gnina wrote no poses."


def test_gnina_runs_one_ligand_at_a_time(monkeypatch) -> None:
    """One GPU is one device, and gnina offers no way to share it: however many hardware
    threads this machine has, a gnina run never has two ligands in flight."""
    import threading

    busy, most = [0], [0]
    lock = threading.Lock()

    def fake(receptor, mol, box, options=None, cancel=None, program=None, files=None):
        with lock:
            busy[0] += 1
            most[0] = max(most[0], busy[0])
        time.sleep(0.02)
        with lock:
            busy[0] -= 1
        return [_gnina_pose(mol, 1, 0.5)]

    monkeypatch.setattr(gnina, "dock_one", fake)
    run.dock_many(RECEPTOR, [_mol("CCO") for _ in range(4)], BOX, gnina.Options(), program=GNINA)
    assert most[0] == 1
    assert run.engine_workers(gnina.Options()) == 1
    assert run.engine_workers(gnina.Options(gpu=False)) == 1  # the CPU path is unmeasured too
    assert run.engine_workers(vina.Options()) == child_workers()
    assert run.engine_workers(gnina.Options(), 4) == 4  # a caller may still say


def test_rescoring_through_gnina_keeps_the_networks_numbers(monkeypatch) -> None:
    """Gnina's ``--score_only`` gives back a whole pose, where Vina's gives an energy alone."""

    def fake(receptor, mol, box=None, options=None, cancel=None, program=None, files=None):
        return _gnina_pose(mol, 1, 0.87)

    monkeypatch.setattr(gnina, "score_only", fake)
    monkeypatch.setattr(run, "score_only", _no_vina)
    results = run.rescore_many(RECEPTOR, [_mol("CCO")], options=gnina.Options(), program=GNINA)
    assert len(results) == 1 and len(results[0].poses) == 1
    assert results[0].best.cnn_score == 0.87 and results[0].best.affinity == -7.0


def test_gnina_without_a_configured_program_is_an_error_a_ligand() -> None:
    """Nothing can be docked without a gnina to dock it: the ligand carries why, rather than
    the run dying on the first of them."""
    (result,) = run.dock_many(RECEPTOR, [_mol("CCO")], BOX, gnina.Options())
    assert "gnina" in result.error


def _no_vina(*args, **kwargs):
    raise AssertionError("the bundled Vina was run for a gnina run")


@pytest.mark.parametrize(
    ("order", "expected"),
    [
        (gnina.BY_CNN_SCORE, [0.900, 0.655, 0.489]),
        (gnina.BY_CNN_AFFINITY, [0.900, 0.655, 0.489]),
        (gnina.BY_ENERGY, [0.489, 0.655, 0.900]),  # the Vina energy, which disagrees
    ],
)
def test_poses_are_sorted_the_way_their_engine_ranks_them(order, expected) -> None:
    """Gnina's network reorders the poses, so anything sorting them afresh sorts them by what
    gnina was asked to sort by. The three here are the real disagreement ``docs/dock/
    g0-review.md`` measured: the better energy carries the worse network score."""
    mol = _mol("CCO")
    poses = [
        Pose(mol, 1, -8.37, cnn_score=0.655, cnn_affinity=6.55),
        Pose(mol, 2, -9.30, cnn_score=0.489, cnn_affinity=4.89),
        Pose(mol, 3, -7.00, cnn_score=0.900, cnn_affinity=9.00),
    ]
    settings = gnina.Options(pose_sort_order=order)
    assert [p.cnn_score for p in run.best_first(poses, settings)] == expected
    # Vina's own order is the energy, lowest first, and is what a run with no options gets
    by_energy = [-9.30, -8.37, -7.00]
    assert [p.affinity for p in run.best_first(poses, vina.Options())] == by_energy
    assert [p.affinity for p in run.best_first(poses)] == by_energy


def test_a_pose_missing_the_number_it_is_sorted_on_goes_last() -> None:
    """A rescore that gave no CNN score (``--cnn_scoring none``) still has to rank."""
    mol = _mol("CCO")
    poses = [Pose(mol, 1, -1.0), Pose(mol, 2, -2.0, cnn_score=0.3)]
    assert [p.cnn_score for p in run.best_first(poses, gnina.Options())] == [0.3, None]
