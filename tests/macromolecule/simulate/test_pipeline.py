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

"""The run chain (:mod:`chemsuite.macromolecule.simulate.pipeline`) against a stand-in worker:
what it asks for, in what order, what it writes and what a stop leaves. ``-m openmm`` runs it
for real."""

from __future__ import annotations

import json
import os
import struct
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from chemsuite.core.jobs import Cancelled
from chemsuite.macromolecule.simulate import pipeline
from chemsuite.macromolecule.simulate.dynamics import (
    EQUILIBRATE,
    HEAT,
    PRODUCE,
    MdResult,
    MdSpec,
    Phase,
)
from chemsuite.macromolecule.simulate.pipeline import RUN, SOLVATE, START, SYSTEM, MdRun, read_run
from chemsuite.macromolecule.simulate.runner import _trajectory_of
from chemsuite.macromolecule.simulate.solvate import Solvated, SolvationSpec
from chemsuite.macromolecule.simulate.spec import Residue, SpecError
from chemsuite.macromolecule.simulate.trajectory import ADDED, frames, write_dcd

from .test_runner import _system

PROTOCOL = MdSpec(heat_ps=10, equilibrate_ps=20, produce_ps=30, frame_ps=10, report_ps=10)


class _Worker:
    """Solvates by adding one water, and runs by reporting each step and writing frames."""

    def __init__(self, stop_in: str = "") -> None:
        self.stop_in = stop_in
        self.asked: list[str] = []

    def solvate(self, system, forcefield, xyz, solvation, cancel=None, vectors=None):
        self.asked.append(f"solvate {forcefield.water} {solvation.padding:g}")
        self.vectors, self.placed = vectors, np.array(xyz)
        if self.stop_in == SOLVATE:
            raise Cancelled(None)
        bigger = replace(
            system,
            uid=system.uid + (ADDED,) * 3,
            element=system.element + (8, 1, 1),
            name=system.name + ("O", "H1", "H2"),
            formal=system.formal + (0, 0, 0),
            residues=system.residues
            + (Residue("HOH", "W", 1, "", "water", "W/HOH 1", system.n_atoms, 3),),
        )
        return bigger, np.vstack([xyz, np.zeros((3, 3))]), Solvated(waters=1, box=(30, 30, 30))

    def md(
        self,
        system,
        forcefield,
        xyz,
        protocol,
        trajectory,
        *,
        platform="",
        complex_atoms=0,
        metal_contacts=(),
        restraints=(),
        device=-1,
        checkpoint=None,
        resume=None,
        progress=None,
        cancel=None,
    ):
        self.asked.append(f"md {system.n_atoms} atoms, complex {complex_atoms}")
        self.device, self.resumed = device, resume
        made = _trajectory_of(system, trajectory, protocol, complex_atoms)
        if resume is not None:  # two frames more, after those the checkpoint counted
            return self._resumed(made, trajectory, protocol, checkpoint, resume, progress)
        for step, ps in ((HEAT, 10), (EQUILIBRATE, 20), (PRODUCE, 10)):
            progress(step, ps, -1000.0, 300.0)
        write_dcd(trajectory, np.zeros((1, made.n_atoms, 3)), box=np.full((1, 6), 30.0))
        if checkpoint is not None:
            _checkpoint(checkpoint, 1, 100)
        result = MdResult(
            replace(made, n_frames=1),
            (Phase(PRODUCE, 10.0, 1.0),),
            platform="CPU",
            stopped=self.stop_in == PRODUCE,
        )
        if self.stop_in == PRODUCE:
            raise Cancelled(result)
        progress(PRODUCE, 30, -1000.0, 300.0)
        return replace(result, trajectory=replace(result.trajectory, n_frames=3))

    def _resumed(self, made, trajectory, protocol, checkpoint, resume, progress):
        had = frames(trajectory).xyz
        assert len(had) == resume.frames  # cut back to the checkpoint before the worker runs
        more = np.full((2, made.n_atoms, 3), 1.0 + len(had))
        write_dcd(trajectory, np.concatenate([had, more]), box=np.full((len(had) + 2, 6), 30.0))
        _checkpoint(checkpoint, len(had) + 2, resume.step + 200)
        progress(PRODUCE, 10.0 * (len(had) + 2), -1000.0, 300.0)
        return MdResult(replace(made, n_frames=len(had) + 2), (Phase(PRODUCE, 20.0, 1.0),),
                        platform="CUDA", device="GPU 1")  # fmt: skip


def _checkpoint(checkpoint, frames_written: int, step: int) -> None:
    checkpoint.state.write_text("<State/>", encoding="utf-8")
    checkpoint.info.write_text(json.dumps({"frames": frames_written, "step": step,
                                           "time_ps": step * 0.1}), encoding="utf-8")  # fmt: skip


@pytest.fixture
def minimized(monkeypatch):
    """The minimization stood in for: the system back with its positions."""
    system = _system()
    asked: list[dict] = []

    def minimise(worker, s, spec, forcefield, protocol, **options):
        asked.append(options)
        return SimpleNamespace(system=spec, result=SimpleNamespace(xyz=np.ones((spec.n_atoms, 3))))

    monkeypatch.setattr(pipeline, "minimise", minimise)
    return system, asked


def test_the_chain_runs_in_order_and_writes_its_files(tmp_path, minimized) -> None:
    system, asked = minimized
    worker = _Worker()
    said: list[tuple] = []
    run = pipeline.run_complex(worker, None, system, PROTOCOL, tmp_path / "run",
                               built=(4,), protein="1ATP", solvation=SolvationSpec(padding=12),
                               progress=lambda *a: said.append(a))  # fmt: skip
    assert asked[0]["built"] == (4,)
    assert worker.vectors is not None  # sized by chemsuite: padding to the face, as Build System
    assert worker.asked == ["solvate tip3p 12", "md 8 atoms, complex 5"]
    # each step's own time is put on the whole run's: heat, then equilibration, then production
    assert [(step, done) for step, done, *_ in said] == [
        ("minimize", 0.0), (SOLVATE, 0.0), (HEAT, 10.0), (EQUILIBRATE, 30.0), (PRODUCE, 40.0),
        (PRODUCE, 60.0)]  # fmt: skip
    assert {total for _s, _d, total, *_ in said} == {60.0}
    assert run.added.waters == 1 and run.complex_atoms == 5 and not run.stopped
    assert run.result.trajectory.protein == "1ATP"
    folder = tmp_path / "run"
    assert json.loads((folder / SYSTEM).read_text())["atoms"]["uid"][-1] == ADDED
    assert np.load(folder / START).shape == (8, 3)
    assert read_run(folder) == run
    assert frames(run.trajectory).xyz.shape == (1, 8, 3)  # the whole box, by default


def test_the_runs_own_force_fields_minimize_solvate_and_run_it(tmp_path, minimized) -> None:
    from chemsuite.macromolecule.simulate.dynamics import C1264, MODEL
    from chemsuite.macromolecule.simulate.spec import (
        EXPLICIT,
        FF19SB,
        GBN2,
        SPCE,
        ForceFieldSpec,
        SpecError,
    )

    system, _asked = minimized
    seen: list = []
    real = pipeline.minimise

    def minimise(worker, s, spec, forcefield, protocol, **options):
        seen.append(forcefield)
        return real(worker, s, spec, forcefield, protocol, **options)

    pipeline.minimise = minimise
    try:
        worker = _Worker()
        chosen = ForceFieldSpec(protein=FF19SB, water=SPCE)
        pipeline.run_complex(worker, None, system, PROTOCOL, tmp_path, forcefield=chosen)
    finally:
        pipeline.minimise = real
    assert seen == [ForceFieldSpec(protein=FF19SB, water=SPCE, solvent=GBN2)]
    assert worker.asked[0] == "solvate spce 10"
    saved = json.loads((tmp_path / pipeline.REQUEST).read_text())["forcefield"]
    assert saved["protein"] == FF19SB and saved["water"] == SPCE and saved["solvent"] == EXPLICIT
    # the 12-6-4 ion is fitted to TIP3P: a run of it in SPC/E is refused before anything starts
    modeled = replace(PROTOCOL, metals=MODEL, metal_model=C1264)
    with pytest.raises(SpecError, match="TIP3P"):
        pipeline.run_complex(_Worker(), None, system, modeled, tmp_path / "x", forcefield=chosen)


def test_a_built_system_is_kept_and_runs_from_a_folder_of_its_own(tmp_path, minimized) -> None:
    from chemsuite.macromolecule.simulate.spec import SPCE, ForceFieldSpec

    system, _asked = minimized
    worker = _Worker()
    told: list[str] = []
    box = SolvationSpec(padding=12.0, shape="octahedron", positive="K+")
    made = pipeline.build_system(worker, None, system, tmp_path / "system", solvation=box,
                                 forcefield=ForceFieldSpec(water=SPCE),
                                 progress=told.append)  # fmt: skip
    assert told == ["minimize", SOLVATE] and worker.asked == ["solvate spce 12"]
    assert made.complex_atoms == 5 and made.added.waters == 1 and made.minimized
    assert made.forcefield.water == SPCE and made.forcefield.solvent == "explicit"
    assert pipeline.read_built(tmp_path / "system") == made
    # run in a folder of its own: the system's files are copied there, the system's left alone
    run = pipeline.run_built(worker, made, PROTOCOL, tmp_path / "run", protein="1ATP")
    assert worker.asked[-1] == "md 8 atoms, complex 5"
    assert run.solvation == box and run.added == made.added and run.complex_atoms == 5
    for name in (SYSTEM, START, pipeline.BUILD):
        assert (tmp_path / "run" / name).read_bytes() == (tmp_path / "system" / name).read_bytes()
    saved = json.loads((tmp_path / "run" / pipeline.REQUEST).read_text())
    assert saved["forcefield"]["water"] == SPCE and saved["complex_atoms"] == 5
    assert read_run(tmp_path / "run") == run and not (tmp_path / "system" / RUN).exists()
    assert pipeline.resumable(tmp_path / "run") is not None


def test_a_system_is_aligned_to_its_box_and_built_in_the_vectors_chemsuite_sizes(
    tmp_path, monkeypatch
) -> None:
    from chemsuite.macromolecule.simulate import periodic
    from chemsuite.macromolecule.simulate.solvate import RECTANGULAR

    system = _system()
    # a rod of five atoms along a slanted line
    rod = np.outer(np.arange(system.n_atoms, dtype=float) * 4.0, [1.0, 2.0, 2.0]) / 3.0
    rod += np.array([0.3, -0.2, 0.1]) * np.arange(system.n_atoms)[:, None] ** 2
    monkeypatch.setattr(pipeline, "minimise", lambda *a, **k: SimpleNamespace(
        system=system, result=SimpleNamespace(xyz=rod)))  # fmt: skip
    worker = _Worker()
    box = SolvationSpec(padding=10.0, shape=RECTANGULAR, align=True)
    made = pipeline.build_system(worker, None, system, tmp_path, solvation=box)
    placed = worker.placed
    extent = np.ptp(placed, axis=0)
    assert extent[2] == extent.max()  # the rod's long axis on z
    np.testing.assert_allclose(worker.vectors, periodic.box_for(box, placed))
    assert worker.vectors[2, 2] == pytest.approx(extent[2] + 20.0)
    near = periodic.nearest_image_distance(placed, worker.vectors)
    assert made.nearest_image == pytest.approx(near)
    assert pipeline.read_built(tmp_path).nearest_image == made.nearest_image
    # unaligned, the rod goes in as it lies
    worker = _Worker()
    pipeline.build_system(worker, None, system, tmp_path / "plain",
                          solvation=SolvationSpec(shape=RECTANGULAR))  # fmt: skip
    np.testing.assert_allclose(worker.placed, rod)


def test_a_built_system_whose_files_are_gone_or_damaged_reads_as_none(tmp_path, minimized) -> None:
    system, _asked = minimized
    pipeline.build_system(_Worker(), None, system, tmp_path)
    assert pipeline.read_built(tmp_path) is not None
    (tmp_path / pipeline.BUILD).write_text("{}", encoding="utf-8")
    assert pipeline.read_built(tmp_path) is None
    (tmp_path / START).unlink()
    assert pipeline.read_built(tmp_path) is None


def test_a_stop_in_production_keeps_what_was_written(tmp_path, minimized) -> None:
    system, _asked = minimized
    with pytest.raises(Cancelled) as stopped:
        pipeline.run_complex(_Worker(PRODUCE), None, system, PROTOCOL, tmp_path, protein="X")
    run = stopped.value.partial
    assert isinstance(run, MdRun) and run.stopped and run.produced_ps == 10.0
    assert run.result.trajectory.protein == "X"
    assert read_run(tmp_path) == run  # written for the record too


def test_a_stop_before_the_dynamics_has_no_result(tmp_path, minimized) -> None:
    system, _asked = minimized
    with pytest.raises(Cancelled) as stopped:
        pipeline.run_complex(_Worker(SOLVATE), None, system, PROTOCOL, tmp_path)
    run = stopped.value.partial
    assert run.result is None and run.stopped and run.complex_atoms == 5
    assert run.warnings() == ["Stopped before the dynamics began: nothing was written"]
    assert not (tmp_path / RUN).with_name("trajectory.dcd").exists()


def test_a_run_keeps_what_a_resume_needs_and_its_checkpoint(tmp_path, minimized) -> None:
    system, _asked = minimized
    worker = _Worker()
    pipeline.run_complex(worker, None, system, PROTOCOL, tmp_path, device=1)
    assert worker.device == 1
    saved = json.loads((tmp_path / pipeline.REQUEST).read_text())
    assert saved["complex_atoms"] == 5 and saved["protocol"]["produce_ps"] == 30
    assert pipeline.resumable(tmp_path) == pipeline.Checkpoint(1, 100, 10.0)
    (tmp_path / pipeline.STATE).unlink()  # a file gone: nothing to go on from
    assert pipeline.resumable(tmp_path) is None


def test_a_stopped_run_resumes_from_its_checkpoint(tmp_path, minimized) -> None:
    system, _asked = minimized
    with pytest.raises(Cancelled):
        pipeline.run_complex(_Worker(PRODUCE), None, system, PROTOCOL, tmp_path, protein="X")
    # a frame written after the last checkpoint, and half of another: both are cut off
    with open(tmp_path / "trajectory.dcd", "ab") as f:
        f.write(b"\0" * 200)
    worker = _Worker()
    said: list[tuple] = []
    run = pipeline.resume_run(worker, tmp_path, device=0, progress=lambda *a: said.append(a))
    assert worker.resumed == pipeline.Resumed(1, 100) and worker.device == 0
    assert run.result.trajectory.n_frames == 3 and run.result.trajectory.protein == "X"
    assert [p.ps for p in run.result.phases] == [10.0, 20.0]  # the first stretch, then this one
    assert run.result.device == "GPU 1" and not run.stopped
    assert said[-1][:3] == (PRODUCE, 60.0, 60.0)  # counted on the whole run
    assert read_run(tmp_path) == run
    assert pipeline.resumable(tmp_path) == pipeline.Checkpoint(3, 300, 30.0)
    # the production asked for is reached: only an extension goes on
    with pytest.raises(SpecError, match="extend"):
        pipeline.resume_run(_Worker(), tmp_path)
    longer = pipeline.resume_run(_Worker(), tmp_path, produce_ps=60.0)
    assert longer.protocol.produce_ps == 60.0 and longer.result.trajectory.n_frames == 5
    assert len(longer.result.phases) == 3


def test_a_run_whose_record_was_never_written_resumes_from_its_request(tmp_path, minimized) -> None:
    system, _asked = minimized
    with pytest.raises(Cancelled):
        pipeline.run_complex(_Worker(PRODUCE), None, system, PROTOCOL, tmp_path)
    (tmp_path / RUN).unlink()  # killed: run.json never written
    run = pipeline.resume_run(_Worker(), tmp_path, protein="1CRN")
    assert run.added.waters == 1 and run.complex_atoms == 5  # the box, from request.json
    assert [p.ps for p in run.result.phases] == [20.0] and run.result.trajectory.protein == "1CRN"


def test_a_run_that_is_not_one_reads_as_none(tmp_path) -> None:
    assert read_run(tmp_path) is None
    (tmp_path / RUN).write_text("[1, 2]", encoding="utf-8")
    assert read_run(tmp_path) is None
    assert MdRun.from_json({"folder": "x", "protocol": {"produce_ps": -1}}) is None


PYTHON = os.environ.get("CHEMSUITE_OPENMM_PYTHON", "")


@pytest.mark.openmm
@pytest.mark.skipif(not PYTHON, reason="CHEMSUITE_OPENMM_PYTHON names no OpenMM interpreter")
def test_a_real_run_of_crambin_writes_frames_of_the_whole_box(crambin, tmp_path) -> None:
    from chemsuite.macromolecule.simulate import build
    from chemsuite.macromolecule.simulate.config import Interpreter
    from chemsuite.macromolecule.simulate.runner import Simulator

    short = MdSpec(heat_ps=2, equilibrate_ps=4, produce_ps=4, frame_ps=2, report_ps=2)
    system = build.system_spec(crambin.structure, crambin.states)
    said: list[str] = []
    worker = Simulator(Interpreter(PYTHON))
    try:
        run = pipeline.run_complex(worker, crambin.structure, system, short, tmp_path,
                                   built=crambin.built, protein="1CRN",
                                   progress=lambda step, *_: said.append(step))  # fmt: skip
    finally:
        worker.close()
    assert said[:2] == ["minimize", SOLVATE] and said[-1] == PRODUCE
    got = frames(run.trajectory)
    assert got.xyz.shape == (2, run.result.solvated_atoms, 3) and run.added.waters > 0
    assert read_run(tmp_path) == run and run.result.trajectory.protein == "1CRN"
    assert np.load(tmp_path / START).shape == (run.result.solvated_atoms, 3)


@pytest.mark.openmm
@pytest.mark.skipif(not PYTHON, reason="CHEMSUITE_OPENMM_PYTHON names no OpenMM interpreter")
def test_a_real_run_keeps_the_chemists_restraints_through_production(crambin, tmp_path) -> None:
    """A distance across crambin held where it starts and a residue frozen (MD_PLAN D3): the
    frames keep both, production included, within a few hundredths of the thermal spread."""
    from chemsuite.macromolecule.simulate import build
    from chemsuite.macromolecule.simulate.config import Interpreter
    from chemsuite.macromolecule.simulate.restraints import DISTANCE, FREEZE, RestraintSpec
    from chemsuite.macromolecule.simulate.runner import Simulator

    s = crambin.structure
    ca = np.flatnonzero(s.name == "CA")
    ends = (int(s.uid[ca[0]]), int(s.uid[ca[39]]))
    at = s.xyz(0)[[ca[0], ca[39]]]
    target = float(np.linalg.norm(at[0] - at[1]))
    still = np.flatnonzero((s.residue_of == s.residue_of[ca[20]]) & (s.element != 1))
    held = [RestraintSpec(DISTANCE, ends, 100.0, target=target),
            RestraintSpec(FREEZE, tuple(int(u) for u in s.uid[still]), 100.0)]  # fmt: skip
    short = MdSpec(heat_ps=2, equilibrate_ps=4, produce_ps=10, frame_ps=2, report_ps=2)
    system = build.system_spec(s, crambin.states)
    worker = Simulator(Interpreter(PYTHON))
    try:
        run = pipeline.run_complex(worker, s, system, short, tmp_path, built=crambin.built,
                                   protein="1CRN", restraints=held)  # fmt: skip
    finally:
        worker.close()
    uids = json.loads((tmp_path / SYSTEM).read_text(encoding="utf-8"))["atoms"]["uid"]
    index = [uids.index(u) for u in ends]
    xyz = frames(run.trajectory).xyz
    apart = np.linalg.norm(xyz[:, index[0]] - xyz[:, index[1]], axis=1)
    assert len(apart) == 5 and np.abs(apart - target).max() < 0.4
    frozen = [uids.index(int(u)) for u in s.uid[still]]
    start = np.load(tmp_path / START)[frozen]
    assert np.linalg.norm(xyz[:, frozen] - start, axis=2).max() < 0.4


@pytest.mark.openmm
@pytest.mark.skipif(not PYTHON, reason="CHEMSUITE_OPENMM_PYTHON names no OpenMM interpreter")
def test_a_real_run_stopped_resumes_and_extends_without_a_jump(crambin, tmp_path) -> None:
    """A run of 5 frames stopped after about two goes on from its checkpoint to 5 and is then
    extended to 7 (MD_PLAN D5); the frame after the join is as near the one before as any two
    frames 2 ps apart, so the state came back whole."""
    from chemsuite.core.jobs import CancelToken
    from chemsuite.macromolecule.simulate import build
    from chemsuite.macromolecule.simulate.config import Interpreter
    from chemsuite.macromolecule.simulate.runner import Simulator

    short = MdSpec(heat_ps=2, equilibrate_ps=4, produce_ps=10, frame_ps=2, report_ps=2)
    system = build.system_spec(crambin.structure, crambin.states)
    token = CancelToken()

    def progress(step, done_ps, *_rest) -> None:
        if step == PRODUCE and done_ps >= short.heat_ps + short.equilibrate_ps + 4:
            token.cancel()

    worker = Simulator(Interpreter(PYTHON))
    try:
        hello = worker.hello()
        for platform in hello.platforms:
            if platform.works and platform.name in ("CUDA", "OpenCL"):
                assert platform.devices  # a GPU platform that works has a device 0 at least
        with pytest.raises(Cancelled):
            pipeline.run_complex(worker, crambin.structure, system, short, tmp_path,
                                 built=crambin.built, protein="1CRN", progress=progress,
                                 cancel=token)  # fmt: skip
        at = pipeline.resumable(tmp_path)
        assert at is not None and 1 <= at.frames < 5
        run = pipeline.resume_run(worker, tmp_path)
        assert run.result.trajectory.n_frames == 5 and not run.stopped
        assert [p.step for p in run.result.phases].count(PRODUCE) == 2
        xyz = frames(run.trajectory).xyz
        complex_atoms = json.loads((tmp_path / pipeline.REQUEST).read_text())["complex_atoms"]
        element = np.array(json.loads((tmp_path / SYSTEM).read_text())["atoms"]["element"])
        heavy = np.flatnonzero(element[:complex_atoms] > 1)  # the protein: water diffuses
        steps = np.linalg.norm(np.diff(xyz[:, heavy], axis=0), axis=2)
        rmsd = np.sqrt((steps**2).mean(axis=1))  # between each frame and the next
        assert rmsd[at.frames - 1] < 1.0 and rmsd[at.frames - 1] < 3 * np.median(rmsd)
        longer = pipeline.resume_run(worker, tmp_path, produce_ps=14.0)
        assert longer.result.trajectory.n_frames == 7
        # the header's count and last step: each frame still on a whole frame's step
        count, first, interval, last = struct.unpack("<4i", (tmp_path / "trajectory.dcd")
                                                     .read_bytes()[8:24])  # fmt: skip
        assert count == 7 and last == first + (count - 1) * interval  # OpenMM: the last frame's
    finally:
        worker.close()
