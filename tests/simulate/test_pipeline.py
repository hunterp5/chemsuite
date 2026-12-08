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

"""The run chain (:mod:`chemsuite.simulate.pipeline`) against a stand-in worker: what it asks
for, in what order, what it writes and what a stop leaves. ``-m openmm`` runs it for real."""

from __future__ import annotations

import json
import os
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from chemsuite.core.jobs import Cancelled
from chemsuite.simulate import pipeline
from chemsuite.simulate.dynamics import EQUILIBRATE, HEAT, PRODUCE, MdResult, MdSpec, Phase
from chemsuite.simulate.pipeline import RUN, SOLVATE, START, SYSTEM, MdRun, read_run
from chemsuite.simulate.runner import _trajectory_of
from chemsuite.simulate.solvate import Solvated, SolvationSpec
from chemsuite.simulate.trajectory import ADDED, frames, write_dcd

from .test_runner import _system

PROTOCOL = MdSpec(heat_ps=10, equilibrate_ps=20, produce_ps=30, frame_ps=10, report_ps=10)


class _Worker:
    """Solvates by adding one water, and runs by reporting each step and writing frames."""

    def __init__(self, stop_in: str = "") -> None:
        self.stop_in = stop_in
        self.asked: list[str] = []

    def solvate(self, system, forcefield, xyz, solvation, cancel=None):
        self.asked.append(f"solvate {forcefield.water} {solvation.padding:g}")
        if self.stop_in == SOLVATE:
            raise Cancelled(None)
        bigger = replace(
            system,
            uid=system.uid + (ADDED,) * 3,
            element=system.element + (8, 1, 1),
            name=system.name + ("O", "H1", "H2"),
            formal=system.formal + (0, 0, 0),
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
        progress=None,
        cancel=None,
    ):
        self.asked.append(f"md {system.n_atoms} atoms, complex {complex_atoms}")
        for step, ps in ((HEAT, 10), (EQUILIBRATE, 20), (PRODUCE, 10)):
            progress(step, ps, -1000.0, 300.0)
        made = _trajectory_of(system, trajectory, protocol, complex_atoms)
        write_dcd(trajectory, np.zeros((1, made.n_atoms, 3)), box=np.full((1, 6), 30.0))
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


def test_a_run_that_is_not_one_reads_as_none(tmp_path) -> None:
    assert read_run(tmp_path) is None
    (tmp_path / RUN).write_text("[1, 2]", encoding="utf-8")
    assert read_run(tmp_path) is None
    assert MdRun.from_json({"folder": "x", "protocol": {"produce_ps": -1}}) is None


PYTHON = os.environ.get("CHEMSUITE_OPENMM_PYTHON", "")


@pytest.mark.openmm
@pytest.mark.skipif(not PYTHON, reason="CHEMSUITE_OPENMM_PYTHON names no OpenMM interpreter")
def test_a_real_run_of_crambin_writes_frames_of_the_whole_box(crambin, tmp_path) -> None:
    from chemsuite.simulate import build
    from chemsuite.simulate.config import Interpreter
    from chemsuite.simulate.runner import Simulator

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
    from chemsuite.simulate import build
    from chemsuite.simulate.config import Interpreter
    from chemsuite.simulate.restraints import DISTANCE, FREEZE, RestraintSpec
    from chemsuite.simulate.runner import Simulator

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
