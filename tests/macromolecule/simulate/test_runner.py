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

"""Where OpenMM runs, and what the app makes of the worker's replies, without OpenMM: the
replies come from a stand-in worker (the real one is tested in ``test_worker.py``)."""

from __future__ import annotations

import sys
from dataclasses import replace

import numpy as np
import pytest

from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.core.settings import Settings
from chemsuite.macromolecule.simulate import config, runner, worker
from chemsuite.macromolecule.simulate.build import BuildError
from chemsuite.macromolecule.simulate.config import Interpreter
from chemsuite.macromolecule.simulate.dynamics import MdResult, MdSpec, MetalSite
from chemsuite.macromolecule.simulate.runner import SimulateError, Simulator
from chemsuite.macromolecule.simulate.solvate import SolvationSpec
from chemsuite.macromolecule.simulate.spec import ForceFieldSpec, Molecule, Residue, SystemSpec
from chemsuite.macromolecule.simulate.trajectory import ADDED

#: answers as the OpenMM worker does, with made-up values
#: a rhombic dodecahedron, d = 40 Å, as OpenMM reduces it
DODECAHEDRON = [[40.0, 0.0, 0.0], [0.0, 40.0, 0.0], [20.0, 20.0, 28.284271247461902]]

FAKE = r"""
import json, sys, threading, time
DODECAHEDRON = [[40.0, 0.0, 0.0], [0.0, 40.0, 0.0], [20.0, 20.0, 28.284271247461902]]
stop = threading.Event()
work = []

def send(payload):
    sys.stdout.write(json.dumps(payload) + "\n")
    sys.stdout.flush()

def read():
    first = True
    for line in sys.stdin:
        if first:  # the preamble: the real worker execs the script it carries
            first = False
            continue
        request = json.loads(line)
        if request["op"] == "stop":
            stop.set()
        else:
            work.append(request)
    work.append(None)

threading.Thread(target=read, daemon=True).start()
send({"id": 0, "ok": True, "ready": True})
while True:
    while not work:
        time.sleep(0.01)
    request = work.pop(0)
    if request is None or request["op"] == "quit":
        sys.exit(0)
    ident, op = request["id"], request["op"]
    stop.clear()
    if op == "hello":
        send({"id": ident, "ok": True, "python": "3.12.16", "versions": {"openmm": "8.4",
              "openmmforcefields": "0.15.1", "openff-toolkit": "0.19.0", "openff-nagl": "0.6.1",
              "openff-nagl-models": "", "rdkit": "2026.09.2", "numpy": "2"},
              "platforms": [["Reference", True, ""], ["CUDA", False, "No compatible CUDA device"]]})
    elif op == "charges":
        model = "openff-gnn-am1bcc-1.0.0"
        found = [{"residue": m["residue"], "charges": [-0.5, 0.5], "model": model}
                 for m in request["system"]["molecules"] if not m["charges"]]
        send({"id": ident, "ok": True, "charges": found})
    elif op == "build":
        send({"id": ident, "ok": False, "error": "Problems: ...",
              "problems": [{"label": "A/TYR 29", "text": "ff14SB has no TYM template"}]})
    elif op == "minimise":
        n = len(request["positions"]) // 3
        stages = []
        for stage in request["protocol"]["stages"]:
            for i in range(0, 100, 25):
                send({"id": ident, "event": {"stage": stage["name"], "iteration": i, "energy": -i}})
                time.sleep(0.02)
                if stop.is_set():
                    break
            stages.append({"name": stage["name"], "energy_before": 0.0, "energy_after": -1.0,
                           "iterations": 100, "seconds": 0.1})
            if stop.is_set():
                break
        send({"id": ident, "ok": True, "positions": [p + 0.1 for p in request["positions"]],
              "stages": stages, "energy_before": 0.0, "energy_after": -3.0, "max_force": 9.0,
              "max_force_atom": n - 1, "platform": request["platform"] or "Reference",
              "stopped": stop.is_set()})
    elif op == "solvate":
        # two waters added after the system's own atoms, which keep their order and come first
        system = dict(request["system"])
        rows = dict(system["residues"])
        atoms = dict(system["atoms"])
        n = len(atoms["uid"])
        for water in range(2):
            atoms["uid"] = atoms["uid"] + [-1, -1, -1]
            atoms["element"] = atoms["element"] + [8, 1, 1]
            atoms["name"] = atoms["name"] + ["O", "H1", "H2"]
            atoms["formal"] = atoms["formal"] + [0, 0, 0]
            for column, value in (("name", "HOH"), ("chain", "W"), ("seq", water + 1),
                                  ("icode", ""), ("kind", "water"),
                                  ("label", "W/HOH %d" % (water + 1)),
                                  ("first", n + 3 * water), ("count", 3)):
                rows[column] = rows[column] + [value]
        system["atoms"], system["residues"], system["box"] = atoms, rows, DODECAHEDRON
        send({"id": ident, "ok": True, "system": system,
              "positions": request["positions"] + [1.0] * 18,
              "added": {"waters": 2, "positive": 0, "negative": 0, "box": [40.0, 40.0, 40.0]},
              "atoms": n + 6})
    elif op == "md":
        protocol = request["protocol"]
        phases = []
        for step, ps in (("minimize", 0.0), ("heat", protocol["heat_ps"]),
                         ("equilibrate", protocol["equilibrate_ps"]),
                         ("produce", protocol["produce_ps"])):
            if step != "minimize" and not ps:
                continue
            send({"id": ident, "event": {"stage": step, "step": 10, "time_ps": ps,
                                         "energy": -5.0, "temperature": 300.0}})
            time.sleep(0.02)
            phases.append({"step": step, "ps": ps, "seconds": 0.1, "energy": -5.0,
                           "temperature": 300.0, "drift": 0.0, "volume": 64.0,
                           "max_force": 2500.0})
            if stop.is_set():
                break
        send({"id": ident, "ok": True, "phases": phases, "frames": 0,
              "platform": request["platform"] or "Reference", "stopped": stop.is_set(),
              "solvated_atoms": len(request["positions"]) // 3,
              "metals": [{"label": "A/ZN %d" % i, "contacts": 1, "molecules": []}
                         for i, _j in request["metal_contacts"]],
              "versions": [["openmm", "8.4.0"]]})
    else:
        send({"id": ident, "ok": False, "error": "unknown " + op})
"""


@pytest.fixture
def fake():
    found = Simulator(Interpreter(sys.executable))
    found.command = [sys.executable, "-I", "-c", FAKE]
    found.env = None
    yield found
    found.close()


def _system() -> SystemSpec:
    """Water and a two-atom 'molecule': enough for the runner, which reads no chemistry."""
    residues = (Residue("HOH", "A", 1, "", "water", "A/HOH 1", 0, 3),
                Residue("LIG", "A", 2, "", "molecule", "A/LIG 2", 3, 2))  # fmt: skip
    return SystemSpec((1, 2, 3, 4, 5), (8, 1, 1, 6, 8), ("O", "H1", "H2", "C1", "O1"),
                      (0, 0, 0, 0, 0), residues, ((0, 1, 1), (0, 2, 1), (3, 4, 2)),
                      molecules=(Molecule(1, "molblock"),))  # fmt: skip


def test_the_native_interpreter_wins_and_none_is_looked_up_on_path(tmp_path) -> None:
    python = tmp_path / "python.exe"
    python.write_text("", encoding="utf-8")
    assert config.interpreter(Settings()) is None
    assert "not set up" in config.ready_problem(Settings())
    both = Settings(tool_paths={config.PYTHON_TOOL: str(python), config.WSL_TOOL: "/usr/bin/py"})
    assert config.interpreter(both) == Interpreter(str(python))
    assert config.ready_problem(both) == ""
    own = Settings(tool_paths={config.PYTHON_TOOL: sys.executable})
    assert "running chemsuite" in config.ready_problem(own)


@pytest.mark.skipif(sys.platform != "win32", reason="WSL is a Windows path")
def test_on_windows_a_wsl_interpreter_is_used_when_no_native_one_is_set() -> None:
    wsl = Settings(tool_paths={config.WSL_TOOL: "/home/me/miniconda3/envs/sim/bin/python"})
    found = config.interpreter(wsl)
    assert found == Interpreter("/home/me/miniconda3/envs/sim/bin/python", wsl=True)
    assert worker.command(found.python, found.wsl)[:3] == ["wsl.exe", "-e", found.python]
    assert Simulator(found).env is None  # WSL has its own environment
    browsed = r"\\wsl.localhost\Ubuntu\home\me\miniconda3\envs\sim\bin\python"
    assert config.wsl_python(Settings(tool_paths={config.WSL_TOOL: browsed})) == (
        "/home/me/miniconda3/envs/sim/bin/python"
    )
    assert config.linux_path(r"\\wsl$\Ubuntu\opt\py") == "/opt/py"


def test_the_wsl_set_in_preferences_runs_a_wsl_interpreter(monkeypatch) -> None:
    monkeypatch.setattr(config.sys, "platform", "win32")
    chosen = Settings(tool_paths={config.WSL_TOOL: "/opt/py", config.WSL_EXE_TOOL: "D:/wsl.exe"})
    found = config.interpreter(chosen)
    assert found == Interpreter("/opt/py", wsl=True, launcher="D:/wsl.exe")
    argv = worker.command(found.python, found.wsl, found.launcher)
    assert argv[:3] == ["D:/wsl.exe", "-e", "/opt/py"]
    plain = config.interpreter(Settings(tool_paths={config.WSL_TOOL: "/opt/py"}))
    assert plain is not None and plain.launcher == "wsl.exe"


def test_the_worker_script_is_python_this_interpreter_reads() -> None:
    # the whole assembled script, both halves and the call that starts the loop
    compile(worker.source(), "<openmm worker>", "exec")
    source = worker.source()
    # both halves are there: the ops the MD half adds are reachable from the dispatch table
    assert source.rstrip().endswith("main()")
    assert 'OPS["solvate"]' in source and 'OPS["md"]' in source
    assert worker.command("python")[:3] == ["python", "-I", "-c"]


def test_the_script_travels_on_stdin_so_the_command_line_stays_short() -> None:
    """Windows caps a whole command line at 32,767 characters (``WinError 206`` beyond), and
    the script is far longer than that, so ``-c`` carries only a bootstrap that reads the real
    script from its first stdin line."""
    import subprocess

    line = subprocess.list2cmdline(worker.command(sys.executable, wsl=True))
    assert len(line) < 24_000, len(line)
    assert len(worker.source()) > 24_000, "a script this short could travel in -c again"
    assert worker.BOOTSTRAP in worker.command(sys.executable)


def test_the_first_line_sent_to_the_worker_is_the_script_itself() -> None:
    import base64

    line = worker.preamble()
    assert "\n" not in line and "\r" not in line  # one line, before any request
    assert base64.b64decode(line).decode("utf-8") == worker.source()
    assert Simulator(Interpreter(sys.executable)).preamble == line


def test_the_bootstrap_runs_the_script_it_is_handed() -> None:
    """The bootstrap and the preamble together, in a real interpreter: a script that needs no
    OpenMM, handed over exactly as the worker's is."""
    import base64
    import subprocess

    script = "import sys\nsys.stdout.write('ran: ' + sys.stdin.readline())\n"
    handed = base64.b64encode(script.encode("utf-8")).decode("ascii")
    done = subprocess.run([sys.executable, "-I", "-c", worker.BOOTSTRAP],
                          input=handed + "\nhello\n", capture_output=True, text=True,
                          timeout=60)  # fmt: skip
    assert done.stdout == "ran: hello\n", (done.stdout, done.stderr)


def test_hello_reports_what_is_missing_and_which_platforms_work(fake) -> None:
    found = fake.hello()
    assert found.missing == ["openff-nagl-models"]
    assert [(p.name, p.works) for p in found.platforms] == [("Reference", True), ("CUDA", False)]


def test_charges_are_written_into_the_spec(fake) -> None:
    system = _system()
    charged = fake.charges(system, ForceFieldSpec())
    assert charged.molecules[0].charges == (-0.5, 0.5) and charged.charged
    assert fake.charges(charged, ForceFieldSpec()) is charged  # nothing left to ask for


def test_what_the_force_field_cannot_cover_comes_back_as_problems(fake) -> None:
    with pytest.raises(BuildError) as raised:
        fake.build(_system(), ForceFieldSpec())
    assert [str(p) for p in raised.value.problems] == ["A/TYR 29: ff14SB has no TYM template"]
    with pytest.raises(SimulateError, match="unknown"):
        fake._ok(fake.request("nonsense", timeout=10))


def test_a_minimisation_reports_its_stages_and_comes_back_in_angstroms(fake) -> None:
    xyz = np.arange(15, dtype=float).reshape(5, 3)
    seen = []
    done = fake.minimise(_system(), ForceFieldSpec(), xyz, progress=lambda *e: seen.append(e))
    assert np.allclose(done.xyz, xyz + 0.1) and not done.stopped
    assert [s.name for s in done.stages] == ["Hydrogens", "Side chains and waters", "Complex"]
    assert seen[0] == ("Hydrogens", 0, 0.0) and len(seen) == 12
    assert done.max_force_atom == 4 and done.platform == "Reference"


def test_a_cancelled_minimisation_brings_back_what_it_did(fake) -> None:
    cancel = CancelToken()
    xyz = np.zeros((5, 3))

    def progress(stage: str, iteration: int, energy: float) -> None:
        if iteration == 25:
            cancel.cancel()

    with pytest.raises(Cancelled) as raised:
        fake.minimise(_system(), ForceFieldSpec(), xyz, progress=progress, cancel=cancel)
    partial = raised.value.partial
    assert isinstance(partial, runner.Minimised) and partial.stopped
    assert len(partial.stages) == 1 and fake.alive


def test_workers_are_kept_warm_per_interpreter_and_closed_together() -> None:
    a, b = Interpreter("/a/python"), Interpreter("/b/python", wsl=True)
    try:
        assert runner.worker_for(a) is runner.worker_for(a)
        assert runner.worker_for(b) is not runner.worker_for(a)
    finally:
        runner.close_workers()
    assert runner.worker_for(a) is not None
    runner.close_workers()


def test_the_platforms_a_worker_named_are_remembered_without_starting_one() -> None:
    from chemsuite.macromolecule.simulate import runner

    where = Interpreter(sys.executable)
    runner._SEEN.pop(where, None)
    assert runner.platforms_seen(where) == ()
    worker = Simulator(where)
    worker.command = [sys.executable, "-I", "-c", FAKE]
    worker.env = None
    try:
        worker.hello()
    finally:
        worker.close()
    assert "Reference" in runner.platforms_seen(where)


def test_solvation_comes_back_as_a_system_with_a_box_and_the_old_atoms_first(fake) -> None:
    system = _system()
    xyz = np.arange(system.n_atoms * 3, dtype=float).reshape(-1, 3)
    solvated, positions, added = fake.solvate(system, ForceFieldSpec(), xyz, SolvationSpec())
    assert solvated.n_atoms == system.n_atoms + 6 and len(positions) == solvated.n_atoms
    # the box's vectors whole, off-diagonal parts and all, not its edge lengths
    assert solvated.periodic and solvated.box == tuple(tuple(v) for v in DODECAHEDRON)
    # the system's own atoms keep their order and their uids; what follows was added
    assert solvated.uid[: system.n_atoms] == system.uid
    assert set(solvated.uid[system.n_atoms :]) == {ADDED}
    assert np.allclose(positions[: system.n_atoms], xyz)
    assert (added.waters, added.ions, added.box) == (2, 0, (40.0, 40.0, 40.0))
    assert [r.kind for r in solvated.residues[-2:]] == ["water", "water"]


def test_a_solvation_whose_positions_do_not_match_is_refused(fake, monkeypatch) -> None:
    system = _system()
    short = {"system": system.to_json(), "positions": [0.0, 0.0, 0.0], "added": {}}
    monkeypatch.setattr(fake, "request", lambda *a, **k: {"ok": True, **short})
    with pytest.raises(SimulateError, match="but sent 1 positions"):
        fake.solvate(system, ForceFieldSpec(), np.zeros((5, 3)), SolvationSpec())


def test_a_run_reports_every_phase_and_what_produced_it(fake, tmp_path) -> None:
    system = _system()
    seen: list[tuple[str, float, float, float]] = []
    protocol = MdSpec(heat_ps=2.0, equilibrate_ps=0.0, produce_ps=10.0, frame_ps=5.0,
                      report_ps=1.0)  # fmt: skip
    result = fake.md(system, ForceFieldSpec(), np.zeros((system.n_atoms, 3)), protocol,
                     tmp_path / "run.dcd", platform="CPU",
                     progress=lambda *args: seen.append(args))  # fmt: skip
    assert [p.step for p in result.phases] == ["minimize", "heat", "produce"]
    assert [stage for stage, *_ in seen] == ["minimize", "heat", "produce"]
    assert result.platform == "CPU" and not result.stopped
    assert result.versions == (("openmm", "8.4.0"),) and result.solvated_atoms == system.n_atoms
    assert result.warnings(protocol.temperature) == ["No frame was written"]  # the fake writes none
    # the record describes the file the run was told to write, frames counted from the file
    assert result.trajectory.path == tmp_path / "run.dcd" and result.trajectory.n_frames == 0
    assert result.trajectory.interval_ps == 5.0 and not result.trajectory.stripped
    assert result.trajectory.uid == system.uid
    assert result.metals == ()


def test_a_run_sends_the_metal_contacts_and_reads_back_the_sites_held(fake, tmp_path) -> None:
    system = _system()
    protocol = MdSpec(heat_ps=0.0, equilibrate_ps=0.0, produce_ps=1.0, frame_ps=1.0)
    result = fake.md(system, ForceFieldSpec(), np.zeros((system.n_atoms, 3)), protocol,
                     tmp_path / "run.dcd", metal_contacts=[(4, 2)])  # fmt: skip
    assert result.metals == (MetalSite("A/ZN 4", 1),)


def test_a_run_sends_the_chemists_restraints(fake, tmp_path, monkeypatch) -> None:
    from chemsuite.macromolecule.simulate.restraints import BOND, POSITION, RunRestraint

    sent: list[dict] = []
    ask = Simulator.request

    def request(self, op, body, **kwargs):
        if op == "md":
            sent.append(body)
        return ask(self, op, body, **kwargs)

    monkeypatch.setattr(Simulator, "request", request)
    system = _system()
    protocol = MdSpec(heat_ps=0.0, equilibrate_ps=0.0, produce_ps=1.0, frame_ps=1.0)
    held = [RunRestraint(POSITION, (0, 1), 41.84), RunRestraint(BOND, (2, 4), 418.4, 0.3, 0.02)]
    fake.md(system, ForceFieldSpec(), np.zeros((system.n_atoms, 3)), protocol,
            tmp_path / "run.dcd", restraints=held)  # fmt: skip
    assert sent[0]["user_restraints"] == [
        {"kind": POSITION, "atoms": [0, 1], "k": 41.84},
        {"kind": BOND, "atoms": [2, 4], "k": 418.4, "r0": 0.3, "tolerance": 0.02},
    ]


def test_a_run_sends_its_device_checkpoint_and_resume(fake, tmp_path, monkeypatch) -> None:
    from chemsuite.macromolecule.simulate.runner import Checkpointing, Resumed

    sent: list[dict] = []
    ask = Simulator.request

    def request(self, op, body, **kwargs):
        if op == "md":
            sent.append(body)
        return ask(self, op, body, **kwargs)

    monkeypatch.setattr(Simulator, "request", request)
    system = _system()
    protocol = MdSpec(heat_ps=0.0, equilibrate_ps=0.0, produce_ps=1.0, frame_ps=1.0)
    saves = Checkpointing(tmp_path / "checkpoint.xml", tmp_path / "checkpoint.json")
    fake.md(system, ForceFieldSpec(), np.zeros((system.n_atoms, 3)), protocol,
            tmp_path / "run.dcd", platform="CUDA", device=1, checkpoint=saves,
            resume=Resumed(4, 4000))  # fmt: skip
    body = sent[0]
    assert body["platform"] == "CUDA" and body["device"] == 1
    assert body["checkpoint"] == {"state": str(saves.state), "info": str(saves.info)}
    assert body["resume"] == {"frames": 4, "step": 4000}


def test_the_gpus_each_platform_has_are_read_and_an_older_list_still_reads() -> None:
    from chemsuite.macromolecule.simulate.runner import Hello, _platform_of

    cuda = _platform_of(["CUDA", True, "RTX A", ["RTX A", "RTX B"]])
    assert cuda == runner.Platform("CUDA", True, "RTX A", ("RTX A", "RTX B"))
    assert _platform_of(["CPU", True, ""]).devices == ()  # a worker from before devices
    where = Interpreter("devices-test")
    runner._SEEN[where] = Hello("3.12", {}, (cuda, runner.Platform("OpenCL", False, "no")))
    try:
        assert runner.devices_seen(where) == {"CUDA": ("RTX A", "RTX B")}
    finally:
        runner._SEEN.pop(where, None)


def test_a_stripped_run_keeps_the_atoms_the_system_had_before_solvation(fake, tmp_path) -> None:
    system = _system()
    xyz = np.zeros((system.n_atoms + 6, 3))
    solvated = replace(system, uid=system.uid + (ADDED,) * 6,
                       element=system.element + (8, 1, 1, 8, 1, 1),
                       name=system.name + ("O", "H1", "H2", "O", "H1", "H2"),
                       formal=system.formal + (0,) * 6)  # fmt: skip
    thin = MdSpec(strip=True, produce_ps=10.0, frame_ps=5.0)
    result = fake.md(solvated, ForceFieldSpec(), xyz, thin, tmp_path / "thin.dcd",
                     complex_atoms=system.n_atoms)  # fmt: skip
    kept = result.trajectory
    assert kept.stripped and kept.n_atoms == system.n_atoms and kept.uid == system.uid
    assert list(kept.deposited()) == [True] * system.n_atoms  # no added atom is in the frames
    # without strip the whole box is kept, the added atoms having no uid
    whole = fake.md(solvated, ForceFieldSpec(), xyz, MdSpec(produce_ps=10.0, frame_ps=5.0),
                    tmp_path / "whole.dcd", complex_atoms=system.n_atoms)  # fmt: skip
    assert not whole.trajectory.stripped and whole.trajectory.n_atoms == solvated.n_atoms
    assert list(whole.trajectory.deposited()).count(False) == 6


def test_a_run_stopped_partway_keeps_what_it_had_written(fake, tmp_path) -> None:
    cancel = CancelToken()
    protocol = MdSpec(heat_ps=2.0, equilibrate_ps=2.0, produce_ps=10.0, frame_ps=5.0)

    def progress(stage: str, ps: float, energy: float, temperature: float) -> None:
        if stage == "heat":
            cancel.cancel()

    with pytest.raises(Cancelled) as raised:
        fake.md(_system(), ForceFieldSpec(), np.zeros((5, 3)), protocol, tmp_path / "run.dcd",
                progress=progress, cancel=cancel)  # fmt: skip
    partial = raised.value.partial
    assert isinstance(partial, MdResult) and partial.stopped and fake.alive
    assert [p.step for p in partial.phases] == ["minimize", "heat"]
    assert partial.warnings(300.0)[0].startswith("Stopped")


def test_a_run_the_worker_refuses_names_the_problem(fake, monkeypatch) -> None:
    refusal = {"ok": False, "problems": [{"label": "A/ZN 1", "text": "a metal site needs a model"}]}
    monkeypatch.setattr(fake, "request", lambda *a, **k: refusal)
    with pytest.raises(BuildError) as raised:
        fake.md(_system(), ForceFieldSpec(), np.zeros((5, 3)), MdSpec(), "run.dcd")
    assert raised.value.problems[0].label == "A/ZN 1"


def test_a_worker_in_wsl_is_sent_the_trajectory_as_wsl_sees_it(monkeypatch) -> None:
    sent: list[dict] = []

    def request(self, op, body, **options):
        sent.append(body)
        return {"ok": False, "error": "stopped here"}

    monkeypatch.setattr(Simulator, "request", request)
    system = _system()
    xyz = np.zeros((system.n_atoms, 3))
    for where, wanted in ((Interpreter("/opt/py", wsl=True), "/mnt/c/cache/md/run/x.dcd"),
                          (Interpreter(sys.executable), r"C:\cache\md\run\x.dcd")):  # fmt: skip
        with pytest.raises(SimulateError, match="stopped here"):
            Simulator(where).md(system, ForceFieldSpec(), xyz, MdSpec(), r"C:\cache\md\run\x.dcd")
        assert sent[-1]["trajectory"] == wanted
