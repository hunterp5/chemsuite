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

"""A run's conditions as the chemist sets them, in a real OpenMM environment: every water model
and ion offered, and the nonbonded settings, reach the System the worker builds.

Like ``test_worker.py``, these run only where ``CHEMSUITE_OPENMM_PYTHON`` names an OpenMM
interpreter.
"""

from __future__ import annotations

import json
import subprocess
import textwrap
from itertools import zip_longest

import numpy as np
import pytest

from chemsuite.macromolecule.simulate import build, spec
from chemsuite.macromolecule.simulate.dynamics import MdSpec
from chemsuite.macromolecule.simulate.nonbonded import NonbondedSpec
from chemsuite.macromolecule.simulate.solvate import NEGATIVE, POSITIVE, SolvationSpec
from chemsuite.macromolecule.simulate.spec import EXPLICIT_WATERS, ForceFieldSpec
from chemsuite.macromolecule.simulate.trajectory import frames

from .test_worker import PYTHON, pytestmark, worker  # noqa: F401 - the marks and the fixture

#: every ion offered, paired so that each appears at least once
PAIRS = [(p or POSITIVE[0], n or NEGATIVE[0]) for p, n in zip_longest(POSITIVE, NEGATIVE)]


@pytest.mark.parametrize("water", EXPLICIT_WATERS)
def test_every_water_offered_takes_every_ion_and_runs(worker, crambin, water, tmp_path) -> None:  # noqa: F811
    system = build.system_spec(crambin.structure, crambin.states)
    ff = ForceFieldSpec(protein=spec.FF14SB, water=water, solvent=spec.EXPLICIT)
    charged = worker.charges(system, ff)
    start = build.positions(crambin.structure, charged)
    for positive, negative in PAIRS:
        box = SolvationSpec(padding=6.0, shape="cube", positive=positive, negative=negative,
                            ionic_strength=0.1)  # fmt: skip
        solvated, xyz, added = worker.solvate(charged, ff, start, box)
        assert added.waters > 100 and added.positive and added.negative, (positive, negative)
        assert worker.build(solvated, ff) == solvated.n_atoms
    # the last box runs, under conditions none of which is the default
    protocol = MdSpec(heat_ps=0.04, equilibrate_ps=0.04, produce_ps=0.04, frame_ps=0.02,
                      report_ps=0.02, minimize_iterations=100, seed=5, heat_from=100.0,
                      barostat_every=10, release=((0.5, 1.0, 1.0), (0.5, 0.0, 0.5)),
                      nonbonded=NonbondedSpec(cutoff=9.0))  # fmt: skip
    path = tmp_path / "run.dcd"
    result = worker.md(solvated, ff, xyz, protocol, path, platform="CPU")
    assert [p.step for p in result.phases] == ["minimize", "heat", "equilibrate", "produce"]
    assert result.produced is not None and np.isfinite(result.produced.energy)
    assert len(frames(path)) == 2


def test_the_runs_nonbonded_settings_reach_the_system(crambin, tmp_path) -> None:
    """The cutoff, the Ewald tolerance, the constraints and rigid water a run names are the
    System's; a minimization's build ignores them (no cutoff, nothing constrained)."""
    from chemsuite.macromolecule.simulate import worker as script

    system = build.system_spec(crambin.structure, crambin.states)
    ff = ForceFieldSpec(protein=spec.FF14SB, solvent=spec.VACUUM)
    request = {"system": system.to_json(), "forcefield": ff.to_json()}
    source = script.source().rstrip()
    (tmp_path / "worker.py").write_text(source[: -len("main()")], encoding="utf-8")
    (tmp_path / "request.json").write_text(json.dumps(request), encoding="utf-8")
    probe = textwrap.dedent("""
        import json, sys
        exec(open(sys.argv[1], encoding="utf-8").read())
        request = json.load(open(sys.argv[2]))
        found = {}
        for name, nonbonded, dynamics in (
            ("default", {}, True),
            ("none", {"constraints": "none"}, True),
            ("allbonds", {"constraints": "allbonds"}, True),
            ("minimise", {"constraints": "allbonds"}, False),
        ):
            made = build({**request, "dynamics": dynamics,
                          "protocol": {"nonbonded": nonbonded}})
            found[name] = made.system.getNumConstraints()
        with open(sys.argv[3], "w") as out:
            json.dump(found, out)
    """)
    answer = tmp_path / "found.json"
    done = subprocess.run([PYTHON, "-I", "-c", probe, str(tmp_path / "worker.py"),
                           str(tmp_path / "request.json"), str(answer)],
                          capture_output=True, text=True, timeout=300)  # fmt: skip
    assert done.returncode == 0, done.stderr[-2000:]
    found = json.loads(answer.read_text())
    hydrogens = sum(1 for e in system.element if e == 1)
    assert found["default"] == hydrogens  # each bond to hydrogen
    assert found["none"] == 0 and found["minimise"] == 0
    assert found["allbonds"] > found["default"]


def test_the_cutoff_and_tolerance_reach_an_explicit_system(worker, crambin, tmp_path) -> None:  # noqa: F811
    from chemsuite.macromolecule.simulate import worker as script

    system = build.system_spec(crambin.structure, crambin.states)
    ff = ForceFieldSpec(protein=spec.FF14SB, water=spec.TIP3P, solvent=spec.EXPLICIT)
    charged = worker.charges(system, ff)
    solvated, _xyz, _added = worker.solvate(
        charged,
        ff,
        build.positions(crambin.structure, charged),
        SolvationSpec(padding=8.0, shape="cube"),
    )
    nonbonded = NonbondedSpec(cutoff=12.0, ewald_tolerance=1e-5).to_json()
    request = {"system": solvated.to_json(), "forcefield": ff.to_json(), "dynamics": True,
               "protocol": {"nonbonded": nonbonded}}  # fmt: skip
    source = script.source().rstrip()
    (tmp_path / "worker.py").write_text(source[: -len("main()")], encoding="utf-8")
    (tmp_path / "request.json").write_text(json.dumps(request), encoding="utf-8")
    probe = textwrap.dedent("""
        import json, sys
        exec(open(sys.argv[1], encoding="utf-8").read())
        from openmm import NonbondedForce, unit
        made = build(json.load(open(sys.argv[2])))
        force = next(f for f in made.system.getForces() if isinstance(f, NonbondedForce))
        with open(sys.argv[3], "w") as out:
            json.dump({"cutoff": force.getCutoffDistance().value_in_unit(unit.angstrom),
                       "tolerance": force.getEwaldErrorTolerance()}, out)
    """)
    answer = tmp_path / "found.json"
    done = subprocess.run([PYTHON, "-I", "-c", probe, str(tmp_path / "worker.py"),
                           str(tmp_path / "request.json"), str(answer)],
                          capture_output=True, text=True, timeout=300)  # fmt: skip
    assert done.returncode == 0, done.stderr[-2000:]
    found = json.loads(answer.read_text())
    assert found["cutoff"] == pytest.approx(12.0)
    assert found["tolerance"] == pytest.approx(1e-5)
