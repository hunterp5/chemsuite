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

"""The OpenMM worker in a real OpenMM environment.

These run only where ``CHEMSUITE_OPENMM_PYTHON`` names the interpreter of one (the env of
``envs/openmm-*.yml``); ``pytest -m openmm`` runs them alone.
"""

from __future__ import annotations

import json
import os
import subprocess
import textwrap
import threading
from dataclasses import replace

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Geometry import Point3D

from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.macromolecule.chem.poses import from_mol
from chemsuite.simulate import build, spec
from chemsuite.simulate.analyse import motion
from chemsuite.simulate.build import BuildError
from chemsuite.simulate.config import Interpreter
from chemsuite.simulate.dynamics import MdSpec
from chemsuite.simulate.minimise import free_atoms, measure
from chemsuite.simulate.runner import Simulator
from chemsuite.simulate.solvate import SolvationSpec
from chemsuite.simulate.spec import ForceFieldSpec, MinimiseSpec, Stage, edges
from chemsuite.simulate.trajectory import frames, read_header

from .test_build import _without

PYTHON = os.environ.get("CHEMSUITE_OPENMM_PYTHON", "")
pytestmark = [
    pytest.mark.openmm,
    pytest.mark.skipif(not PYTHON, reason="CHEMSUITE_OPENMM_PYTHON names no OpenMM interpreter"),
]
#: a short protocol, so the tests are quick: the stages of the real one, few iterations each
QUICK = MinimiseSpec(max_iterations=200)


@pytest.fixture(scope="module")
def worker():
    found = Simulator(Interpreter(PYTHON))
    yield found
    found.close()


@pytest.fixture
def complex_(lysozyme):
    """T4 lysozyme with its ligand, its phosphates and BME left out (their bond orders are
    guesses)."""
    s, states = _without(lysozyme, ("PO4", "BME"))
    return s, build.system_spec(s, states)


def test_hello_names_the_versions_and_a_working_platform(worker) -> None:
    found = worker.hello()
    assert found.versions["openmm"] and not found.missing
    assert any(p.works for p in found.platforms if p.name in ("CPU", "Reference"))


def test_a_ligand_is_charged_once_and_the_complex_built(worker, complex_) -> None:
    s, system = complex_
    forcefield = ForceFieldSpec()
    with pytest.raises(build.BuildError, match="no partial charges"):
        worker.build(system, forcefield)
    charged = worker.charges(system, forcefield)
    (molecule,) = charged.molecules
    assert molecule.charge_model.startswith("openff-gnn-am1bcc")
    formal = sum(charged.formal[charged.residues[molecule.residue].first + i]
                 for i in range(len(molecule.charges)))  # fmt: skip
    assert abs(sum(molecule.charges) - formal) < 1e-3
    assert charged.digest() == system.digest()
    assert worker.build(charged, forcefield) == system.n_atoms


def test_a_charge_the_force_field_disagrees_with_blocks_the_build(worker, complex_) -> None:
    s, system = complex_
    charged = worker.charges(system, ForceFieldSpec())
    lys = next(r for r in charged.residues if r.name == "LYS")
    formal = list(charged.formal)
    nz = next(i for i in range(lys.first, lys.first + lys.count) if charged.name[i] == "NZ")
    formal[nz] = 0  # Prepare would have said LYN, with a hydrogen fewer
    wrong = spec.SystemSpec(charged.uid, charged.element, charged.name, tuple(formal),
                            charged.residues, charged.bonds, charged.disulfides,
                            charged.molecules)  # fmt: skip
    with pytest.raises(build.BuildError) as raised:
        worker.build(wrong, ForceFieldSpec())
    assert [p.label for p in raised.value.problems] == [lys.label]


@pytest.mark.parametrize("protein", [spec.FF14SB, spec.FF19SB])
@pytest.mark.parametrize("solvent", [spec.GBN2, spec.VACUUM])
@pytest.mark.parametrize("waters", ["all", "none"])
def test_the_force_fields_the_dialogs_offer_build(worker, protein, solvent, waters) -> None:
    """The choices of Prepare's and Minimise…'s settings: each protein force field with its
    water model, in implicit solvent or none, with the crystal waters kept or not. OPC's
    fourth site is not placed yet, so ff19SB is offered only without waters
    (``MinimiseSettings.problem``)."""
    from .conftest import _prepared

    s, states = _without(_prepared("3htb.cif.gz", waters), ("PO4", "BME"))
    assert (s.res_name == "HOH").any() == (waters == "all")
    settings = spec.MinimiseSettings(protein=protein, solvent=solvent)
    forcefield = settings.forcefield()
    charged = worker.charges(build.system_spec(s, states), forcefield)
    problem = settings.problem(has_waters=waters == "all")
    if problem:
        assert protein == spec.FF19SB
        with pytest.raises(build.BuildError, match="opc"):
            worker.build(charged, forcefield)
    else:
        assert worker.build(charged, forcefield) == charged.n_atoms


def _alone(smiles: str, name: str) -> spec.SystemSpec:
    """*smiles* as a structure of one ligand, its atoms 1.5 Å apart in a line, as a spec."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    conformer = Chem.Conformer(mol.GetNumAtoms())
    for i in range(mol.GetNumAtoms()):
        conformer.SetAtomPosition(i, Point3D(1.5 * i, 0.1 * i * i, 0.0))
    conformer.Set3D(True)
    mol.AddConformer(conformer)
    return build.system_spec(from_mol(mol, name), smiles={0: smiles})


def test_a_molecule_openff_cannot_take_is_a_problem_named_by_its_residue(worker) -> None:
    """5VG1's peroxide (Sage has no O-O bond) and a heme's iron (NAGL charges no metal) were
    tracebacks from OpenFF; each is the molecule's problem."""
    forcefield = spec.MinimiseSettings().forcefield()
    peroxide = worker.charges(_alone("[O-][O-]", "PER"), forcefield)
    with pytest.raises(build.BuildError, match="PER 1: .* has no parameters for it"):
        worker.build(peroxide, forcefield)
    with pytest.raises(build.BuildError, match="FEC 1: OpenFF's charge model refuses it"):
        worker.charges(_alone("Cl[Fe]Cl", "FEC"), forcefield)


@pytest.mark.parametrize("protein", [spec.FF14SB, spec.FF19SB])
def test_phosphorylated_residues_build_with_amber_phosaa(worker, kinase, protein) -> None:
    """PKA's TPO 197 and SEP 338, dianions, with each protein force field's phosaa."""
    system = build.system_spec(*_without(kinase, ("ATP",)))
    assert {"TPO", "SEP"} <= {r.name for r in system.residues}
    forcefield = spec.MinimiseSettings(protein=protein).forcefield()
    assert worker.build(system, forcefield) == system.n_atoms


def test_minimising_moves_hydrogens_first_and_holds_heavy_atoms_near(worker, complex_) -> None:
    s, system = complex_
    charged = worker.charges(system, ForceFieldSpec())
    xyz = build.positions(s, charged)
    events = []
    done = worker.minimise(charged, ForceFieldSpec(), xyz, QUICK, platform="CPU",
                           progress=lambda *e: events.append(e))  # fmt: skip
    assert [r.name for r in done.stages] == [s.name for s in QUICK.stages] and not done.stopped
    assert done.energy_after < done.energy_before
    assert {e[0] for e in events} == {s.name for s in QUICK.stages}
    heavy = np.array(charged.element) != 1
    moved = np.linalg.norm(done.xyz - xyz, axis=1)
    # the plan's mark is the heavy-atom RMSD; single surface side-chain tips swing further in
    # the side-chain stage (Glu 108's OE1 about 1.1 Å), which M3's protocol tuning looks at
    assert np.sqrt((moved[heavy] ** 2).mean()) < 0.3 and moved[heavy].max() < 1.5
    assert moved[~heavy].max() > 0.05  # the hydrogens settled


def test_a_hydrogens_only_stage_leaves_every_heavy_atom_where_it_was(worker, complex_) -> None:
    s, system = complex_
    charged = worker.charges(system, ForceFieldSpec())
    xyz = build.positions(s, charged)
    only = MinimiseSpec(stages=(Stage("Hydrogens", spec.HYDROGENS),), max_iterations=100)
    done = worker.minimise(charged, ForceFieldSpec(), xyz, only, platform="CPU")
    heavy = np.array(charged.element) != 1
    assert np.abs(done.xyz[heavy] - xyz[heavy]).max() < 1e-4


def test_a_cancelled_minimisation_stops_and_says_where_it_got(worker, complex_) -> None:
    s, system = complex_
    charged = worker.charges(system, ForceFieldSpec())
    cancel = CancelToken()
    long = MinimiseSpec(tolerance=0.001, max_iterations=0)  # would run a long while
    seen = threading.Event()

    def progress(stage: str, iteration: int, energy: float) -> None:
        if iteration >= 50:
            seen.set()
            cancel.cancel()

    with pytest.raises(Cancelled) as raised:
        worker.minimise(charged, ForceFieldSpec(), build.positions(s, charged), long,
                        platform="CPU", progress=progress, cancel=cancel)  # fmt: skip
    assert seen.is_set() and worker.alive  # stopped, not killed: the worker stays warm
    partial = raised.value.partial
    assert partial is not None and partial.stopped and len(partial.stages) == 1
    assert worker.hello().versions["openmm"]


def test_built_atoms_go_free_and_the_worker_measures_as_the_app_does(worker, lysozyme) -> None:
    s, states = _without(lysozyme, ("PO4", "BME"))
    charged = worker.charges(build.system_spec(s, states), ForceFieldSpec())
    xyz = build.positions(s, charged)
    free = free_atoms(charged, lysozyme.built)
    done = worker.minimise(charged, ForceFieldSpec(), xyz, QUICK, platform="CPU",
                           free=np.flatnonzero(free).tolist())  # fmt: skip
    found = measure(charged, xyz, done, free)
    assert done.rmsd == pytest.approx(found.rmsd, abs=1e-3) and found.rmsd < 0.3
    assert found.contact_after is not None and found.contact_after.distance > 2.2


def test_the_last_stage_is_tightened_while_the_heavy_atoms_end_too_far(worker, complex_) -> None:
    s, system = complex_
    charged = worker.charges(system, ForceFieldSpec())
    xyz = build.positions(s, charged)
    once = worker.minimise(charged, ForceFieldSpec(), xyz,
                           replace(QUICK, rmsd_limit=0.01, tighten=0), platform="CPU")  # fmt: skip
    tight = worker.minimise(charged, ForceFieldSpec(), xyz,
                            replace(QUICK, rmsd_limit=0.01, tighten=2), platform="CPU")  # fmt: skip
    assert [r.name for r in tight.stages][-2:] == ["Complex, restraints x2",
                                                   "Complex, restraints x4"]  # fmt: skip
    assert tight.rmsd < once.rmsd
    # (within the limit nothing is tightened: the default protocol above ran its three stages)


# -- solvation and dynamics (MD_PLAN D0) --------------------------------------------------------
def test_the_restraint_ignores_a_whole_box_length(worker) -> None:
    """The equilibration restraint's own expression, measured with OpenMM.

    A restrained atom that has crossed a periodic boundary is one box length from its reference
    in the raw coordinates, and the CUDA platform does wrap coordinates as it runs. With a plain
    ``(x-x0)^2`` the restraint then reads that whole box length, kicks the atom at thousands of
    kJ/mol/nm and the run is NaN a few hundred steps later — on the GPU only, so no run on the
    CPU catches it. This measures the expression instead.
    """
    from chemsuite.simulate.worker_md import RESTRAINT_ENERGY

    held = 836.8  # kJ/mol/nm², the 2 kcal/mol/Å² equilibration restraint
    probe = textwrap.dedent(f"""
        import json, sys
        import openmm
        from openmm import unit

        edge = 4.0
        system = openmm.System()
        system.addParticle(12.0)
        system.setDefaultPeriodicBoxVectors(*[openmm.Vec3(*v) * edge * unit.nanometer
                                              for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1))])
        force = openmm.CustomExternalForce({RESTRAINT_ENERGY!r})
        force.addGlobalParameter("held", 1.0)
        for name in ("k", "x0", "y0", "z0"):
            force.addPerParticleParameter(name)
        force.addParticle(0, [{held}, 1.0, 1.0, 1.0])
        system.addForce(force)
        context = openmm.Context(system, openmm.VerletIntegrator(0.001),
                                 openmm.Platform.getPlatformByName("Reference"))

        def energy(x, y, z):
            context.setPositions([openmm.Vec3(x, y, z)] * unit.nanometer)
            state = context.getState(getEnergy=True)
            return state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

        json.dump({{"home": energy(1.0, 1.0, 1.0), "wrapped": energy(1.0 + edge, 1.0, 1.0),
                    "moved": energy(1.1, 1.0, 1.0)}}, sys.stdout)
    """)
    done = subprocess.run([PYTHON, "-I", "-c", probe], capture_output=True, text=True,
                          timeout=300)  # fmt: skip
    assert done.returncode == 0, done.stderr[-2000:]
    found = json.loads(done.stdout)
    assert found["home"] == pytest.approx(0.0, abs=1e-6)
    # one box length away reads as no displacement at all, not as 4 nm
    assert found["wrapped"] == pytest.approx(0.0, abs=1e-6)
    # a real 0.1 nm displacement is still measured: 0.5 * 836.8 * 0.01
    assert found["moved"] == pytest.approx(0.5 * held * 0.01, rel=1e-6)


def test_solvation_boxes_the_complex_and_neutralises_it(worker, lysozyme) -> None:
    s, states = _without(lysozyme, ("PO4", "BME"))
    ff = ForceFieldSpec(protein=spec.FF14SB, water="tip3p", solvent=spec.EXPLICIT)
    charged = worker.charges(build.system_spec(s, states), ff)
    start = build.positions(s, charged)
    assert charged.net_charge != 0 and not charged.periodic

    solvated, xyz, added = worker.solvate(charged, ff, start,
                                          SolvationSpec(padding=6.0, shape="cube"))  # fmt: skip
    assert solvated.n_atoms > charged.n_atoms and len(xyz) == solvated.n_atoms
    assert solvated.net_charge == 0  # the counter-ions took the complex's charge away
    assert solvated.periodic and min(edges(solvated.box)) > 0
    assert added.waters > 100 and added.ions > 0
    assert added.box == pytest.approx(edges(solvated.box))
    # the complex keeps its atoms, its order and its coordinates; the rest was added
    assert solvated.uid[: charged.n_atoms] == charged.uid
    assert solvated.name[: charged.n_atoms] == charged.name
    assert np.allclose(xyz[: charged.n_atoms], start, atol=1e-3)
    assert {r.kind for r in solvated.residues[len(charged.residues) :]} <= {"water", "ion"}
    # and the solvated system builds: every added water and ion is templated by its name
    assert worker.build(solvated, ff) == solvated.n_atoms


def test_a_water_model_that_cannot_be_placed_is_refused(worker, lysozyme) -> None:
    s, states = _without(lysozyme, ("PO4", "BME"))
    ff = ForceFieldSpec(protein=spec.FF19SB, water="opc", solvent=spec.EXPLICIT)
    charged = worker.charges(build.system_spec(s, states), ForceFieldSpec())
    with pytest.raises(BuildError) as raised:
        worker.solvate(charged, ff, build.positions(s, charged), SolvationSpec())
    assert "opc" in str(raised.value.problems[0].text).lower()


def test_a_short_run_writes_frames_that_read_back_where_the_complex_still_is(
    worker, lysozyme, tmp_path
) -> None:
    """The whole of D0 end to end: solvate, run, read the DCD with chemsuite's own reader.

    The frames must be *unwrapped*. Written with ``enforcePeriodicBox`` the complex jumps a box
    length the moment it crosses a boundary, and this check sees ~96 Å of movement in 8 ps.
    """
    s, states = _without(lysozyme, ("PO4", "BME"))
    ff = ForceFieldSpec(protein=spec.FF14SB, water="tip3p", solvent=spec.EXPLICIT)
    charged = worker.charges(build.system_spec(s, states), ff)
    start = build.positions(s, charged)
    solvated, xyz, _added = worker.solvate(charged, ff, start,
                                           SolvationSpec(padding=6.0, shape="cube"))  # fmt: skip

    protocol = MdSpec(
        heat_ps=1.0,
        equilibrate_ps=1.0,
        produce_ps=2.0,
        frame_ps=1.0,
        report_ps=1.0,
        minimize_iterations=200,
        seed=7,
    )
    path = tmp_path / "run.dcd"
    seen: list[tuple] = []
    result = worker.md(solvated, ff, xyz, protocol, path, platform="CPU",
                       complex_atoms=charged.n_atoms,
                       progress=lambda *args: seen.append(args))  # fmt: skip

    assert [p.step for p in result.phases] == ["minimize", "heat", "equilibrate", "produce"]
    assert seen and result.platform == "CPU" and not result.stopped
    assert result.versions and dict(result.versions)["openmm"]
    assert result.solvated_atoms == solvated.n_atoms
    produced = result.produced
    assert produced is not None and produced.max_force < 1e5  # nothing diverged
    assert np.isfinite(produced.energy) and produced.energy < 0
    assert not [w for w in result.warnings(protocol.temperature) if "diverged" in w]
    # 2 ps of production after 1 ps of heating is still warming, so it is short of the set
    # temperature; what matters here is that the thermostat is taking it there
    assert 200.0 < produced.temperature < 320.0

    assert result.trajectory.n_frames == 2 and not result.trajectory.stripped
    header = read_header(path)
    assert header.n_atoms == solvated.n_atoms and header.has_box
    assert header.interval_ps == pytest.approx(protocol.frame_ps, rel=1e-3)
    got = frames(path)
    assert len(got) == 2 and got.n_atoms == solvated.n_atoms
    assert np.allclose(got.lengths()[0], edges(solvated.box), rtol=0.1)

    # the complex is where it was, once its rigid drift is taken out: a few ångströms at most
    found = motion(solvated, got.xyz, xyz)
    assert found.protein and max(found.protein) < 3.0
    assert found.ligand and max(found.ligand) < 3.0
    # and unwrapped, so even unfitted it has not moved a box length
    moved = np.linalg.norm(got.xyz[-1][: charged.n_atoms] - xyz[: charged.n_atoms], axis=1)
    assert moved.max() < 10.0, "frames look wrapped: the complex jumped"


def test_a_metal_site_is_refused_rather_than_run(worker, kinase) -> None:
    # restraints hold a metal through a minimization (M5a); dynamics needs a bonded model,
    # which is a later phase, so the run is refused by name
    system = build.system_spec(kinase.structure, kinase.states)
    ff = ForceFieldSpec(protein=spec.FF14SB, water="tip3p", solvent=spec.EXPLICIT)
    with pytest.raises(BuildError) as raised:
        worker.md(system, ff, build.positions(kinase.structure, system), MdSpec(),
                  "run.dcd", platform="CPU")  # fmt: skip
    labels = [p.label for p in raised.value.problems]
    assert any("MN" in label.upper() for label in labels), labels


def test_a_run_of_an_unsolvated_system_in_explicit_water_is_refused(worker, crambin) -> None:
    system = build.system_spec(crambin.structure, crambin.states)
    ff = ForceFieldSpec(protein=spec.FF14SB, water="tip3p", solvent=spec.EXPLICIT)
    assert not system.periodic
    with pytest.raises(BuildError) as raised:
        worker.md(system, ff, build.positions(crambin.structure, system),
                  MdSpec(produce_ps=1.0, frame_ps=1.0), "run.dcd", platform="CPU")  # fmt: skip
    assert "solvate it first" in str(raised.value.problems[0].text)


def test_a_dodecahedral_box_is_run_as_a_dodecahedron(worker, crambin, tmp_path) -> None:
    """The box solvation built is the box the run uses, off-diagonal vectors and all.

    A rhombic dodecahedron's third vector is (d/2, d/2, d/√2). Kept as three edge lengths and
    rebuilt as a rectangle d × d × d/√2, the cell has the right volume and the wrong images: a
    protein sees its own copy 0.71 d away along z, and the first M5b review ran every entry so,
    with two of them going to NaN.
    """
    system = build.system_spec(crambin.structure, crambin.states)
    ff = ForceFieldSpec(protein=spec.FF14SB, water="tip3p", solvent=spec.EXPLICIT)
    charged = worker.charges(system, ff)
    start = build.positions(crambin.structure, charged)
    box = SolvationSpec(padding=6.0, shape="dodecahedron")
    solvated, xyz, added = worker.solvate(charged, ff, start, box)
    protocol = MdSpec(heat_ps=0.02, equilibrate_ps=0.02, produce_ps=0.02, frame_ps=0.02,
                      report_ps=0.02, minimize_iterations=50, seed=3)  # fmt: skip
    path = tmp_path / "run.dcd"
    worker.md(solvated, ff, xyz, protocol, path, platform="CPU")
    cell = frames(path).box[0]  # a, cos γ, b, cos β, cos α, c
    # OpenMM's dodecahedron: α = β = 60°, γ = 90°, and three equal edges
    assert cell[1] == pytest.approx(0.0, abs=1e-3)
    assert cell[3] == pytest.approx(0.5, abs=1e-2) and cell[4] == pytest.approx(0.5, abs=1e-2)
    assert cell[0] == pytest.approx(cell[2], rel=1e-2) == pytest.approx(cell[5], rel=1e-2)
    assert added.box == pytest.approx((cell[0], cell[2], cell[5]), rel=1e-2)
