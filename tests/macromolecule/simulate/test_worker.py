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
from chemsuite.macromolecule.simulate import build, spec
from chemsuite.macromolecule.simulate.analyse import motion
from chemsuite.macromolecule.simulate.build import BuildError
from chemsuite.macromolecule.simulate.config import Interpreter
from chemsuite.macromolecule.simulate.dynamics import C1264, MODEL, PLAIN, REFUSE, RESTRAIN, MdSpec
from chemsuite.macromolecule.simulate.minimise import free_atoms, measure
from chemsuite.macromolecule.simulate.runner import Simulator
from chemsuite.macromolecule.simulate.solvate import SolvationSpec
from chemsuite.macromolecule.simulate.spec import ForceFieldSpec, MinimiseSpec, Stage, edges
from chemsuite.macromolecule.simulate.trajectory import frames, read_header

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
    from chemsuite.macromolecule.simulate.worker_md import (
        RESTRAINT_ENERGY,
        RESTRAINT_GLOBALS,
        RESTRAINT_PER_ATOM,
    )

    held = 836.8  # kJ/mol/nm², the 2 kcal/mol/Å² equilibration restraint
    probe = textwrap.dedent(f"""
        import json, sys
        import openmm
        from openmm import unit

        edge = 4.0
        system = openmm.System()
        system.addParticle(12.0)
        system.addParticle(12.0)
        system.setDefaultPeriodicBoxVectors(*[openmm.Vec3(*v) * edge * unit.nanometer
                                              for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1))])
        force = openmm.CustomExternalForce({RESTRAINT_ENERGY!r})
        for name in {RESTRAINT_GLOBALS!r}:
            force.addGlobalParameter(name, 1.0)
        for name in {RESTRAINT_PER_ATOM!r}:
            force.addPerParticleParameter(name)
        force.addParticle(0, [0.0, {held}, 1.0, 1.0, 1.0])  # a side-chain atom
        force.addParticle(1, [1.0, {held}, 3.0, 3.0, 3.0])  # a backbone atom
        system.addForce(force)
        context = openmm.Context(system, openmm.VerletIntegrator(0.001),
                                 openmm.Platform.getPlatformByName("Reference"))

        def energy(x, y, z, bx=3.0):
            context.setPositions([openmm.Vec3(x, y, z), openmm.Vec3(bx, 3.0, 3.0)]
                                 * unit.nanometer)
            state = context.getState(getEnergy=True)
            return state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

        found = {{"home": energy(1.0, 1.0, 1.0), "wrapped": energy(1.0 + edge, 1.0, 1.0),
                  "moved": energy(1.1, 1.0, 1.0)}}
        # the backbone held, everything else let go: only the backbone atom's move counts
        context.setParameter("held", 0.0)
        found["side_free"] = energy(1.1, 1.0, 1.0)
        found["backbone_held"] = energy(1.0, 1.0, 1.0, bx=3.1)
        context.setParameter("held_backbone", 0.25)
        found["backbone_light"] = energy(1.0, 1.0, 1.0, bx=3.1)
        json.dump(found, sys.stdout)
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
    # the two scales: a side-chain atom follows "held", a backbone atom "held_backbone"
    assert found["side_free"] == pytest.approx(0.0, abs=1e-6)
    assert found["backbone_held"] == pytest.approx(0.5 * held * 0.01, rel=1e-6)
    assert found["backbone_light"] == pytest.approx(0.25 * 0.5 * held * 0.01, rel=1e-6)


def test_the_chemists_restraints_hold_across_the_box_and_within_their_tolerance(worker) -> None:
    """The expressions of the chemist's own restraints (MD_PLAN D3), measured with OpenMM: a
    held atom reads no displacement one box length away, as the equilibration restraint does,
    and a distance is free within its tolerance and harmonic beyond it."""
    from chemsuite.macromolecule.simulate.worker_md import (
        USER_DISTANCE_ENERGY,
        USER_POSITION_ENERGY,
    )

    k = 4184.0  # kJ/mol/nm², 10 kcal/mol/Å²
    probe = textwrap.dedent(f"""
        import json, sys
        import openmm
        from openmm import unit

        edge = 4.0
        system = openmm.System()
        for _ in range(3):
            system.addParticle(12.0)
        system.setDefaultPeriodicBoxVectors(*[openmm.Vec3(*v) * edge * unit.nanometer
                                              for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1))])
        held = openmm.CustomExternalForce({USER_POSITION_ENERGY!r})
        for name in ("k", "x0", "y0", "z0"):
            held.addPerParticleParameter(name)
        held.addParticle(0, [{k}, 1.0, 1.0, 1.0])
        held.setForceGroup(1)
        system.addForce(held)
        pair = openmm.CustomBondForce({USER_DISTANCE_ENERGY!r})
        for name in ("k", "r0", "slack"):
            pair.addPerBondParameter(name)
        pair.addBond(1, 2, [{k}, 0.3, 0.05])
        pair.setUsesPeriodicBoundaryConditions(True)
        pair.setForceGroup(2)
        system.addForce(pair)
        context = openmm.Context(system, openmm.VerletIntegrator(0.001),
                                 openmm.Platform.getPlatformByName("Reference"))

        def energy(x, r, group):
            context.setPositions([openmm.Vec3(x, 1.0, 1.0), openmm.Vec3(2.0, 2.0, 2.0),
                                  openmm.Vec3(2.0 + r, 2.0, 2.0)] * unit.nanometer)
            state = context.getState(getEnergy=True, groups={{group}})
            return state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

        json.dump({{"home": energy(1.0, 0.3, 1), "wrapped": energy(1.0 + edge, 0.3, 1),
                    "moved": energy(1.1, 0.3, 1), "inside": energy(1.0, 0.34, 2),
                    "beyond": energy(1.0, 0.45, 2), "short": energy(1.0, 0.15, 2)}},
                  sys.stdout)
    """)
    done = subprocess.run([PYTHON, "-I", "-c", probe], capture_output=True, text=True,
                          timeout=300)  # fmt: skip
    assert done.returncode == 0, done.stderr[-2000:]
    found = json.loads(done.stdout)
    assert found["home"] == pytest.approx(0.0, abs=1e-6)
    assert found["wrapped"] == pytest.approx(0.0, abs=1e-6)
    assert found["moved"] == pytest.approx(0.5 * k * 0.01, rel=1e-6)
    assert found["inside"] == pytest.approx(0.0, abs=1e-6)  # within 0.05 nm of 0.3
    assert found["beyond"] == pytest.approx(0.5 * k * 0.1**2, rel=1e-6)  # 0.15 out, 0.05 free
    assert found["short"] == pytest.approx(0.5 * k * 0.1**2, rel=1e-6)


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


def test_a_metal_with_nothing_to_hold_it_or_metals_refused_is_refused(worker, kinase) -> None:
    """A metal is held by its contacts or not run: with none given, or with the run set to
    refuse metals, the run is refused by the metal's name."""
    system = build.system_spec(kinase.structure, kinase.states)
    ff = ForceFieldSpec(protein=spec.FF14SB, water="tip3p", solvent=spec.EXPLICIT)
    xyz = build.positions(kinase.structure, system)
    for protocol, said in (
        (MdSpec(), "no contact to hold it"),
        (MdSpec(metals=REFUSE), "needs a bonded force-field model"),
    ):
        with pytest.raises(BuildError) as raised:
            worker.md(system, ff, xyz, protocol, "run.dcd", platform="CPU")
        problems = raised.value.problems
        assert any("MN" in p.label.upper() for p in problems), problems
        assert all(said in p.text for p in problems if "MN" in p.label.upper())


def _lone_zinc(distance: float = 2.0) -> tuple[spec.SystemSpec, np.ndarray]:
    """A Zn²⁺ with one water on it, *distance* Å away: a site with one contact to hold."""
    residues = (spec.Residue("HOH", "A", 1, "", "water", "A/HOH 1", 0, 3),
                spec.Residue("ZN", "A", 2, "", "ion", "A/ZN 2", 3, 1))  # fmt: skip
    system = spec.SystemSpec((1, 2, 3, 4), (8, 1, 1, 30), ("O", "H1", "H2", "ZN"), (0, 0, 0, 2),
                             residues, ((0, 1, 1), (0, 2, 1)))  # fmt: skip
    d = distance
    xyz = np.array([[d, 0, 0], [d + 0.6, 0.76, 0], [d + 0.6, -0.76, 0], [0.0, 0, 0]])
    return system, xyz


def _held_run(worker, tmp_path, distance: float) -> tuple[np.ndarray, float]:
    """The lone zinc run held: each frame's Zn–O distance, and the held length."""
    system, xyz = _lone_zinc(distance)
    ff = ForceFieldSpec(protein=spec.FF14SB, water="tip3p", solvent=spec.EXPLICIT)
    solvated, start, _added = worker.solvate(system, ff, xyz,
                                             SolvationSpec(padding=12.0, shape="cube"))  # fmt: skip
    protocol = MdSpec(heat_ps=1.0, equilibrate_ps=1.0, produce_ps=4.0, frame_ps=0.5,
                      report_ps=0.5, minimize_iterations=100, seed=5)  # fmt: skip
    path = tmp_path / "zinc.dcd"
    worker.md(solvated, ff, start, protocol, path, platform="CPU", metal_contacts=[(3, 0)])
    got = frames(path).xyz
    return np.linalg.norm(got[:, 3] - got[:, 0], axis=1), float(np.linalg.norm(start[3] - start[0]))


def test_a_held_contact_is_not_pulled_in_by_the_ion(worker, tmp_path) -> None:
    """A water held at 2.8 Å, as a crystal's long contacts are: the ion's charge pulls it to
    about 2 Å, and the restraint must hold it near its length. At 50 kcal/mol/Å² it did not:
    the M5b run's Zn, Ni and Co contacts came 0.3 to 1.0 Å in (decided 2026-12-06)."""
    distance, r0 = _held_run(worker, tmp_path, 2.8)
    # free within 0.2 Å, and a little past it: the charge pulls hardest on a long contact
    assert distance.min() > r0 - 0.4, f"the held water came to {distance.min():.2f} Å"


def test_a_held_metal_keeps_its_contacts_and_takes_no_other(worker, tmp_path) -> None:
    """The interim metal model: the contact stays near its length, and no other water comes
    into the first shell. A bare Zn²⁺ gathers six waters at 2.1 Å within a picosecond; the wall
    keeps every one but the held water beyond it."""
    system, xyz = _lone_zinc()
    ff = ForceFieldSpec(protein=spec.FF14SB, water="tip3p", solvent=spec.EXPLICIT)
    solvated, start, _added = worker.solvate(system, ff, xyz,
                                             SolvationSpec(padding=12.0, shape="cube"))  # fmt: skip
    protocol = MdSpec(heat_ps=1.0, equilibrate_ps=1.0, produce_ps=4.0, frame_ps=0.5,
                      report_ps=0.5, minimize_iterations=100, seed=5)  # fmt: skip
    path = tmp_path / "zinc.dcd"
    result = worker.md(solvated, ff, start, protocol, path, platform="CPU",
                       metal_contacts=[(3, 0)])  # fmt: skip
    (site,) = result.metals
    assert (site.label, site.contacts, site.treatment) == ("A/ZN 2", 1, RESTRAIN)
    assert "A/ZN 2: 1 contacts held by restraints" in " ".join(result.warnings(300.0))
    # the watch sees the solvent too, which the stripped frames do not
    assert site.watch is not None and len(site.watch.cn) == len(site.watch.contact_d) > 0
    assert min(site.watch.nearest_other) > 2.6
    got = frames(path).xyz
    zinc, held = got[:, 3], got[:, 0]
    r0 = float(np.linalg.norm(start[3] - start[0]))
    assert np.abs(np.linalg.norm(zinc - held, axis=1) - r0).max() < 0.3
    others = [i for i in range(solvated.n_atoms) if solvated.element[i] == 8 and i != 0]
    nearest = np.linalg.norm(got[:, others] - zinc[:, None], axis=2).min()
    assert nearest > 2.6, f"a second water came to {nearest:.2f} Å of the zinc"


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


def test_a_dynamics_build_repartitions_hydrogen_mass(crambin, tmp_path) -> None:
    """The run's ``hydrogen_mass`` reaches the System: each hydrogen weighs it, taken from its
    heavy atom, so the total is unchanged. Without it a 4 fs step runs on 1 amu hydrogens."""
    from chemsuite.macromolecule.simulate import worker as script

    system = build.system_spec(crambin.structure, crambin.states)
    request = {"system": system.to_json(), "forcefield": ForceFieldSpec().to_json(),
               "dynamics": True, "protocol": {"hydrogen_mass": 3.0}}  # fmt: skip
    source = script.source().rstrip()
    assert source.endswith("main()")
    (tmp_path / "worker.py").write_text(source[: -len("main()")], encoding="utf-8")
    (tmp_path / "request.json").write_text(json.dumps(request), encoding="utf-8")
    probe = textwrap.dedent("""
        import json, sys
        exec(open(sys.argv[1], encoding="utf-8").read())
        from openmm import unit
        request = json.load(open(sys.argv[2]))
        masses = {}
        for heavier in (0.0, 3.0):
            made = build({**request, "protocol": {"hydrogen_mass": heavier}})
            masses[heavier] = [made.system.getParticleMass(i).value_in_unit(unit.dalton)
                               for i in range(made.system.getNumParticles())]
        with open(sys.argv[3], "w") as out:  # the script keeps stdout for its replies
            json.dump(masses, out)
    """)
    answer = tmp_path / "masses.json"
    done = subprocess.run([PYTHON, "-I", "-c", probe, str(tmp_path / "worker.py"),
                           str(tmp_path / "request.json"), str(answer)],
                          capture_output=True, text=True, timeout=300)  # fmt: skip
    assert done.returncode == 0, done.stderr[-2000:]
    found = json.loads(answer.read_text())
    plain, heavy = np.array(found["0.0"]), np.array(found["3.0"])
    hydrogen = np.array(system.element) == 1
    assert np.allclose(plain[hydrogen], 1.008, atol=0.01)
    assert np.allclose(heavy[hydrogen], 3.0)
    assert heavy.sum() == pytest.approx(plain.sum())


def test_a_modeled_metal_is_left_free_and_its_shell_is_watched(worker, tmp_path) -> None:
    """D6, stage 2's baseline: the force field's plain 12-6 Zn²⁺, nothing holding it, gathers
    waters well past the one it started with. The watch counts them, solvent included."""
    system, xyz = _lone_zinc()
    ff = ForceFieldSpec(protein=spec.FF14SB, water="tip3p", solvent=spec.EXPLICIT)
    solvated, start, _added = worker.solvate(system, ff, xyz,
                                             SolvationSpec(padding=12.0, shape="cube"))  # fmt: skip
    protocol = MdSpec(heat_ps=1.0, equilibrate_ps=1.0, produce_ps=4.0, frame_ps=0.5,
                      report_ps=0.5, minimize_iterations=100, seed=5, metals=MODEL,
                      metal_model=PLAIN, model_every_metal=True)  # fmt: skip
    result = worker.md(solvated, ff, start, protocol, tmp_path / "zinc.dcd", platform="CPU",
                       metal_contacts=[(3, 0)])  # fmt: skip
    (site,) = result.metals
    assert (site.treatment, site.model) == (MODEL, PLAIN)
    assert "simulated with the force field's 12-6 ion" in " ".join(result.warnings(300.0))
    watch = site.watch
    assert watch is not None and watch.r0 == pytest.approx((2.0,), abs=0.3)
    assert set(watch.stages) == {"heat", "equilibrate", "produce"}
    assert watch.cn[-1] >= 5, f"the free zinc ended with {watch.cn[-1]} in its first shell"


def test_the_12_6_4_term_gives_the_papers_pair_energy(tmp_path) -> None:
    """One Zn²⁺ and one carbonyl oxygen, charges off, measured with OpenMM: the energy is the
    12-6 of the model's own size and depth against the oxygen's, plus −C4·α/α_water/r⁴."""
    from chemsuite.macromolecule.simulate import worker as script
    from chemsuite.macromolecule.simulate.worker_metals import (
        C4_WATER,
        ION_1264,
        WATER_POLARIZABILITY,
    )

    oxygen = (0.29599219, 0.87864)  # nm, kJ/mol: any oxygen will do
    spec_json = {"atoms": {"element": [30, 8], "formal": [2, 0]},
                 "residues": {"kind": ["ion", "molecule"], "label": ["ZN", "O"],
                              "first": [0, 1], "count": [1, 1]},
                 "bonds": []}  # fmt: skip
    source = script.source().rstrip()
    (tmp_path / "worker.py").write_text(source[: -len("main()")], encoding="utf-8")
    probe = textwrap.dedent(f"""
        import json, sys
        exec(open(sys.argv[1], encoding="utf-8").read())
        import openmm
        from openmm import unit
        system = openmm.System()
        nonbonded = openmm.NonbondedForce()
        for mass, (sigma, epsilon) in ((65.4, (0.2, 0.01)), (16.0, {oxygen!r})):
            system.addParticle(mass)
            nonbonded.addParticle(0.0, sigma, epsilon)
        system.addForce(nonbonded)
        _add_1264(system, {spec_json!r}, [0], None)
        context = openmm.Context(system, openmm.VerletIntegrator(0.001),
                                 openmm.Platform.getPlatformByName("Reference"))
        found = []
        for r in (0.20, 0.25, 0.40):
            context.setPositions([openmm.Vec3(0, 0, 0), openmm.Vec3(r, 0, 0)] * unit.nanometer)
            state = context.getState(getEnergy=True)
            found.append(state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        with open(sys.argv[2], "w") as out:  # the script keeps stdout for its replies
            json.dump(found, out)
    """)
    out = tmp_path / "found.json"
    done = subprocess.run([PYTHON, "-I", "-c", probe, str(tmp_path / "worker.py"), str(out)],
                          capture_output=True, text=True, timeout=300)  # fmt: skip
    assert done.returncode == 0, done.stderr[-2000:]
    rmin_half, epsilon, _kappa = ION_1264[(30, 2)]
    sigma = (2 * rmin_half / 2 ** (1 / 6) / 10 + oxygen[0]) / 2
    eps = (epsilon * 4.184 * oxygen[1]) ** 0.5
    c4 = C4_WATER[(30, 2)] * 0.569 / WATER_POLARIZABILITY * 4.184e-4  # a carbonyl O
    expected = [4 * eps * ((sigma / r) ** 12 - (sigma / r) ** 6) - c4 / r**4
                for r in (0.20, 0.25, 0.40)]  # fmt: skip
    assert json.loads(out.read_text()) == pytest.approx(expected, rel=1e-6)


def test_the_12_6_4_zinc_holds_six_waters_at_the_papers_distance(worker, tmp_path) -> None:
    """Li and Merz fitted the model to Zn²⁺'s hydration: six waters at 2.09 Å (their Table 3).
    A lone zinc run with it must reproduce that, or the parameters were not carried right."""
    system, xyz = _lone_zinc()
    ff = ForceFieldSpec(protein=spec.FF14SB, water="tip3p", solvent=spec.EXPLICIT)
    solvated, start, _added = worker.solvate(system, ff, xyz,
                                             SolvationSpec(padding=12.0, shape="cube"))  # fmt: skip
    protocol = MdSpec(heat_ps=2.0, equilibrate_ps=2.0, produce_ps=10.0, frame_ps=0.5,
                      report_ps=0.5, minimize_iterations=100, seed=5, metals=MODEL,
                      metal_model=C1264, model_every_metal=True)  # fmt: skip
    path = tmp_path / "zinc.dcd"
    result = worker.md(solvated, ff, start, protocol, path, platform="CPU",
                       metal_contacts=[(3, 0)])  # fmt: skip
    (site,) = result.metals
    assert (site.treatment, site.model) == (MODEL, C1264)
    produced = [
        n for n, stage in zip(site.watch.cn, site.watch.stages, strict=True) if stage == "produce"
    ]
    assert set(produced) == {6}, f"the first shell held {sorted(set(produced))}"
    got = frames(path).xyz
    oxygens = [i for i in range(solvated.n_atoms) if solvated.element[i] == 8]
    d = np.sort(np.linalg.norm(got[:, oxygens] - got[:, 3][:, None], axis=2), axis=1)[:, :6]
    assert d.mean() == pytest.approx(2.09, abs=0.1)


def test_the_polarized_residues_reach_the_forces_and_their_1_4_pairs(tmp_path) -> None:
    """A Zn²⁺ on a cysteinate's SG, measured in OpenMM: the residue takes CYZ's charges, SG and
    the zinc the papers' σ (and the zinc its ε), each 1-4 pair touching a changed atom is
    rescaled with Amber's 1/1.2 and 1/2, and a 1-3 pair stays excluded."""
    from chemsuite.macromolecule.simulate import worker as script
    from chemsuite.macromolecule.simulate.worker_metals import POLARIZED_CHARGES

    names = ["N", "H", "CA", "HA", "CB", "HB2", "HB3", "SG", "C", "O", "ZN"]
    bonds = [(0, 1), (0, 2), (2, 3), (2, 4), (4, 5), (4, 6), (4, 7), (2, 8), (8, 9)]
    spec_json = {"atoms": {"element": [7, 1, 6, 1, 6, 1, 1, 16, 6, 8, 30], "name": names,
                           "formal": [0] * 10 + [2]},
                 "residues": {"kind": ["protein", "ion"], "label": ["A/CYM 1", "A/ZN 2"],
                              "first": [0, 10], "count": [10, 1], "name": ["CYM", "ZN"]},
                 "bonds": [[i, j, 1] for i, j in bonds]}  # fmt: skip
    site = {"label": "A/ZN 2", "atom": 10, "partners": [7], "molecules": []}
    source = script.source().rstrip()
    (tmp_path / "worker.py").write_text(source[: -len("main()")], encoding="utf-8")
    probe = textwrap.dedent(f"""
        import json, sys
        exec(open(sys.argv[1], encoding="utf-8").read())
        import openmm
        from openmm import unit
        system = openmm.System()
        nonbonded = openmm.NonbondedForce()
        for i in range(11):
            system.addParticle(12.0)
            nonbonded.addParticle(0.1, 0.3, 0.5)
        nonbonded.createExceptionsFromBonds({bonds!r}, 1 / 1.2, 0.5)
        system.addForce(nonbonded)
        _add_polarized(system, {spec_json!r}, [{site!r}])
        particles = [[v._value for v in nonbonded.getParticleParameters(i)] for i in range(11)]
        pairs = {{}}
        for k in range(nonbonded.getNumExceptions()):
            i, j, q, s, e = nonbonded.getExceptionParameters(k)
            pairs[f"{{min(i, j)}}-{{max(i, j)}}"] = [q._value, s._value, e._value]
        with open(sys.argv[2], "w") as out:  # the script keeps stdout for its replies
            json.dump({{"particles": particles, "pairs": pairs}}, out)
    """)
    out = tmp_path / "found.json"
    done = subprocess.run([PYTHON, "-I", "-c", probe, str(tmp_path / "worker.py"), str(out)],
                          capture_output=True, text=True, timeout=300)  # fmt: skip
    assert done.returncode == 0, done.stderr[-2000:]
    found = json.loads(out.read_text())
    particles, pairs = found["particles"], found["pairs"]
    cyz = POLARIZED_CHARGES["CYM"]
    assert [p[0] for p in particles[:10]] == pytest.approx([cyz[n] for n in names[:10]])
    assert particles[7][1:] == pytest.approx([0.366359, 0.5])  # SG: σ raised, ε kept
    assert particles[10] == pytest.approx([0.1, 0.259452, 0.0125 * 4.184])  # Zn keeps its charge
    # N–CA–CB–SG is a 1-4 pair: rescaled from the new charges and sizes
    assert pairs["0-7"] == pytest.approx([cyz["N"] * cyz["SG"] / 1.2, (0.3 + 0.366359) / 2, 0.25])
    assert pairs["2-7"][0] == 0.0 and pairs["2-7"][2] == 0.0  # CA–CB–SG, 1-3: still excluded
