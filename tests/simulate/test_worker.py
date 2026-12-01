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

import os
import threading
from dataclasses import replace

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Geometry import Point3D

from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.macromolecule.chem.poses import from_mol
from chemsuite.simulate import build, spec
from chemsuite.simulate.config import Interpreter
from chemsuite.simulate.minimise import free_atoms, measure
from chemsuite.simulate.runner import Simulator
from chemsuite.simulate.spec import ForceFieldSpec, MinimiseSpec, Stage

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
