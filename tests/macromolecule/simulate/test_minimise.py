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

"""A minimisation measured: RMSDs with built atoms left out, contacts, what moved most."""

from __future__ import annotations

import sys

import numpy as np
import pytest

from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.macromolecule.simulate import build
from chemsuite.macromolecule.simulate.config import Interpreter
from chemsuite.macromolecule.simulate.minimise import (
    Done,
    closest_contact,
    diverged,
    free_atoms,
    measure,
    metal_contacts,
    metal_shell,
    minimise,
)
from chemsuite.macromolecule.simulate.runner import Minimised, Simulator
from chemsuite.macromolecule.simulate.spec import Residue, SystemSpec

from .test_build import _without
from .test_runner import FAKE


def _index(system: SystemSpec, label: str) -> int:
    residue_of = system.residue_of()
    return next(i for i in range(system.n_atoms)
                if f"{system.residues[residue_of[i]].label}/{system.name[i]}" == label)  # fmt: skip


def _done(xyz: np.ndarray, worst: int = 0) -> Minimised:
    return Minimised(xyz, (), -100.0, -200.0, 9.0, worst, "CPU", False)


def test_a_run_that_diverged_is_a_problem_of_the_residue_it_diverged_in(crambin) -> None:
    """9MBF: a water's hydrogen fell into an Asn's oxygen, the energy -36 million kJ/mol and a
    force of 3e9 left, and it passed as minimized."""
    system = build.system_spec(crambin.structure, crambin.states)
    worst = _index(system, "A/THR 2/OG1")
    xyz = np.zeros((system.n_atoms, 3))
    diverged(system, _done(xyz, worst))  # a force of 9: converged
    for energy, force in ((-3.6e7, 3.0e9), (float("nan"), 50.0)):
        done = Minimised(xyz, (), -100.0, energy, force, worst, "CPU", False)
        with pytest.raises(build.BuildError, match=r"A/THR 2: The minimization diverged here"):
            diverged(system, done)


def test_built_atoms_are_free_and_left_out_of_what_moved(lysozyme) -> None:
    s, states = _without(lysozyme, ("PO4", "BME"))
    system = build.system_spec(s, states)
    free = free_atoms(system, lysozyme.built)
    heavy = np.array(system.element) != 1
    assert free.any() and not (free & ~heavy).any()  # the NME cap's; never a hydrogen
    cap = next(r for r in system.residues if r.name == "NME")
    assert free[cap.first : cap.first + cap.count][heavy[cap.first : cap.first + cap.count]].all()
    start = build.positions(s, system)
    end = start.copy()
    nz = _index(system, "A/LYS 124/NZ")
    end[nz, 0] += 1.0
    end[np.flatnonzero(free)[0], 0] += 5.0  # a built atom going far is not a deposited one moving
    found = measure(system, start, _done(end, nz), free, (("openmm", "8.4.0"),))
    held = heavy & ~free
    assert found.rmsd == pytest.approx(np.sqrt(1.0 / held.sum()))
    assert found.moved_most[0] == ("A/LYS 124", pytest.approx(1.0))
    assert all(label != cap.label for label, _d in found.moved_most)
    assert found.rmsd_ligand == 0.0 and found.rmsd_pocket is not None
    assert found.max_force_atom == "A/LYS 124/NZ" and found.digest == system.digest()
    assert found.versions == (("openmm", "8.4.0"),) and found.energy_after == -200.0


def test_no_ligand_no_pocket(crambin) -> None:
    system = build.system_spec(crambin.structure, crambin.states)
    start = build.positions(crambin.structure, system)
    found = measure(system, start, _done(start), free_atoms(system, crambin.built))
    assert found.rmsd == 0.0 and found.rmsd_pocket is None and found.rmsd_ligand is None
    assert found.moved_most == ()


def test_the_closest_contact_skips_bonded_neighbours(crambin) -> None:
    system = build.system_spec(crambin.structure, crambin.states)
    xyz = build.positions(crambin.structure, system)
    found = closest_contact(system, xyz)
    # an amide O and the next residue's N are 2.25 Å apart, and a disulfide's SGs bonded
    assert found is not None and found.distance > 2.5
    a, b = _index(system, "A/THR 1/OG1"), _index(system, "A/ASN 46/CB")
    planted = xyz.copy()
    planted[b] = planted[a] + [1.5, 0.0, 0.0]
    clash = closest_contact(system, planted)
    assert clash is not None and {clash.a, clash.b} == {"A/THR 1/OG1", "A/ASN 46/CB"}
    assert clash.distance == pytest.approx(1.5, abs=1e-6)


def test_an_ion_beside_a_water_is_no_contact() -> None:
    residues = (Residue("HOH", "A", 1, "", "water", "A/HOH 1", 0, 3),
                Residue("NA", "A", 2, "", "ion", "A/NA 2", 3, 1))  # fmt: skip
    system = SystemSpec((1, 2, 3, 4), (8, 1, 1, 11), ("O", "H1", "H2", "NA"), (0, 0, 0, 1),
                        residues, ((0, 1, 1), (0, 2, 1)))  # fmt: skip
    xyz = np.array([[0.0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0], [1.0, 1.0, 1.0]])
    assert closest_contact(system, xyz) is None


def _zinc_site() -> tuple[SystemSpec, np.ndarray]:
    """A Zn²⁺ with a water on it (2.0 Å), a second water further out (3.5 Å), a Na⁺ (2.4 Å) and
    a far water (8 Å)."""
    residues = (Residue("HOH", "A", 1, "", "water", "A/HOH 1", 0, 3),
                Residue("HOH", "A", 2, "", "water", "A/HOH 2", 3, 3),
                Residue("HOH", "A", 3, "", "water", "A/HOH 3", 6, 3),
                Residue("ZN", "A", 4, "", "ion", "A/ZN 4", 9, 1),
                Residue("NA", "A", 5, "", "ion", "A/NA 5", 10, 1))  # fmt: skip
    element = (8, 1, 1) * 3 + (30, 11)
    names = ("O", "H1", "H2") * 3 + ("ZN", "NA")
    bonds = tuple((3 * w, 3 * w + k, 1) for w in range(3) for k in (1, 2))
    system = SystemSpec(tuple(range(1, 12)), element, names, (0,) * 9 + (2, 1), residues, bonds)
    water = np.array([[0.0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0]])
    xyz = np.vstack([water + [2.0, 0, 0], water + [0, 3.5, 0], water + [0, 0, 8.0],
                     [[0.0, 0, 0]], [[0, 0, -2.4]]])  # fmt: skip
    return system, xyz


def test_a_metals_contacts_and_shell_are_read_as_prepare_reads_them() -> None:
    system, xyz = _zinc_site()
    none = np.zeros(system.n_atoms, dtype=bool)
    assert metal_contacts(system, xyz, none) == [(9, 0)]  # the water's O, not the Na⁺
    assert metal_shell(system, xyz, none) == [(9, 3)]  # the next water, not the far one
    built = none.copy()
    built[0] = True  # an atom Prepare built has no deposited distance to keep
    assert metal_contacts(system, xyz, built) == []


@pytest.fixture
def fake():
    found = Simulator(Interpreter(sys.executable))
    found.command = [sys.executable, "-I", "-c", FAKE]
    found.env = None
    yield found
    found.close()


def test_minimise_runs_the_worker_and_measures_what_it_gives_back(fake, crambin) -> None:
    s = crambin.structure
    system = build.system_spec(s, crambin.states)
    done = minimise(fake, s, system, built=crambin.built)
    assert isinstance(done, Done) and done.system == system  # no small molecule to charge
    result = done.result
    assert result.rmsd == pytest.approx(np.sqrt(3 * 0.1**2), abs=1e-6)  # the fake moves all
    assert result.platform == "Reference" and dict(result.versions)["openmm"] == "8.4"
    assert [name for name, _s in result.seconds] == ["Hydrogens", "Side chains and waters",
                                                    "Complex"]  # fmt: skip
    assert np.allclose(result.coordinates(s), s.xyz() + 0.1, atol=1e-3)


def test_a_cancelled_minimisation_is_measured_as_far_as_it_got(fake, crambin) -> None:
    s = crambin.structure
    system = build.system_spec(s, crambin.states)
    cancel = CancelToken()
    with pytest.raises(Cancelled) as raised:
        minimise(fake, s, system, progress=lambda *_e: cancel.cancel(), cancel=cancel)
    partial = raised.value.partial
    assert isinstance(partial, Done) and len(partial.result.seconds) == 1
