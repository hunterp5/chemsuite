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

"""MM/GBSA: the split, the surface term, the result and one real complex (GBSA_PLAN, G1)."""

from __future__ import annotations

import os
import time

import numpy as np
import pytest

from chemsuite.macromolecule.simulate import gbsa
from chemsuite.macromolecule.simulate.spec import (
    CAP,
    ION,
    MOLECULE,
    PROTEIN,
    WATER,
    Molecule,
    Residue,
    SystemSpec,
)


def system_of(parts: list[tuple[str, str, int]], bonds=(), molecules=()) -> SystemSpec:
    """A spec of *parts*: (residue name, kind, atoms). Every atom is a carbon but a water's."""
    residues, element, name, at = [], [], [], 0
    for label, kind, count in parts:
        residues.append(Residue(label, "A", len(residues) + 1, "", kind, f"A/{label}", at, count))
        element.extend([8 if kind == WATER else 6] * count)
        name.extend([f"C{i}" for i in range(count)])
        at += count
    return SystemSpec(
        uid=tuple(range(at)),
        element=tuple(element),
        name=tuple(name),
        formal=tuple([0] * at),
        residues=tuple(residues),
        bonds=tuple(bonds),
        molecules=tuple(molecules),
    )


def test_a_subset_renumbers_its_atoms_and_keeps_their_order() -> None:
    system = system_of([("ALA", PROTEIN, 3), ("LIG", MOLECULE, 2), ("GLY", PROTEIN, 4)])
    part = system.subset([0, 2])
    assert part.atoms == (0, 1, 2, 5, 6, 7, 8) and part.n_atoms == 7
    assert [r.first for r in part.spec.residues] == [0, 3]
    assert [r.count for r in part.spec.residues] == [3, 4]
    assert [r.name for r in part.spec.residues] == ["ALA", "GLY"]
    # the whole system's uids come along, so a result maps back
    assert part.spec.uid == (0, 1, 2, 5, 6, 7, 8)


def test_a_subset_drops_a_bond_that_leaves_the_part_and_remaps_the_rest() -> None:
    system = system_of(
        [("ALA", PROTEIN, 2), ("LIG", MOLECULE, 2)],
        bonds=((0, 1, 1), (1, 2, 1), (2, 3, 2)),
    )
    part = system.subset([1])
    assert part.spec.bonds == ((0, 1, 2),)  # only the ligand's own, renumbered
    assert system.subset([0]).spec.bonds == ((0, 1, 1),)


def test_a_subset_keeps_a_small_molecules_charges_and_moves_its_residue() -> None:
    system = system_of(
        [("ALA", PROTEIN, 2), ("LIG", MOLECULE, 2)],
        molecules=(Molecule(1, "molblock", (0.3, -0.3), "openff-gnn-am1bcc-1.0.0"),),
    )
    part = system.subset([1])
    assert part.spec.molecules[0].residue == 0
    assert part.spec.molecules[0].charges == (0.3, -0.3)
    assert part.spec.charged
    # the receptor has no small molecule left
    assert system.subset([0]).spec.molecules == ()


def test_a_subset_is_not_periodic_even_when_the_whole_system_is() -> None:
    system = system_of([("ALA", PROTEIN, 2), ("LIG", MOLECULE, 1)])
    boxed = SystemSpec(**{**system.__dict__, "box": ((30.0, 0, 0), (0, 30.0, 0), (0, 0, 30.0))})
    assert boxed.periodic and not boxed.subset([0, 1]).spec.periodic


def test_splitting_leaves_water_and_ions_out_of_both_parts() -> None:
    system = system_of(
        [
            ("ALA", PROTEIN, 2),
            ("LIG", MOLECULE, 3),
            ("HOH", WATER, 3),
            ("NA", ION, 1),
            ("NME", CAP, 2),
        ]  # fmt: skip
    )
    whole, receptor, ligand = gbsa.split(system, 1)
    assert whole.n_atoms == 7  # the protein, the cap and the ligand
    assert receptor.n_atoms == 4 and ligand.n_atoms == 3
    assert whole.n_atoms == receptor.n_atoms + ligand.n_atoms
    assert [r.kind for r in whole.spec.residues] == [PROTEIN, MOLECULE, CAP]


def test_splitting_refuses_what_it_cannot_score() -> None:
    system = system_of([("ALA", PROTEIN, 2), ("LIG", MOLECULE, 2)])
    with pytest.raises(gbsa.GbsaError, match="No residue 7"):
        gbsa.split(system, 7)
    with pytest.raises(gbsa.GbsaError, match="not a small molecule"):
        gbsa.split(system, 0)
    with pytest.raises(gbsa.GbsaError, match="no receptor"):
        gbsa.split(system_of([("LIG", MOLECULE, 2)]), 0)


def test_the_elements_gbn2_has_no_parameters_for_are_named() -> None:
    plain = system_of([("LIG", MOLECULE, 2)])
    assert gbsa.fallbacks(plain) == ()
    halogenated = SystemSpec(**{**plain.__dict__, "element": (6, 17)})
    assert gbsa.fallbacks(halogenated) == ("Cl",)
    both = SystemSpec(**{**plain.__dict__, "element": (35, 53)})
    assert gbsa.fallbacks(both) == ("Br", "I")
    # sulfur and phosphorus are parameterized, so they say nothing
    assert gbsa.fallbacks(SystemSpec(**{**plain.__dict__, "element": (16, 15)})) == ()


def test_a_result_says_what_a_fallback_means_and_never_calls_itself_a_free_energy() -> None:
    terms = gbsa.Energy(vdw=-40.0, elec=-20.0, gb=42.0, sa=-5.0)
    result = gbsa.GbsaResult(terms, terms, gbsa.Energy(), gbsa.Energy(), ("Cl",))
    assert result.total == pytest.approx(-23.0)
    assert "GBn2 has no parameters for Cl" in result.note
    assert gbsa.GbsaResult(terms, terms, gbsa.Energy(), gbsa.Energy()).note == ""
    assert "ΔE" in gbsa.LABEL and "ΔG" not in gbsa.LABEL


def test_a_result_survives_a_round_trip_through_json() -> None:
    terms = gbsa.Energy(vdw=-1.5, elec=-2.5, gb=3.5, sa=-0.5, bonded=0.0)
    result = gbsa.GbsaResult(terms, terms, gbsa.Energy(vdw=1.0), gbsa.Energy(elec=2.0), ("Br",))
    assert gbsa.GbsaResult.from_json(result.to_json()) == result
    assert gbsa.GbsaSpec.from_json(gbsa.GbsaSpec(0.009, True).to_json()) == gbsa.GbsaSpec(
        0.009, True
    )
    with pytest.raises(gbsa.GbsaError):
        gbsa.GbsaSpec.from_json({"surface_tension": "lots"})


def test_the_difference_of_the_terms_is_taken_term_by_term() -> None:
    whole = gbsa.Energy(vdw=-10.0, elec=-20.0, gb=-30.0, sa=5.0, bonded=100.0)
    receptor = gbsa.Energy(vdw=-8.0, elec=-18.0, gb=-28.0, sa=4.0, bonded=90.0)
    ligand = gbsa.Energy(vdw=-1.0, elec=-1.0, gb=-1.0, sa=1.0, bonded=10.0)
    delta = gbsa.difference(whole, receptor, ligand)
    assert (delta.vdw, delta.elec, delta.gb, delta.sa) == (-1.0, -1.0, -1.0, 0.0)
    assert delta.bonded == 0.0  # the cancellation G0 measured, here exactly
    assert delta.total == pytest.approx(-3.0)


def test_the_nonpolar_term_charges_for_the_surface_each_part_buries() -> None:
    """Two atoms touching bury some of each other's surface, so the complex's area is less than
    the parts' and the difference is negative — a favorable nonpolar term."""
    system = system_of([("ALA", PROTEIN, 1), ("LIG", MOLECULE, 1)])
    parts = gbsa.split(system, 1)
    close = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
    whole, receptor, ligand = gbsa.nonpolar(close, parts)
    assert whole < receptor + ligand
    buried = whole - receptor - ligand
    assert buried < -0.1
    # far apart nothing is buried, so the term vanishes
    apart = np.array([[0.0, 0.0, 0.0], [60.0, 0.0, 0.0]])
    far = gbsa.nonpolar(apart, parts)
    assert far[0] - far[1] - far[2] == pytest.approx(0.0, abs=1e-9)
    # and the tension scales it linearly
    doubled = gbsa.nonpolar(close, parts, 2 * gbsa.SURFACE_TENSION)
    assert doubled[0] == pytest.approx(2 * whole)


def test_assembling_puts_our_surface_term_beside_the_workers_energies() -> None:
    system = system_of([("ALA", PROTEIN, 1), ("LIG", MOLECULE, 1)], molecules=())
    ligand = system.subset([1]).spec
    mm = (gbsa.Energy(vdw=-5.0, elec=-6.0, gb=7.0, bonded=50.0),
          gbsa.Energy(vdw=-1.0, elec=-2.0, gb=3.0, bonded=30.0),
          gbsa.Energy(vdw=-2.0, elec=-1.0, gb=2.0, bonded=20.0))  # fmt: skip
    result = gbsa.assemble(mm, (1.0, 2.0, 3.0), ligand)
    assert result.complexed.sa == 1.0 and result.ligand.sa == 3.0
    assert result.delta.sa == pytest.approx(-4.0)
    assert result.delta.bonded == 0.0
    assert result.delta.total == pytest.approx(-2.0 - 3.0 + 2.0 - 4.0)


PYTHON = os.environ.get("CHEMSUITE_OPENMM_PYTHON", "")
#: gate 7: seconds a pose, once the systems and their Contexts are built. The gate was frozen
#: for a ~4,700-atom complex; T4 lysozyme is 2,642 atoms and takes about 0.65 s, so this has
#: room for a loaded machine without passing a regression that matters.
PER_POSE_S = 2.0
#: gate 8: kcal/mol between two runs of one pose, per platform
REPEAT_CPU, REPEAT_REFERENCE = 1e-2, 1e-6


@pytest.mark.openmm
@pytest.mark.skipif(not PYTHON, reason="CHEMSUITE_OPENMM_PYTHON names no OpenMM interpreter")
def test_a_real_complex_scores_with_its_bonded_terms_cancelling() -> None:
    """Gate 3 on a real system: every bonded term cancels in the three-system difference, and
    the terms have the signs and the rough sizes MM/GBSA always has.

    T4 lysozyme L99A with JZ4, its additives left out (their bond orders are a guess, which
    ``build`` refuses, and they are not part of the binding site).
    """
    from chemsuite.macromolecule.prepare import pipeline
    from chemsuite.macromolecule.simulate import build
    from chemsuite.macromolecule.simulate.config import Interpreter
    from chemsuite.macromolecule.simulate.runner import Simulator
    from chemsuite.macromolecule.simulate.spec import ForceFieldSpec
    from tests.macromolecule.conftest import load

    prepared = pipeline.prepare(load("3htb.cif.gz"), pipeline.Options(waters=pipeline.NONE))
    system = build.system_spec(prepared.structure, prepared.states)
    xyz = build.positions(prepared.structure, system)
    ligand = next(r for r, row in enumerate(system.residues) if row.name == "JZ4")
    worker = Simulator(Interpreter(PYTHON))
    try:
        forcefield = ForceFieldSpec()
        system = worker.charges(system, forcefield)
        result = worker.gbsa(system, forcefield, xyz, ligand, platform="CPU")
        # gates 7 and 8: a second pose of the same complex reuses the built systems and their
        # Contexts, and gives the same number
        started = time.perf_counter()
        again = worker.gbsa(system, forcefield, xyz, ligand, platform="CPU")
        seconds = time.perf_counter() - started
        exact = [
            worker.gbsa(system, forcefield, xyz, ligand, platform="Reference") for _ in range(2)
        ]
    finally:
        worker.close()
    assert abs(result.delta.bonded) < 1e-6  # gate 3, on a real system
    assert result.delta.vdw < 0 and result.delta.gb > 0  # packing pays, desolvation costs
    assert -200 < result.total < 0
    assert result.fallbacks == ()  # JZ4 is C, H and O only
    # Gate 8, both clauses (revised 2026-12-11): the CPU platform repeats a pose to 1e-2
    # kcal/mol, and the Reference platform exactly. OpenMM sums CustomGBForce over its CPU
    # threads in single precision in completion order, so the GB term there moves by about
    # 3e-4; nothing in chemsuite is nondeterministic, which is what the Reference pair shows.
    assert again.total == pytest.approx(result.total, abs=REPEAT_CPU)
    assert exact[1].total == pytest.approx(exact[0].total, abs=REPEAT_REFERENCE)
    print(f"\n{system.n_atoms} atoms, {seconds:.2f} s a pose once the Contexts are made")
    assert seconds < PER_POSE_S  # gate 7
