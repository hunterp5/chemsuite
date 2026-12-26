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

"""The one test that needs a real xtb, and skips where there is none.

Everything else in this folder drives a stand-in, which is right for the command line, the
environment, the folder discipline and the parsing. What a stand-in cannot check is that the real
binary accepts the flags chemsuite passes it and prints what chemsuite expects to read — and that
is exactly how the flags taken from Vina went wrong for gnina (``docs/dock/g0-review.md``: it has
no ``--energy_range``). So this runs the real thing when the machine has one.

It is not the measurement. The gates live in ``docs/qm/x0-review.md`` and are measured by
``scripts/review/qm_bench.py``; this only asks whether the driver and the binary agree about how
to talk to each other.
"""

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem

from chemsuite.chem.qm import run, strain
from chemsuite.chem.qm.errors import NotInstalled
from chemsuite.chem.qm.program import configured


@pytest.fixture(scope="module")
def real():
    try:
        found = configured()
    except NotInstalled as absent:
        pytest.skip(f"no xtb on this machine: {absent}")
    return found


@pytest.mark.slow
def test_the_real_xtb_says_a_version(real) -> None:
    assert run.version(real), "xtb started but said no version chemsuite could read"


@pytest.mark.slow
def test_the_real_xtb_takes_the_flags_chemsuite_passes(real, ethane) -> None:
    """Every flag in :meth:`Options.arguments` and :func:`run._shared`, against the binary."""
    found = run.single_point(ethane, real, run.Options(solvent="water"))
    assert found.energy < 0.0, "a bound molecule's GFN energy is negative"


@pytest.mark.slow
def test_a_geometry_already_at_a_minimum_has_no_strain(real, ethane) -> None:
    """A GFN2 minimum run through the strain definition comes back at zero.

    Which is a stronger statement than it looks, and the only "no strain" statement that holds:
    a geometry a *force field* called a minimum is not one GFN2 calls a minimum, and the
    difference is counted as strain. Ethane straight out of ETKDG measured 3.75 kcal/mol and
    butane 12.35, against 0.12 and 0.20 after MMFF94 and 0.000 after xtb itself
    (``docs/qm/x0-review.md``). Nothing is wrong with the number — the geometry is simply not at
    a minimum of the method asking — but it is the trap this layer sets for its caller, and X1
    reports strain on poses that came from a force field.
    """
    settled = run.optimize(ethane, real)[1]
    found, _ = strain.local(settled, real)
    assert found.kcal == pytest.approx(0.0, abs=0.2)


@pytest.mark.slow
def test_a_twisted_ethane_has_strain(real, ethane) -> None:
    """The sign and the rough size of the number, which is all a non-benchmark test should ask.

    **Two degrees off eclipsed, not eclipsed.** A strain found by walking downhill cannot see a
    stationary point it is standing exactly on: an exactly eclipsed ethane is a symmetric
    first-order saddle, the gradient along the rotation is zero there, and the optimizer stays
    put and reports 0.14 kcal/mol instead of the barrier. Two degrees away it falls off and
    measures the whole of it — 2.73 kcal/mol, against ethane's ~2.9 (``docs/qm/x0-review.md``).
    A docked pose is never a symmetric saddle, so this costs nothing in practice; it is in the
    review because it is a property of the definition rather than of xtb.
    """
    from rdkit.Chem import rdMolTransforms as transforms

    twisted = run.optimize(ethane, real)[1]  # start from a real minimum, then nearly eclipse it
    conformer = twisted.GetConformer()
    carbons = [a.GetIdx() for a in twisted.GetAtoms() if a.GetAtomicNum() == 6]
    hydrogens = [
        [n.GetIdx() for n in twisted.GetAtomWithIdx(c).GetNeighbors() if n.GetAtomicNum() == 1][0]
        for c in carbons
    ]
    transforms.SetDihedralDeg(conformer, hydrogens[0], carbons[0], carbons[1], hydrogens[1], 2.0)
    found, _ = strain.local(twisted, real)
    assert 1.0 < found.kcal < 8.0
    assert found.moved > 0.0


@pytest.mark.slow
def test_the_real_xtb_holds_a_dihedral_where_it_is_told_to(real, ethane) -> None:
    """The constraint a relaxed scan is built on, against the binary: asked for an angle the
    molecule does not want, xtb comes back at that angle and not at the one it would rather be
    at. A stand-in cannot say this, and it is the whole of what the scan rests on."""
    from chemsuite.chem.torsions.bonds import dihedrals

    settled = run.optimize(ethane, real)[1]
    carbons = [a.GetIdx() for a in settled.GetAtoms() if a.GetAtomicNum() == 6]
    hydrogens = [
        [n.GetIdx() for n in settled.GetAtomWithIdx(c).GetNeighbors() if n.GetAtomicNum() == 1][0]
        for c in carbons
    ]
    quad = (hydrogens[0], carbons[0], carbons[1], hydrogens[1])
    held = run.Constraints(dihedrals=(run.Dihedral(quad, 15.0),), force_constant=2.0)
    _found, moved = run.optimize(settled, real, constraints=held)
    positions = np.asarray(moved.GetConformer().GetPositions(), np.float64)
    assert float(dihedrals(positions, [quad])[0]) == pytest.approx(15.0, abs=5.0)


@pytest.mark.slow
def test_the_real_xtb_scans_a_bond_and_finds_butane_s_barrier(real) -> None:
    """One whole profile through the real binary: anti lowest, eclipsed highest, and a barrier
    of roughly the size the textbook gives butane. Coarse on purpose — the measurement is
    ``docs/qm/x4-review.md`` and this only asks whether the walk works end to end."""
    from rdkit.Chem import AllChem

    from chemsuite.chem.torsions import gfn2
    from chemsuite.chem.torsions.bonds import torsions

    butane = Chem.AddHs(Chem.MolFromSmiles("CCCC"))
    assert AllChem.EmbedMolecule(butane, randomSeed=0xC0DE) == 0
    AllChem.MMFFOptimizeMolecule(butane)
    found = torsions(butane)
    assert len(found) == 1, "butane has one rotatable bond"
    profile = gfn2.for_torsion(butane, found[0], real, points=12, both_ways=False)
    assert profile.method == "GFN2-xTB"
    assert profile.at(180.0) == pytest.approx(0.0, abs=0.5), "anti is the lowest point"
    assert 2.0 < profile.at(0.0) < 10.0, "syn-eclipsed is the barrier"
    assert profile.at(60.0) < profile.at(0.0), "gauche sits below eclipsed"


@pytest.mark.slow
def test_water_makes_an_internal_hydrogen_bond_cheaper_to_break(real) -> None:
    """Protonated aminoethanol turned from gauche, where the ammonium holds the hydroxyl, to
    anti, where it cannot: water screens the charge, so letting go costs clearly less in it."""
    from rdkit.Chem import AllChem

    from chemsuite.chem.torsions import gfn2
    from chemsuite.chem.torsions.bonds import torsions

    mol = Chem.AddHs(Chem.MolFromSmiles("[NH3+]CCO"))
    assert AllChem.EmbedMolecule(mol, randomSeed=0xC0DE) == 0
    (bond,) = torsions(mol)
    gas, water = (
        gfn2.for_torsion(
            mol, bond, real, points=12, both_ways=False, options=run.Options(solvent=solvent)
        )
        for solvent in gfn2.SOLVENTS
    )
    assert water.method == "GFN2-xTB in water (ALPB)"
    assert gas.at(180.0) - water.at(180.0) > 2.0


@pytest.mark.slow
def test_a_zwitterion_that_reacts_in_the_gas_phase_is_refused_and_is_not_in_water(real) -> None:
    from rdkit.Chem import AllChem

    glycine = Chem.AddHs(Chem.MolFromSmiles("[NH3+]CC(=O)[O-]"))
    assert AllChem.EmbedMolecule(glycine, randomSeed=7) == 0
    with pytest.raises(run.QmError, match="gas phase"):
        run.optimize(glycine, real)
    run.optimize(glycine, real, run.Options(solvent="water"))
