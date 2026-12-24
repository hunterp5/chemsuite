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

import pytest

from chemsuite.apps.viewer.qm import run, strain
from chemsuite.apps.viewer.qm.errors import NotInstalled
from chemsuite.apps.viewer.qm.program import configured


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
