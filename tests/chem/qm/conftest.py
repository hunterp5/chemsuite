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

"""Stand-in-xtb fixtures and the molecules these tests run through them.

The stand-in itself is ``tests/fake_xtb.py``, shared with ``tests/chem/torsions``, which drives
xtb too for the GFN2 relaxed scan.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.chem.qm.program import Program
from tests.fake_xtb import BANNER, fake_xtb


@pytest.fixture
def energy_only(tmp_path: Path) -> Program:
    """A stand-in that prints one energy and writes nothing."""
    return fake_xtb(
        tmp_path,
        f"""
        print({BANNER!r}.format(energy=-42.5))
        """,
    )


@pytest.fixture
def optimizer(tmp_path: Path) -> Program:
    """A stand-in that writes an ``xtbopt.xyz`` one ångström along x, and a lower energy.

    The geometry it writes is read out of the input it was given, so the atom order and the
    elements are whatever the test handed it.
    """
    return fake_xtb(
        tmp_path,
        f"""
        lines = Path("input.xyz").read_text().splitlines()
        count = int(lines[0])
        moved = [lines[0], ""]
        for line in lines[2:2 + count]:
            parts = line.split()
            moved.append(
                f"{{parts[0]}} {{float(parts[1]) + 1.0:.10f}} {{parts[2]}} {{parts[3]}}"
            )
        Path("xtbopt.xyz").write_text("\\n".join(moved) + "\\n")
        print({BANNER!r}.format(energy=-42.5))
        print({BANNER!r}.format(energy=-42.6))
        """,
    )


@pytest.fixture
def aspirin() -> Chem.Mol:
    """Aspirin as its carboxylate, with hydrogens and one conformer: charge -1, 20 atoms."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)[O-]"))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    return mol


@pytest.fixture
def ethane() -> Chem.Mol:
    """Ethane with hydrogens and one conformer: neutral, closed shell, 8 atoms."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CC"))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    return mol
