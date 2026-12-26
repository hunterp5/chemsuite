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

"""Which stereocenters a drawing leaves open. Atoms are counted from zero, as in the SMILES."""

import pytest

from chemsuite.chem.sketch import convert
from chemsuite.chem.sketch.open_stereo import undefined

CASES = {
    # no center, whatever the graph says: these have one form (or one that can be built)
    "adamantane": ("C1C2CC3CC1CC(C2)C3", []),
    "amantadine": ("NC12CC3CC(CC(C3)C1)C2", []),
    "memantine": ("CC12CC3CC(C)(C1)CC(N)(C3)C2", []),
    "cubane": ("C12C3C4C1C5C2C3C45", []),
    "norbornane": ("C1CC2CCC1C2", []),
    # cis and trans, or endo and exo
    "1,4-dimethylcyclohexane": ("CC1CCC(C)CC1", [1, 4]),
    "decalin": ("C1CCC2CCCCC2C1", [3, 8]),
    "tropine": ("CN1C2CCC1CC(O)C2", [7]),
    # hands
    "alanine": ("CC(N)C(=O)O", [1]),
    "tartaric acid": ("OC(C(O)C(=O)O)C(=O)O", [1, 2]),
    "camphor": ("CC1(C)C2CCC1(C)C(=O)C2", [3, 6]),
    "quinuclidin-3-ol": ("OC1CN2CCC1CC2", [1]),
    "ethyl methyl sulfoxide": ("CS(=O)CC", [1]),
    # one given, one open
    "threonine, half drawn": ("C[C@@H](O)C(N)C(=O)O", [3]),
    # more open centers than are tried together
    "glucose": ("OCC1OC(O)C(O)C(O)C1O", [2, 4, 6, 8, 10]),
    "a heptitol": ("OCC(O)C(O)C(O)C(O)C(O)C(O)C", [2, 4, 6, 8, 10, 12]),
}


@pytest.mark.parametrize("name", CASES)
def test_open_centers(name):
    smiles, expected = CASES[name]
    sketch = convert.from_text(smiles)
    order = sorted(sketch.atoms)
    atoms, bonds = undefined(sketch)
    assert sorted(order.index(a) for a in atoms) == expected and bonds == set()
