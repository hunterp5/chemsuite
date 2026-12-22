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

from __future__ import annotations

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from chemsuite.chem.torsions import histogram
from chemsuite.chem.torsions.bonds import torsions
from chemsuite.chem.torsions.keys import LEVELS
from chemsuite.chem.torsions.library import Library
from chemsuite.chem.torsions.score import AMBER, GREEN, NO_DATA, RED, score, strain


def butane(angle: float) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCCC"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    rdMolTransforms.SetDihedralDeg(mol.GetConformer(), 0, 1, 2, 3, angle)
    return mol


def anti_library(level_position: int = 1) -> Library:
    """Butane's C-C at one level, seen only near 180°."""
    (t,) = torsions(butane(180.0))
    counts = np.zeros(histogram.BINS)
    counts[histogram.bin_of(np.array([175.0, 180.0, 185.0]))] = 100.0
    hist = histogram.relative(histogram.smooth(counts)).astype(np.float16)
    level = LEVELS[level_position]
    return Library(
        np.array([t.keys[level_position]], np.uint64),
        np.array([level], np.uint8),
        np.array([300.0], np.float32),
        hist,
    )


@pytest.mark.parametrize(("angle", "grade"), [(180.0, GREEN), (150.0, AMBER), (0.0, RED)])
def test_grades_follow_the_histogram(angle: float, grade: str) -> None:
    (bond,) = score(butane(angle), anti_library())
    assert bond.grade == grade
    assert bond.level == 3


def test_strain_grows_away_from_the_peak() -> None:
    lib = anti_library()
    values = [strain(score(butane(a), lib)) for a in (180.0, 160.0, 140.0, 0.0)]
    assert values == sorted(values)
    assert values[0] == pytest.approx(0.0, abs=0.05)


def test_an_unknown_key_is_no_data() -> None:
    empty = Library(
        np.zeros(0, np.uint64), np.zeros(0, np.uint8), np.zeros(0, np.float32),
        np.zeros((0, histogram.BINS), np.float16),
    )  # fmt: skip
    (bond,) = score(butane(180.0), empty)
    assert bond.grade == NO_DATA and bond.level == -1 and bond.strain == 0.0


def test_falls_back_to_a_less_specific_level(tmp_path) -> None:
    lib = anti_library(level_position=4)  # only the hybridization pair is known
    path = tmp_path / "lib.npz"
    lib.save(path)
    (bond,) = score(butane(180.0), Library.load(path))
    assert bond.level == 0 and bond.grade == GREEN
