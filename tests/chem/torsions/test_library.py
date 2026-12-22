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

import hashlib

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from chemsuite.chem.torsions import library
from chemsuite.chem.torsions.bonds import torsions
from chemsuite.chem.torsions.score import GREEN, RED, score


def test_the_shipped_library_is_the_pinned_one() -> None:
    data = library.PATH.read_bytes()
    assert len(data) == library.SIZE
    assert hashlib.sha256(data).hexdigest() == library.SHA256
    notice = (library.PATH.parent / "NOTICE.txt").read_text(encoding="utf-8")
    assert library.SHA256 in notice and "CC0" in notice and "Vaitkus" in notice


def test_it_is_read_once() -> None:
    assert library.shipped() is library.shipped()
    assert len(library.shipped()) > 1000


def turned(smiles: str, quad: tuple[int, int, int, int], angle: float) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=11)
    rdMolTransforms.SetDihedralDeg(mol.GetConformer(), *quad, angle)
    return mol


@pytest.mark.parametrize(
    ("smiles", "quad", "angle", "grade"),
    [
        ("CCCC", (0, 1, 2, 3), 180.0, GREEN),  # butane anti
        ("CCCC", (0, 1, 2, 3), 0.0, RED),  # butane eclipsed
        ("CC(=O)NC", (2, 1, 3, 4), 0.0, GREEN),  # trans N-methylacetamide (O and N-CH3 cis)
        ("CC(=O)NC", (2, 1, 3, 4), 90.0, RED),  # the amide turned out of plane
    ],
)
def test_textbook_torsions(smiles: str, quad, angle: float, grade: str) -> None:
    mol = turned(smiles, quad, angle)
    found = torsions(mol)
    bond = next(s for t, s in zip(found, score(mol, library.shipped(), found=found), strict=True)
                if set(t.bond) == {quad[1], quad[2]})  # fmt: skip
    assert bond.grade == grade
