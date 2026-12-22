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

import math

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from chemsuite.chem.torsions.batch import CHUNK_ROWS, FIRST, LEAST, grade_cells
from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.core.mols import mol_to_blob


def butane(*angles: float) -> bytes:
    """Butane with one conformer per angle of its C-C-C-C torsion."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CCCC"))
    AllChem.EmbedMultipleConfs(mol, len(angles), randomSeed=2)
    for conf, angle in zip(mol.GetConformers(), angles, strict=True):
        rdMolTransforms.SetDihedralDeg(conf, 0, 1, 2, 3, angle)
    return mol_to_blob(mol)


def test_the_first_conformer_or_the_least_strained() -> None:
    cell = butane(0.0, 180.0)  # eclipsed first, anti second
    first = grade_cells([cell], FIRST)
    assert first.red == [1] and first.conformer == [1]
    assert first.worst[0].startswith("C1–C2 ") and first.worst[0].endswith(" 0°")
    least = grade_cells([cell], LEAST)
    assert least.red == [0] and least.conformer == [2]
    assert least.strain[0] < first.strain[0]
    assert least.worst == [""]  # every bond green: no bond named


def test_rows_without_3d_are_left_blank_and_counted() -> None:
    results = grade_cells([butane(180.0), "CCO", b"", None])
    assert len(results) == 4
    assert all(math.isnan(v) for v in results.strain[1:])
    assert results.worst[1:] == ["", "", ""]
    assert results.not_3d == 1  # the SMILES; the blanks are not structures


def test_a_cancelled_run_keeps_the_rows_finished() -> None:
    token = CancelToken()
    cells = [butane(180.0)] * (CHUNK_ROWS + 5)
    with pytest.raises(Cancelled) as raised:  # cancelled once the first chunk is done
        grade_cells(cells, cancel=token, progress=lambda done, total: token.cancel())
    assert len(raised.value.partial) == CHUNK_ROWS
    token = CancelToken()
    token.cancel()
    with pytest.raises(Cancelled) as raised:
        grade_cells(cells, cancel=token)
    assert raised.value.partial is None  # cancelled before any row


def test_conformer_strains_match_one_conformer_at_a_time() -> None:
    from chemsuite.chem.torsions.library import shipped
    from chemsuite.chem.torsions.score import conformer_strains, score, strain

    mol = Chem.AddHs(Chem.MolFromSmiles("CC(=O)NCCOc1ccccc1CC(C)C"))
    AllChem.EmbedMultipleConfs(mol, 5, randomSeed=3)
    one_by_one = [strain(score(mol, shipped(), c.GetId())) for c in mol.GetConformers()]
    assert conformer_strains(mol, shipped()) == pytest.approx(one_by_one, abs=1e-9)


# -- Fix Bad Torsions ---------------------------------------------------------------------------
def test_every_conformer_of_a_cell_is_fixed() -> None:
    from chemsuite.chem.torsions.batch import fix_cells
    from chemsuite.chem.torsions.library import shipped
    from chemsuite.chem.torsions.score import RED, score
    from chemsuite.core.mols import mol_from_blob

    cell = butane(0.0, 60.0, 180.0)  # eclipsed, gauche, anti
    results = fix_cells([cell])
    assert results.red_before == [1] and results.red_after == [0]
    assert results.turned == [1] and results.fixed_rows == 1
    fixed = mol_from_blob(results.blobs[0])
    assert fixed.GetNumConformers() == 3
    for conformer in fixed.GetConformers():
        assert not any(s.grade == RED for s in score(fixed, shipped(), conformer.GetId()))
    assert results.displays == ["CCCC"]


def test_a_cell_with_nothing_red_is_written_back_unchanged() -> None:
    from chemsuite.chem.torsions.batch import fix_cells

    cell = butane(180.0)
    results = fix_cells([cell])
    assert results.turned == [0] and results.red_before == [0] and results.fixed_rows == 0
    assert results.blobs[0] == cell  # the same molecule, written again


def test_fixing_leaves_rows_without_3d_blank_and_counts_them() -> None:
    from chemsuite.chem.torsions.batch import fix_cells

    results = fix_cells([butane(0.0), "CCO", b"", None])
    assert len(results) == 4
    assert results.blobs[1:] == [b"", b"", b""] and results.displays[1:] == ["", "", ""]
    assert all(math.isnan(v) for v in results.turned[1:])
    assert results.not_3d == 1


def test_a_cancelled_fix_keeps_the_rows_finished() -> None:
    from chemsuite.chem.torsions.batch import fix_cells

    token = CancelToken()
    cells = [butane(0.0)] * (CHUNK_ROWS + 5)
    with pytest.raises(Cancelled) as raised:
        fix_cells(cells, progress=lambda *_: token.cancel(), cancel=token)
    assert len(raised.value.partial) == CHUNK_ROWS
