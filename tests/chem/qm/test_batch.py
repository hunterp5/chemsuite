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
"""A column of structures measured at once: what each row comes back with, and what is counted.

The strain itself is ``test_strain.py``'s; these are the decisions the per-row half makes — the
first conformer and no other, hydrogens placed where a row has none and said out loud, a row xtb
will not do counted by name while the rest go on, and a canceled run keeping its finished rows.
"""

from __future__ import annotations

import math

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from chemsuite.chem.qm import batch
from chemsuite.core.jobs import Canceled, CancelToken
from chemsuite.core.mols import mol_to_blob

from .conftest import BANNER, fake_xtb

#: what the stand-in below answers: 0.1 Eh between the prepared pose and its relaxed form
STRAIN_KCAL = 62.75


@pytest.fixture
def xtb(tmp_path):
    """A stand-in xtb: the restrained preparation (``--input``) answers above the free
    optimization, so every molecule comes back with the same strain."""
    return fake_xtb(
        tmp_path,
        f"""
        held = "--input" in sys.argv
        if "--opt" in sys.argv:
            Path("xtbopt.xyz").write_text(Path("input.xyz").read_text())
            print({BANNER!r}.format(energy=-42.0 if held else -42.1))
        else:
            print({BANNER!r}.format(energy=-42.0))
        """,
    )


def cell_of(smiles: str, *, hydrogens: bool = True, conformers: int = 1) -> bytes:
    """A 3D cell as the table stores one."""
    mol = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(mol)
    assert AllChem.EmbedMultipleConfs(mol, numConfs=conformers, randomSeed=11)
    if not hydrogens:
        mol = Chem.RemoveHs(mol)
    return mol_to_blob(mol)


def test_every_3d_cell_comes_back_with_a_strain(xtb) -> None:
    cells = [cell_of("CCO"), cell_of("CCC")]
    found = batch.strain_cells(cells, xtb, workers=1)
    assert len(found) == 2
    assert found.measured == 2
    assert found.kcal == pytest.approx([STRAIN_KCAL, STRAIN_KCAL], abs=0.01)
    assert found.worst == pytest.approx(STRAIN_KCAL, abs=0.01)
    assert not found.refused and not found.not_3d and not found.hydrogens_added


def test_a_row_without_3d_is_nan_and_counted_but_a_blank_row_is_not(xtb) -> None:
    """A structure that has no geometry is worth saying; an empty cell is not a refusal."""
    cells = [cell_of("CCO"), "CCO", "", None, b""]
    found = batch.strain_cells(cells, xtb, workers=1)
    assert len(found) == 5
    assert found.measured == 1
    assert all(math.isnan(value) for value in found.kcal[1:])
    assert found.not_3d == 1  # the SMILES: a molecule, with no coordinates
    assert not found.refused


def test_hydrogens_are_added_where_a_row_has_none_and_are_counted(xtb) -> None:
    """An SD file of crystal poses keeps heavy atoms alone, and the engine refuses a molecule
    with implicit hydrogens by name: they are placed here, and the count is said out loud."""
    cells = [cell_of("CCO", hydrogens=False), cell_of("CCO")]
    found = batch.strain_cells(cells, xtb, workers=1)
    assert found.measured == 2
    assert found.hydrogens_added == 1
    assert not found.refused


def test_only_the_first_conformer_is_measured(xtb) -> None:
    """One row, one strain: the geometry the column shows."""
    cells = [cell_of("CCCCO", conformers=5)]
    found = batch.strain_cells(cells, xtb, workers=1)
    assert len(found) == 1
    assert found.measured == 1


def test_the_first_conformer_is_kept_as_it_stood() -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles("CCCCO"))
    assert len(AllChem.EmbedMultipleConfs(mol, numConfs=4, randomSeed=3)) == 4
    trimmed = batch.first_conformer(mol)
    assert trimmed.GetNumConformers() == 1
    before = mol.GetConformer(0).GetPositions()
    assert trimmed.GetConformer().GetPositions() == pytest.approx(before)


def test_a_row_xtb_will_not_do_is_counted_by_name_while_the_rest_go_on(xtb) -> None:
    """One unreadable ligand in a column must not lose the others."""
    radical = Chem.AddHs(Chem.MolFromSmiles("C[CH2]"))
    assert AllChem.EmbedMolecule(radical, randomSeed=4) == 0
    cells = [cell_of("CCO"), mol_to_blob(radical), cell_of("CCC")]
    found = batch.strain_cells(cells, xtb, workers=1)
    assert found.measured == 2
    assert math.isnan(found.kcal[1])
    assert [index for index, _why in found.refused] == [1]
    assert "unpaired electron" in found.refused[0][1]
    assert not found.not_3d  # it has a geometry: it was turned down for what it is


def test_cancelling_keeps_the_rows_already_measured(xtb) -> None:
    """Per-row work keeps its finished rows, as every per-row tool does."""
    cancel = CancelToken()
    cells = [cell_of("CCO")] * 4

    def progress(done: int, _total: int) -> None:
        if done >= 2:
            cancel.cancel()

    with pytest.raises(Canceled) as stopped:
        batch.strain_cells(cells, xtb, workers=1, progress=progress, cancel=cancel)
    partial = stopped.value.partial
    assert isinstance(partial, batch.StrainResults)
    assert 2 <= len(partial) < 4
    assert partial.measured == len(partial)


def test_progress_counts_every_row(xtb) -> None:
    seen: list[tuple[int, int]] = []
    batch.strain_cells([cell_of("CCO")] * 3, xtb, workers=1, progress=lambda *a: seen.append(a))
    assert seen == [(1, 3), (2, 3), (3, 3)]


def test_no_cells_starts_nothing(xtb) -> None:
    found = batch.strain_cells([], xtb)
    assert len(found) == 0 and found.worst is None


def test_the_settings_are_gfn2_in_the_gas_phase() -> None:
    """Not a field of either dialog: one document's strains have to be readable against each
    other (``docs/qm/x0-review.md``)."""
    from chemsuite.chem.qm import run, strain

    options = batch.StrainSettings().options()
    assert options.method == run.GFN2
    assert options.solvent == run.GAS
    assert batch.StrainSettings().prepare == strain.RESTRAINED
    assert batch.StrainSettings().force_constant == strain.FORCE_CONSTANT
