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
from rdkit.Chem import AllChem

from chemsuite.chem.torsions.bonds import dihedrals, torsions
from chemsuite.chem.torsions.fix import MMFF94, UFF, fix, nearest_peak, peaks
from chemsuite.chem.torsions.library import shipped
from chemsuite.chem.torsions.rotate import turned
from chemsuite.chem.torsions.score import RED, score

BENT = "CCOC(=O)c1ccc(NC(=O)C2CCCCC2)cc1"  # an ester, an amide and two chains to turn


def _mol(smiles: str = BENT, count: int = 1) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMultipleConfs(mol, count, randomSeed=7)
    AllChem.MMFFOptimizeMoleculeConfs(mol)
    return mol


def _spoil(mol: Chem.Mol, library, conf_id: int = -1):
    """*mol* with its first bond that can be made red turned 90°, and that bond."""
    found = torsions(mol)
    for torsion in found:
        match = library.match(torsion)
        if match is None:
            continue
        quad = torsion.quads[match.position][0]
        now = next(s for s in score(mol, library, conf_id, found=found) if s.bond == torsion.bond)
        bad = turned(mol, conf_id, quad, (now.angle + 90.0) % 360.0)
        after = next(s for s in score(bad, library, conf_id, found=found) if s.bond == torsion.bond)
        if after.grade == RED:
            return bad, torsion.bond
    raise AssertionError("no bond could be made red")


def _reds(mol: Chem.Mol, library, conf_id: int = -1) -> int:
    return sum(s.grade == RED for s in score(mol, library, conf_id))


# -- peaks ------------------------------------------------------------------------------------
def test_peaks_finds_each_maximum_above_the_floor() -> None:
    hist = np.zeros(72)
    hist[12] = 1.0  # 62.5°
    hist[36] = 0.5  # 182.5°
    hist[60] = 0.05  # too low to turn to
    angles, heights = peaks(hist, 0.2)
    assert np.allclose(np.sort(angles), [62.5, 182.5])
    assert np.allclose(np.sort(heights), [0.5, 1.0])


def test_the_nearest_peak_is_the_one_turned_to_and_an_empty_histogram_has_none() -> None:
    hist = np.zeros(72)
    hist[12], hist[36] = 1.0, 1.0  # 62.5° and 182.5°
    assert nearest_peak(hist, 100.0, 0.2) == pytest.approx(62.5)
    assert nearest_peak(hist, 200.0, 0.2) == pytest.approx(182.5)
    assert nearest_peak(hist, 355.0, 0.2) == pytest.approx(62.5)  # measured around the circle
    assert nearest_peak(np.zeros(72), 0.0, 0.2) is None


def test_the_taller_of_two_equally_close_peaks_is_chosen() -> None:
    hist = np.zeros(72)
    hist[6], hist[30] = 0.4, 1.0  # 32.5° and 152.5°, both 60° from 92.5°
    assert nearest_peak(hist, 92.5, 0.2) == pytest.approx(152.5)


# -- fixing -----------------------------------------------------------------------------------
def test_a_red_torsion_is_turned_green_without_making_another_red() -> None:
    library = shipped()
    mol = _mol()
    assert _reds(mol, library) == 0  # the starting conformer is clean
    bad, bond = _spoil(mol, library)
    result = fix(bad, library)
    assert result.changed
    assert [t.bond for t in result.turns] == [bond]
    assert result.red_before == 1
    assert result.red_after == 0
    assert _reds(result.mol, library) == 0
    assert result.strain_after < result.strain_before
    assert result.force_field == MMFF94


def test_the_molecule_handed_in_is_never_changed() -> None:
    library = shipped()
    bad, _bond = _spoil(_mol(), library)
    before = np.array(bad.GetConformer().GetPositions())
    result = fix(bad, library)
    assert result.mol is not bad
    assert np.allclose(before, bad.GetConformer().GetPositions())


def test_a_conformer_with_nothing_red_is_handed_straight_back() -> None:
    library = shipped()
    mol = _mol()
    result = fix(mol, library)
    assert not result.changed
    assert result.mol is mol
    assert result.turns == ()
    assert result.refused == ()
    assert result.red_before == result.red_after == 0
    assert result.strain_after == pytest.approx(result.strain_before)


def test_only_the_named_conformer_moves() -> None:
    library = shipped()
    mol = _mol(count=3)
    ids = [c.GetId() for c in mol.GetConformers()]
    bad, _bond = _spoil(mol, library, ids[1])
    result = fix(bad, library, ids[1])
    assert result.changed
    for other in (ids[0], ids[2]):
        assert np.allclose(
            bad.GetConformer(other).GetPositions(), result.mol.GetConformer(other).GetPositions()
        )
    assert not np.allclose(
        bad.GetConformer(ids[1]).GetPositions(), result.mol.GetConformer(ids[1]).GetPositions()
    )


def test_a_turned_bond_lands_on_a_peak_of_its_own_histogram() -> None:
    library = shipped()
    bad, bond = _spoil(_mol(), library)
    result = fix(bad, library)
    turn = result.turns[0]
    torsion = next(t for t in torsions(result.mol) if t.bond == bond)
    match = library.match(torsion)
    hist = library.hist[match.row].astype(np.float64)
    angles, _heights = peaks(hist, 0.2)
    away = np.abs((angles - turn.after + 180.0) % 360.0 - 180.0)
    assert away.min() < 5.0  # the relaxation moved it by less than a bin


def test_bonds_that_cannot_be_fixed_are_refused_rather_than_turned() -> None:
    """A histogram with nothing in it grades every angle red and offers no peak to turn to, so
    every bond is refused and nothing moves."""

    class Empty:
        """The shipped library's keys, with empty histograms."""

        def __init__(self, library) -> None:
            self.hist = np.zeros_like(library.hist)
            self._library = library

        def match(self, torsion):
            return self._library.match(torsion)

    library = Empty(shipped())
    mol = _mol()
    result = fix(mol, library)
    assert _reds(mol, library) > 0
    assert not result.changed
    assert result.mol is mol
    assert set(result.refused) == {s.bond for s in score(mol, library) if s.grade == RED}


def test_a_molecule_without_force_field_parameters_is_still_turned() -> None:
    """Neither force field types curium, so the turn stands on its own, unrelaxed."""
    library = shipped()
    mol = Chem.AddHs(Chem.MolFromSmiles("CCOC(=O)c1ccc(CC[Cm])cc1"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    assert not AllChem.MMFFHasAllMoleculeParams(mol)
    assert not AllChem.UFFHasAllMoleculeParams(mol)
    bad, bond = _spoil(mol, library)
    held = np.array(bad.GetConformer().GetPositions())
    result = fix(bad, library)
    assert result.changed
    assert result.force_field == ""
    assert not np.allclose(held, result.mol.GetConformer().GetPositions())
    assert result.red_after < result.red_before
    assert bond in [t.bond for t in result.turns]


def test_the_angles_reported_are_the_bond_s_angles_before_and_after() -> None:
    library = shipped()
    bad, bond = _spoil(_mol(), library)
    before = next(s for s in score(bad, library) if s.bond == bond)
    result = fix(bad, library)
    turn = result.turns[0]
    assert turn.before == pytest.approx(before.angle)
    torsion = next(t for t in torsions(result.mol) if t.bond == bond)
    quad = torsion.quads[library.match(torsion).position][0]
    xyz = np.asarray(result.mol.GetConformer().GetPositions(), np.float64)
    assert float(dihedrals(xyz, [quad])[0]) == pytest.approx(turn.after, abs=1e-6)


def test_uff_is_used_where_mmff_has_no_parameters() -> None:
    library = shipped()
    mol = Chem.AddHs(Chem.MolFromSmiles("CCOC(=O)c1ccc([Se]CC)cc1"))  # MMFF has no selenium
    AllChem.EmbedMolecule(mol, randomSeed=7)
    assert not AllChem.MMFFHasAllMoleculeParams(mol)
    assert AllChem.UFFHasAllMoleculeParams(mol)
    bad, _bond = _spoil(mol, library)
    assert fix(bad, library).force_field == UFF
