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

from chemsuite.chem.torsions import histogram
from chemsuite.chem.torsions.bonds import torsions
from chemsuite.chem.torsions.energy import CEILING, MMFF94, Profile, for_torsion, scan, weights
from chemsuite.chem.torsions.library import shipped
from chemsuite.chem.torsions.score import RT


def _mol(smiles: str) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=0xC0DE)
    AllChem.MMFFOptimizeMolecule(mol)
    return mol


def _profile(smiles: str, **options) -> Profile:
    mol = _mol(smiles)
    found = torsions(mol)
    assert found
    return for_torsion(mol, found[0], shipped(), **options)


def test_butane_is_the_textbook_profile():
    """Anti lowest, gauche just above it, both eclipsed angles above that, syn the highest."""
    p = _profile("CCCC")
    assert p.force_field == MMFF94
    assert p.at(180.0) == pytest.approx(0.0, abs=0.05)
    assert 0.5 < p.at(60.0) < 1.5  # gauche, about 0.9 kcal/mol
    assert 3.0 < p.at(120.0) < 5.0  # eclipsed
    assert p.at(0.0) > p.at(120.0) > p.at(60.0) > p.at(180.0)


def _off_plane(angle: float) -> float:
    """How far an angle is from the nearest planar one, 0 to 90°."""
    return min(angle % 180.0, 180.0 - angle % 180.0)


def test_an_amide_is_flat_and_planar():
    """N-methylacetamide: both planar angles are a minimum and one of them the lowest; 90° out
    of plane is far above either. Which planar angle is trans depends on the atoms the bond's
    key measures from, so the test does not assume one."""
    p = _profile("CNC(C)=O")
    assert min(p.at(0.0), p.at(180.0)) == pytest.approx(0.0, abs=0.05)
    assert max(p.at(0.0), p.at(180.0)) < 4.0
    assert p.at(90.0) > 10.0


def test_biphenyl_twists():
    """The minimum is a twist, not the plane: both planar angles cost, 90° much less."""
    p = _profile("c1ccccc1-c1ccccc1")
    assert p.at(0.0) > 2.0
    assert p.at(180.0) > 2.0
    assert p.at(90.0) < p.at(0.0)
    assert 20.0 < _off_plane(float(histogram.CENTERS[int(np.argmin(p.energies))])) < 70.0


def test_the_profile_does_not_depend_on_where_the_walk_starts():
    """The same bond scanned from the default starts and from starts turned 45° from them."""
    anti = _profile("CCCCCC")
    away = _profile("CCCCCC", starts=(45.0, 135.0))
    assert np.abs(anti.energies - away.energies).max() < 1.0


def test_the_scanned_points_follow_a_scan_of_every_bin():
    """The 36 angles scanned by default against all 72, which costs twice as much."""
    coarse = _profile("CCOC(=O)C1CCCCC1")
    every = _profile("CCOC(=O)C1CCCCC1", points=histogram.BINS)
    assert len(coarse.energies) == len(every.energies) == histogram.BINS
    assert np.abs(coarse.energies - every.energies).max() < 2.0


def test_a_profile_is_floored_at_zero_and_capped():
    p = _profile("CCCC")
    assert p.energies.min() == pytest.approx(0.0)
    assert p.energies.max() <= CEILING
    assert len(p.energies) == histogram.BINS


def test_weights_put_the_profile_on_the_histogram_s_scale():
    w = weights(np.array([0.0, RT, CEILING]))
    assert w[0] == pytest.approx(1.0)
    assert w[1] == pytest.approx(np.exp(-1.0))
    assert w[2] < 1e-14


def test_without_parameters_there_is_no_profile():
    """A molecule neither field has parameters for: no curve, and nothing raised."""
    mol = Chem.AddHs(Chem.MolFromSmiles("[Zr+4].CCCC"))
    AllChem.EmbedMolecule(mol, randomSeed=1, useRandomCoords=True)
    found = [t for t in torsions(mol) if len(t.quads)]
    assert found
    p = for_torsion(mol, found[0], shipped())
    assert not p
    assert p.force_field == ""
    assert len(p.energies) == 0
    assert np.isnan(p.at(0.0))


def test_the_molecule_handed_in_is_not_changed():
    mol = _mol("CCCC")
    before = np.asarray(mol.GetConformer().GetPositions(), np.float64)
    scan(mol, torsions(mol)[0].quads[0][0])
    after = np.asarray(mol.GetConformer().GetPositions(), np.float64)
    assert np.array_equal(before, after)


def test_points_must_divide_the_bins():
    mol = _mol("CCCC")
    with pytest.raises(ValueError, match="divide"):
        scan(mol, torsions(mol)[0].quads[0][0], points=7)
