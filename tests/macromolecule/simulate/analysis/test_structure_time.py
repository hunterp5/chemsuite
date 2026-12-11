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
"""Secondary structure and backbone torsions over frames, and a ligand's rotatable bonds."""

from __future__ import annotations

from functools import cache
from pathlib import Path

import numpy as np
import pytest

from chemsuite.macromolecule.simulate.analysis import ligand_torsions, structure_time
from chemsuite.macromolecule.structure import io, secondary
from chemsuite.macromolecule.structure.model import HELIX

DATA = Path(__file__).resolve().parents[3] / "data" / "protein"


@cache
def load(name: str):
    return io.read(DATA / name)


def test_secondary_structure_per_frame_is_the_cartoons() -> None:
    s = load("1crn.cif.gz")
    residues = np.arange(s.n_residues)
    frames = np.repeat(s.xyz(0)[None], 3, axis=0)
    frames[2] *= np.float32(3.0)  # pulled apart: no peptide bond, no hydrogen bond
    states = structure_time.secondary_frames(s, frames, residues)
    assert (states[0] == secondary.assign(s)).all() and (states[1] == states[0]).all()
    assert (states[0] == HELIX).any() and not (states[2] == HELIX).any()


def test_helix_torsions_and_chi1_wells() -> None:
    s = load("1crn.cif.gz")
    residues = np.arange(s.n_residues)
    found = structure_time.torsions(s, s.xyz(0)[None], residues)
    assert np.isnan(found.phi[0, 0]) and np.isnan(found.psi[0, -1])  # the chain's ends
    helix = secondary.assign(s) == HELIX
    assert np.nanmean(found.phi[0, helix]) == pytest.approx(-62.0, abs=10.0)
    assert np.nanmean(found.psi[0, helix]) == pytest.approx(-41.0, abs=10.0)
    glycines = s.res_name[residues] == "GLY"
    assert np.isnan(found.chi1[0, glycines]).all() and not np.isnan(found.chi1[0, ~glycines]).all()
    shares = structure_time.wells(np.array([55.0, 65.0, 179.0, -175.0, -61.0, np.nan]))
    assert shares == pytest.approx({"p": 0.4, "t": 0.4, "m": 0.2})


def test_the_atps_rotatable_bonds() -> None:
    s = load("1atp.cif.gz")
    (atp,) = [r for r in range(s.n_residues) if s.res_name[r] == "ATP"]
    found = ligand_torsions.rotatable(s, atp)
    middles = {name for name, _atoms in found}
    assert "Torsion C1'–N9" in middles and "Torsion O5'–C5'" in middles
    # the γ-phosphate's three terminal oxygens make its bond symmetric
    assert not any("PG" in name for name in middles)
    for _name, atoms in found:
        assert all(s.residue_of[a] == atp for a in atoms) and len(set(atoms)) == 4
