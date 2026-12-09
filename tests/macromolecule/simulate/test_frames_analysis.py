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

"""A run measured frame by frame: RMSD, RMSF, interaction occupancy and pose clusters."""

from __future__ import annotations

from functools import cache
from pathlib import Path

import numpy as np
import pytest

from chemsuite.macromolecule.chem import ligands
from chemsuite.macromolecule.simulate import frames_analysis as fa
from chemsuite.macromolecule.structure import io
from chemsuite.macromolecule.structure.model import Structure

DATA = Path(__file__).resolve().parents[2] / "data" / "protein"


@cache
def kinase() -> tuple[Structure, int]:
    s = io.read(DATA / "1atp.cif.gz")
    (atp,) = [r for r in ligands.ligand_residues(s).tolist() if s.res_name[r] == "ATP"]
    return s, int(atp)


def frames_with_ligand_moved(shifts: list[float]) -> np.ndarray:
    """A frame per shift: the structure, its ATP moved that far along x."""
    s, atp = kinase()
    out = np.repeat(s.xyz(0)[None], len(shifts), axis=0)
    out[:, s.residue_of == atp] += np.array(shifts, np.float32)[:, None, None] * [1, 0, 0]
    return out


def test_still_frames_measure_nothing_and_a_moved_ligand_its_move() -> None:
    s, atp = kinase()
    got = fa.analyse_frames(s, frames_with_ligand_moved([0.0, 0.0, 3.0]), 10.0, ligand=atp)
    assert got.n_frames == 3 and max(got.rmsd_protein) < 1e-3
    np.testing.assert_allclose(got.rmsd_ligand, [0.0, 0.0, 3.0], atol=1e-3)
    assert max(got.rmsd_pocket) < 1e-3  # the pocket did not move
    assert max(got.rmsf) < 1e-3


def test_a_residue_that_moves_back_and_forth_has_the_highest_rmsf() -> None:
    s, _atp = kinase()
    frames = np.repeat(s.xyz(0)[None], 4, axis=0)
    carbons = fa.alpha_carbons(s, s.active())
    wobbly = int(carbons[40])
    frames[:, wobbly, 0] += np.array([1.0, -1.0, 1.0, -1.0], np.float32)
    got = fa.analyse_frames(s, frames, 10.0)
    assert got.most_mobile(1) == [int(s.residue_of[wobbly])]
    assert max(got.rmsf) == pytest.approx(1.0, abs=0.05)
    assert got.rmsd_ligand == () and got.clusters == () and got.contacts == {}


def test_contacts_held_in_half_the_frames_are_half_occupied() -> None:
    s, atp = kinase()
    got = fa.analyse_frames(s, frames_with_ligand_moved([0.0, 30.0, 0.0, 30.0]), 10.0, ligand=atp)
    assert got.contacts and all(got.occupancy(c) == 0.5 for c in got.contacts)
    columns = got.to_columns()
    assert columns[fa.FRAME] == [1, 2, 3, 4]
    assert columns[fa.TIME] == pytest.approx([0.01, 0.02, 0.03, 0.04])
    held = [c for c in columns if c in got.contacts]
    assert held and columns[held[0]] == [1, 0, 1, 0]
    assert len(held) <= fa.MOST_CONTACT_COLUMNS


def test_two_families_of_poses_make_two_clusters_largest_first() -> None:
    s, atp = kinase()
    shifts = [0.0] * 4 + [6.0, 6.1, 6.0, 5.9, 6.0, 6.2]
    got = fa.analyse_frames(s, frames_with_ligand_moved(shifts), 10.0, ligand=atp, first=5)
    assert [(c.number, c.size) for c in got.clusters] == [(1, 6), (2, 4)]
    assert got.clusters[0].center >= 4 and got.clusters[1].center < 4
    assert got.cluster == (2, 2, 2, 2, 1, 1, 1, 1, 1, 1)
    assert got.clusters[0].share == pytest.approx(0.6)
    assert got.frame_number(0) == 6  # five frames skipped before


def test_past_the_cap_a_subset_is_clustered_and_the_rest_join_it() -> None:
    poses = np.zeros((9, 4, 3))
    poses[5:] += 10.0
    numbers, clusters = fa.gromos(poses, cutoff=1.0, most=3)
    assert sorted(c.size for c in clusters) == [4, 5] and sum(c.size for c in clusters) == 9
    assert numbers[:5] == (1,) * 5 and numbers[5:] == (2,) * 4


def test_frames_must_fit_the_structure() -> None:
    s, _atp = kinase()
    with pytest.raises(ValueError):
        fa.analyse_frames(s, np.zeros((1, 3, 3)), 10.0)


def test_progress_is_heard_and_a_stop_is_honored() -> None:
    from chemsuite.core.jobs import Cancelled, CancelToken

    s, atp = kinase()
    frames = frames_with_ligand_moved([0.0, 0.0, 0.0])
    heard = []
    fa.analyse_frames(s, frames, 10.0, ligand=atp, progress=lambda k, n: heard.append((k, n)))
    assert heard == [(0, 3), (1, 3), (2, 3)]
    token = CancelToken()
    token.cancel()
    with pytest.raises(Cancelled):
        fa.analyse_frames(s, frames, 10.0, ligand=atp, cancel=token)
