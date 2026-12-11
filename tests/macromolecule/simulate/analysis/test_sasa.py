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
"""SASA: Shrake–Rupley areas against analytic ones, contexts, and Bondi's radii."""

from __future__ import annotations

from functools import cache
from pathlib import Path

import numpy as np
import pytest

from chemsuite.macromolecule.simulate.analysis import sasa
from chemsuite.macromolecule.structure import io

DATA = Path(__file__).resolve().parents[3] / "data" / "protein"


@cache
def kinase():
    return io.read(DATA / "1atp.cif.gz")


def cap_area(radius: float, d: float) -> float:
    """A sphere's area left by an equal sphere *d* away: the cap within it removed."""
    return 4 * np.pi * radius**2 - 2 * np.pi * radius * (radius - d / 2)


def test_a_lone_atom_and_two_overlapping_ones() -> None:
    reach = sasa.BONDI[6] + sasa.PROBE
    lone = sasa.areas(np.zeros((1, 3)), np.array([6]), np.array([0]))
    assert lone[0] == pytest.approx(4 * np.pi * reach**2)
    pair = sasa.areas(np.array([[0, 0, 0], [3.0, 0, 0]]), np.array([6, 6]), np.array([0, 1]))
    assert pair == pytest.approx([cap_area(reach, 3.0)] * 2, rel=0.01)
    far = sasa.areas(np.array([[0, 0, 0], [30.0, 0, 0]]), np.array([6, 6]), np.array([0]))
    assert far[0] == pytest.approx(lone[0])


def test_the_surroundings_bury_and_the_targets_always_count() -> None:
    xyz = np.array([[0, 0, 0], [3.0, 0, 0]])
    alone = sasa.areas(xyz, np.array([6, 6]), np.array([0]), around=np.array([0]))
    buried = sasa.areas(xyz, np.array([6, 6]), np.array([0]))
    assert alone[0] > buried[0]


def test_bondis_radii_and_unknown_elements() -> None:
    assert sasa.radii(np.array([1, 6, 7, 8, 16, 26])).tolist() == [1.2, 1.7, 1.55, 1.52, 1.8,
                                                                   sasa.OTHER]  # fmt: skip


def test_a_protein_frame_by_frame() -> None:
    s = kinase()
    atp = np.flatnonzero(s.res_name[s.residue_of] == "ATP")
    frames = np.repeat(s.xyz(0)[None], 2, axis=0)
    frames[1, atp] += np.float32(50.0)  # the ATP out in the solvent
    got = sasa.areas_over(frames, s.element, atp)
    alone = sasa.areas(s.xyz(0), s.element, atp, around=atp)
    assert got[0].sum() < got[1].sum() == pytest.approx(alone.sum())
    whole = sasa.areas(s.xyz(0), s.element, np.arange(s.n_atoms))
    assert (whole >= 0).all() and 10_000 < whole.sum() < 30_000
