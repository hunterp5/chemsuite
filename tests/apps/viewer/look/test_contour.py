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
"""Contours: where they lie, which way they face, and where they stop (gates 4, 6 and 8 of
``docs/density/v0-review.md``)."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.density import read
from chemsuite.apps.viewer.look import contour

from ..density.maps import GRID, MONOCLINIC, ORDERS, TRICLINIC, gaussian, write
from .test_mesh import normals_agree, volume

CELLS = {"monoclinic": MONOCLINIC, "triclinic": TRICLINIC}


def test_the_contour_lies_on_the_level_set(tmp_path):
    """Gate 4: at level L on a 3 Å Gaussian in a triclinic cell with permuted axes, the mean
    distance from the vertices to the analytic sphere r = 3 sqrt(-2 ln L) is under half a
    grid step, and the largest under one."""
    truth, center = gaussian(TRICLINIC, width=3.0)
    found = read.read(write(tmp_path / "m.ccp4", truth, TRICLINIC, (3, 1, 2)), xray=True)
    step = float(np.linalg.norm(found.to_world[:3, :3], axis=0).min())
    for level in (0.2, 0.5, 0.8):
        made = contour.contour(found, level)
        off = np.abs(
            np.linalg.norm(made.positions - center, axis=1) - 3 * np.sqrt(-2 * np.log(level))
        )
        assert len(made) > 100
        assert off.mean() < step / 2
        assert off.max() < step


@pytest.mark.parametrize("cell", CELLS.values(), ids=CELLS.keys())
@pytest.mark.parametrize("axes", ORDERS, ids=["".join(map(str, o)) for o in ORDERS])
def test_a_closed_contour_faces_out(tmp_path, cell, axes):
    """Gate 6: a peak wholly inside the map has positive volume and normals that agree with its
    triangles, in every axis order; so does a negative contour, and a mirrored map."""
    truth, _center = gaussian(cell)
    found = read.read(write(tmp_path / "m.ccp4", truth, cell, axes), xray=True)
    made = contour.contour(found, 0.5)
    assert volume(made) > 0 and normals_agree(made) > 0.99
    flipped = read.read(write(tmp_path / "n.ccp4", -truth, cell, axes), xray=True)
    below = contour.contour(flipped, -0.5, negative=True)
    assert volume(below) == pytest.approx(volume(made), rel=1e-6)
    mirrored = contour.contour(found.moved(np.diag([-1.0, 1.0, 1.0, 1.0])), 0.5)
    assert volume(mirrored) > 0 and normals_agree(mirrored) > 0.99


def test_the_mesh_owns_no_atom(tmp_path):
    truth, center = gaussian(MONOCLINIC)
    found = read.read(write(tmp_path / "m.ccp4", truth, MONOCLINIC), xray=True)
    made = contour.contour(found, found.level(1.0), center, 5.0)
    assert len(made) and (made.owner == contour.NO_OWNER).all()
    assert made.triangles.dtype == np.uint32


def test_carved_to_the_radius(tmp_path):
    truth, center = gaussian(MONOCLINIC, width=3.0)
    found = read.read(write(tmp_path / "m.ccp4", truth, MONOCLINIC), xray=True)
    near = center + [3.0, 0.0, 0.0]
    made = contour.contour(found, 0.3, near, 4.0)
    assert len(made)
    assert np.linalg.norm(made.positions - near, axis=1).max() <= 4.0 + 1e-6


def test_nothing_to_contour(tmp_path):
    truth, center = gaussian(MONOCLINIC)
    found = read.read(write(tmp_path / "m.ccp4", truth, MONOCLINIC), xray=True)
    assert not len(contour.contour(found, 0.5, np.zeros((0, 3)), 5.0))
    assert not len(contour.contour(found, 2.0, center, 5.0))  # above the peak


def test_too_large_a_block_is_refused(tmp_path, monkeypatch):
    truth, center = gaussian(MONOCLINIC)
    found = read.read(write(tmp_path / "m.ccp4", truth, MONOCLINIC), xray=True)
    monkeypatch.setattr(contour, "MAX_NODES", 1000)
    with pytest.raises(contour.TooLarge):
        contour.contour(found, 0.5, center, 8.0)


def test_a_box_stops_at_its_face_and_a_cell_wraps(tmp_path):
    """Gate 8: a cryo-EM box cut through the peak shows no density past its face (never
    extended); the same peak at a crystal cell's edge continues across it."""
    truth, center = gaussian(MONOCLINIC)
    half = GRID[0] // 2
    box = read.read(
        write(tmp_path / "box.ccp4", truth[half:], MONOCLINIC, start=(half, 0, 0), sampling=GRID),
        xray=False,
    )
    made = contour.contour(box, 0.3, center, 8.0)
    assert len(made)
    assert box.index(made.positions)[:, 0].min() >= -1e-6
    rolled = np.roll(truth, -half, axis=0)  # the peak at x index 0
    cell = read.read(write(tmp_path / "cell.ccp4", rolled, MONOCLINIC), xray=True)
    peak = cell.world([[0, GRID[1] / 2, GRID[2] / 2]])
    across = contour.contour(cell, 0.3, peak, 8.0)
    assert (cell.index(across.positions)[:, 0] < -0.5).any()
    assert volume(across) > 0
