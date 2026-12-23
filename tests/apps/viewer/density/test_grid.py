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
"""The Map: σ over the whole map (gate 2), its blocks, its moves and its cell check."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.density import grid, read
from chemsuite.apps.viewer.look import contour

from .maps import GRID, MONOCLINIC, TRICLINIC, gaussian, orthogonalization, write


def _map(tmp_path, cell=TRICLINIC, xray=True) -> grid.Map:
    truth, _center = gaussian(cell)
    return read.read(write(tmp_path / "m.ccp4", truth, cell, (2, 3, 1)), xray=xray)


def test_sigma_is_the_whole_maps_and_never_changes(tmp_path):
    """Gate 2: σ is the whole array's standard deviation to 1e-6, and carving, moving or
    contouring around a different place leaves it alone."""
    found = _map(tmp_path)
    expected = float(np.std(found.values, dtype=np.float64))
    assert found.sigma == pytest.approx(expected, rel=1e-6)
    assert found.mean == pytest.approx(float(found.values.mean(dtype=np.float64)), rel=1e-6)
    center = found.world(np.array(GRID) / 2)
    for place in (center, center + 5.0):
        contour.contour(found, found.level(1.5), place, 5.0)
        assert found.sigma == pytest.approx(expected, rel=1e-6)
    turned = found.moved(_rotation(30.0))
    assert turned.sigma == found.sigma and turned.mean == found.mean


def test_moments_in_slabs_match_numpy(monkeypatch):
    monkeypatch.setattr(grid, "_CHUNK", 1000)
    values = np.random.default_rng(1).normal(3.0, 2.0, (17, 23, 29)).astype(np.float32)
    mean, sigma = grid.moments(values)
    assert mean == pytest.approx(float(values.mean(dtype=np.float64)), rel=1e-9)
    assert sigma == pytest.approx(float(values.std(dtype=np.float64)), rel=1e-9)


def test_to_world_is_the_cell_over_its_grid(tmp_path):
    found = _map(tmp_path)
    expected = orthogonalization(TRICLINIC) / np.array(GRID)
    assert np.allclose(found.to_world[:3, :3], expected, atol=1e-4)
    assert np.allclose(found.index(found.world([[3, 4, 5]])), [[3, 4, 5]])


def test_level_is_sigmas_from_the_mean(tmp_path):
    found = _map(tmp_path)
    assert found.level(2.0) == pytest.approx(found.mean + 2.0 * found.sigma)


def _rotation(degrees: float) -> np.ndarray:
    t = np.radians(degrees)
    out = np.eye(4)
    out[:2, :2] = [[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]]
    out[:3, 3] = [5.0, -2.0, 7.0]
    return out


def test_a_move_carries_the_density_with_it(tmp_path):
    """A superposed protein's map moves with it: the moved map's node is where the move takes
    the unmoved map's node."""
    found = _map(tmp_path)
    move = _rotation(40.0)
    nodes = np.array([[0, 0, 0], [10, 20, 30], [55, 51, 45]])
    before = found.world(nodes)
    after = found.moved(move).world(nodes)
    assert np.allclose(after, before @ move[:3, :3].T + move[:3, 3])


def test_box_holds_every_point_within_the_radius(tmp_path):
    found = _map(tmp_path)
    rng = np.random.default_rng(2)
    points = found.world(np.array(GRID) / 2) + rng.uniform(-3, 3, (5, 3))
    low, high = found.box(points, 4.0)
    direction = rng.normal(size=(2000, 3))
    direction /= np.linalg.norm(direction, axis=1, keepdims=True)
    reached = points[rng.integers(0, 5, 2000)] + 4.0 * direction
    at = found.index(reached)
    assert (at >= low).all() and (at <= high - 1).all()


def test_a_periodic_block_wraps_and_a_box_is_cut(tmp_path):
    periodic = _map(tmp_path, MONOCLINIC, xray=True)
    values, low = periodic.block(np.array([-2, 0, 0]), np.array([3, 2, 2]))
    assert values.shape == (5, 2, 2) and list(low) == [-2, 0, 0]
    assert np.array_equal(values[0], periodic.values[GRID[0] - 2, :2, :2])
    boxed = _map(tmp_path, MONOCLINIC, xray=False)
    values, low = boxed.block(np.array([-2, 0, 0]), np.array([3, 2, 2]))
    assert values.shape == (3, 2, 2) and list(low) == [0, 0, 0]


def test_cell_disagreement(tmp_path):
    found = _map(tmp_path, MONOCLINIC)
    assert grid.cell_disagreement(found.cell, MONOCLINIC) is None
    assert grid.cell_disagreement(found.cell, (40.2, 36.0, 32.0, 90.0, 114.9, 90.0)) is None
    said = grid.cell_disagreement(found.cell, (60.0, 36.0, 32.0, 90.0, 114.6, 90.0))
    assert said and said.startswith("The map's unit cell (40, 36, 32, 90, 114.6, 90)")


def test_what_meta_says():
    meta = {"method": "X-RAY DIFFRACTION", "cell": "59.95 59.95 96.61 90 90 120"}
    assert grid.is_xray(meta) and grid.model_cell(meta) == (59.95, 59.95, 96.61, 90, 90, 120)
    assert not grid.is_xray({"method": "ELECTRON MICROSCOPY"}) and not grid.is_xray({})
    assert grid.model_cell({}) is None
    assert grid.model_cell({"cell": "1 2 x 4 5 6"}) is None
    assert grid.model_cell({"cell": "1 2 3"}) is None
