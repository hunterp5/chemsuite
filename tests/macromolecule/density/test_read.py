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
"""Reading maps: the header, the node test, the refusals and whether a map wraps (gates 1, 3,
7 and 8 of ``docs/density/v0-review.md``), on synthetic maps whose values are known."""

from __future__ import annotations

import gemmi
import numpy as np
import pytest

from chemsuite.macromolecule.density import read
from chemsuite.macromolecule.density.read import DensityError

from .maps import (
    GRID,
    MODES,
    MONOCLINIC,
    ORDERS,
    TRICLINIC,
    analytic,
    gaussian,
    orthogonalization,
    write,
)

NEAR = 6.0  # Å around the peak that the node test covers


@pytest.mark.parametrize("cell", [MONOCLINIC, TRICLINIC], ids=["monoclinic", "triclinic"])
@pytest.mark.parametrize("axes", ORDERS, ids=["".join(map(str, o)) for o in ORDERS])
def test_header_and_nodes(tmp_path, cell, axes):
    """Gates 1 and 3: the map reports the cell and grid written, in x, y, z order whatever the
    file's axis order, and at every node near the peak gemmi's interpolation at to_world(node)
    equals the stored value, which equals the analytic Gaussian."""
    truth, center = gaussian(cell)
    found = read.read(write(tmp_path / "m.ccp4", truth, cell, axes), xray=True)
    assert found.shape == GRID
    assert np.allclose(found.cell, cell, atol=1e-4)
    assert found.periodic
    nodes = np.argwhere(np.ones(GRID, bool))
    world = found.world(nodes)
    near = np.linalg.norm(world - center, axis=1) < NEAR
    nodes, world = nodes[near], world[near]
    stored = found.values[tuple(nodes.T)]
    assert len(nodes) > 500
    assert np.abs(stored - analytic(world, center, 1.6)).max() < 1e-6
    gm = gemmi.read_ccp4_map(str(tmp_path / "m.ccp4"))
    gm.setup(float("nan"))
    sampled = np.array([gm.grid.interpolate_value(gemmi.Position(*p)) for p in world])
    assert np.abs(sampled - stored).max() < 1e-6
    # the test can fail: the same values placed with the axes taken in the wrong order are off
    wrong = found.world(nodes[:, [1, 2, 0]] * np.array(GRID) // np.array(GRID)[[1, 2, 0]])
    assert np.abs(stored - analytic(wrong, center, 1.6)).max() > 0.1


@pytest.mark.parametrize("mode", sorted(MODES))
def test_every_mode_reads(tmp_path, mode):
    truth, _center = gaussian(TRICLINIC)
    found = read.read(write(tmp_path / "m.ccp4", truth, TRICLINIC, (3, 1, 2), mode), xray=True)
    assert np.corrcoef(found.values.ravel(), truth.ravel())[0, 1] > 0.9999


def test_gzip_reads(tmp_path):
    truth, _center = gaussian(MONOCLINIC)
    found = read.read(write(tmp_path / "m.map.gz", truth, MONOCLINIC), xray=False)
    assert np.array_equal(found.values, truth)


def _refusal(tmp_path, monkeypatch, **kwargs) -> str:
    """The refusal of a map written with *kwargs*, checked to come before gemmi reads it."""

    def never(*_args):
        raise AssertionError("gemmi was asked to read a file the check should refuse")

    monkeypatch.setattr(gemmi, "read_ccp4_map", never)
    truth, _center = gaussian(MONOCLINIC, (24, 20, 18))
    name = kwargs.pop("name", "m.ccp4")
    path = write(tmp_path / name, truth, kwargs.pop("cell", MONOCLINIC), **kwargs)
    with pytest.raises(DensityError) as refused:
        read.read(path, xray=True)
    return str(refused.value)


@pytest.mark.parametrize(
    ("kwargs", "says"),
    [
        ({"keep": 0.5}, "is damaged: its header describes"),
        ({"keep": 0.5, "name": "m.map.gz"}, "is damaged"),
        ({"counts": (24, 20, 9)}, "is damaged: its header describes"),  # a smaller lie
        ({"counts": (24, 20, 36)}, "is damaged: its header describes"),  # a larger one
        ({"counts": (2000, 2000, 2000)}, "GiB in memory"),
        ({"sampling": (4000, 4000, 4000)}, "GiB in memory"),  # a lying M: setup() would expand
        ({"magic": b"<htm"}, "is not a CCP4 or MRC map"),
        ({"ispg": 0}, "a stack of images or volumes"),
        ({"ispg": 401}, "a stack of images or volumes"),
        ({"ispg": 300}, "does not exist"),
        ({"mode": 4}, "not a density mode"),
        ({"claimed_axes": (1, 1, 3)}, "axis order"),
        ({"cell": (40.0, 36.0, 32.0, 90.0, 180.0, 90.0)}, "unit cell is impossible"),
        ({"cell": (40.0, 0.0, 32.0, 90.0, 90.0, 90.0)}, "unit cell is impossible"),
        ({"origin": (5.0, 0.0, 0.0)}, "two different places for its box"),
        ({"origin": (float("nan"), 0.0, 0.0)}, "two different places for its box"),
    ],
)
def test_refused_before_gemmi(tmp_path, monkeypatch, kwargs, says):
    """Gate 7: each is refused with a sentence by the header check, before gemmi allocates."""
    assert says in _refusal(tmp_path, monkeypatch, **kwargs)


def test_short_and_missing_files(tmp_path):
    (tmp_path / "short.ccp4").write_bytes(b"<!DOCTYPE html><html></html>")
    with pytest.raises(DensityError, match="shorter than a map's header"):
        read.read(tmp_path / "short.ccp4", xray=True)
    with pytest.raises(DensityError, match="could not be read"):
        read.read(tmp_path / "gone.ccp4", xray=True)


def test_gemmi_failure_is_a_sentence(tmp_path, monkeypatch):
    truth, _center = gaussian(MONOCLINIC, (24, 20, 18))
    path = write(tmp_path / "m.ccp4", truth, MONOCLINIC)

    def fails(*_args):
        raise RuntimeError("bad allocation")

    monkeypatch.setattr(gemmi, "read_ccp4_map", fails)
    with pytest.raises(DensityError, match="m.ccp4 could not be read: bad allocation"):
        read.read(path, xray=True)


@pytest.mark.parametrize(
    ("ispg", "xray", "periodic"),
    [(1, True, True), (1, False, False), (19, False, True), (182, True, True)],
)
def test_which_maps_wrap(tmp_path, ispg, xray, periodic):
    """Gate 8: a crystal space group always wraps; P1 wraps only for an X-ray structure."""
    truth, _center = gaussian(MONOCLINIC, (24, 20, 18))
    path = write(tmp_path / "m.ccp4", truth, MONOCLINIC, ispg=ispg)
    assert read.wraps(ispg, xray) is periodic
    if ispg in (1, 19):  # 182 is hexagonal: this cell is not, and gemmi would say so
        assert read.read(path, xray=xray).periodic is periodic


@pytest.mark.parametrize("axes", [(1, 2, 3), (3, 1, 2), (2, 1, 3)])
def test_a_box_is_placed_by_its_start(tmp_path, axes):
    """A cryo-EM box (part of its cell, at a start index) keeps only its own nodes, each in the
    right place: its values are the Gaussian's at to_world of their index."""
    truth, center = gaussian(MONOCLINIC)
    start = (20, 14, 9)
    box = truth[20:44, 14:40, 9:37]
    path = write(tmp_path / "box.ccp4", box, MONOCLINIC, axes, start=start, sampling=GRID)
    found = read.read(path, xray=False)
    assert not found.periodic
    assert found.shape == box.shape
    nodes = np.argwhere(np.ones(box.shape, bool))
    assert (
        np.abs(found.values[tuple(nodes.T)] - analytic(found.world(nodes), center, 1.6)).max()
        < 1e-6
    )


def test_a_crystal_map_short_of_its_cell_is_kept_as_its_box(tmp_path):
    """An X-ray P1 map that covers only part of its cell cannot wrap: it is read as its box."""
    truth, _center = gaussian(MONOCLINIC)
    path = write(tmp_path / "part.ccp4", truth[10:40], MONOCLINIC, start=(10, 0, 0), sampling=GRID)
    found = read.read(path, xray=True)
    assert not found.periodic
    assert found.shape == (30, *GRID[1:])
    assert np.isfinite(found.sigma)


@pytest.mark.parametrize("axes", [(1, 2, 3), (3, 1, 2), (2, 1, 3)])
def test_a_box_sits_where_gemmi_puts_it_in_the_cell(tmp_path, axes):
    """Placement checked against gemmi rather than this file's own writer: each node of the
    box equals the value gemmi's full-cell setup puts at the box's start plus its index."""
    rng = np.random.default_rng(3)
    box = rng.normal(size=(17, 23, 19)).astype(np.float32)
    start = (11, 7, 20)
    path = write(tmp_path / "box.ccp4", box, TRICLINIC, axes, start=start, sampling=GRID)
    found = read.read(path, xray=False)
    gm = gemmi.read_ccp4_map(str(path))
    gm.setup(float("nan"), gemmi.MapSetup.Full)
    full = np.array(gm.grid, copy=False)
    # where to_world puts the box's index 0, as a cell grid index (the independent matrix)
    cell_index = np.linalg.solve(
        orthogonalization(TRICLINIC) / np.array(GRID), found.world([[0, 0, 0]])[0]
    )
    assert np.allclose(cell_index, start, atol=1e-6)
    low = np.round(cell_index).astype(int)
    nodes = np.argwhere(np.ones(box.shape, bool))
    at = (nodes + low) % np.array(GRID)
    assert np.array_equal(found.values[tuple(nodes.T)], full[tuple(at.T)])


def test_an_origin_that_agrees_with_the_start_is_accepted(tmp_path):
    truth, center = gaussian(MONOCLINIC)
    start = (20, 14, 9)
    step = [length / n for length, n in zip(MONOCLINIC[:3], GRID, strict=True)]
    origin = tuple(s * d for s, d in zip(start, step, strict=True))
    box = truth[20:44, 14:40, 9:37]
    path = write(tmp_path / "o.ccp4", box, MONOCLINIC, start=start, sampling=GRID, origin=origin)
    found = read.read(path, xray=False)
    nodes = np.argwhere(np.ones(box.shape, bool))
    world = found.world(nodes)
    assert np.abs(found.values[tuple(nodes.T)] - analytic(world, center, 1.6)).max() < 1e-6
