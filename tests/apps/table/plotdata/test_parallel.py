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
"""Which lines of parallel coordinates are inside brushes or pass through a shape."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.table.plotdata.parallel import (
    alone,
    clean_brushes,
    inside,
    joined,
    nearest_line,
    picture,
    through_box,
    through_lasso,
    unscale,
)

NAN = float("nan")


def test_brushes_combine_and_include_their_ends() -> None:
    values = np.array([[1, 10], [2, 20], [3, NAN], [3, 30]])
    assert inside(values, {0: (2, 3)}).tolist() == [False, True, True, True]
    assert inside(values, {0: (2, 3), 1: (20, 30)}).tolist() == [False, True, False, True]
    assert not inside(values, {}).any()


def test_a_brush_to_the_end_takes_the_highest_value() -> None:
    low, high = 0.1, 0.7000000000000001
    assert unscale(1.0, low, high) == high and unscale(0.0, low, high) == low
    assert unscale(0.5, 2, 4) == 3


def test_a_box_between_two_axes() -> None:
    lines = np.array([[0.0, 1.0], [1.0, 0.0], [0.0, 0.0], [0.5, NAN]])
    # the first two cross in the middle; no axis is inside the box
    assert through_box(lines, 0.4, 0.4, 0.6, 0.6).tolist() == [True, True, False, False]
    assert through_box(lines, 0.6, 0.6, 0.4, 0.4).tolist() == [True, True, False, False]
    # a value with a gap beside it is hit at its axis only
    assert through_box(lines, -0.1, 0.4, 0.1, 0.6).tolist() == [False, False, False, True]
    assert not through_box(lines, 1.2, 0, 1.5, 1).any()


@pytest.mark.parametrize("seed", range(4))
def test_a_lasso_takes_the_lines_that_pass_through(seed) -> None:
    rng = np.random.default_rng(seed)
    lines = rng.random((300, 4))
    lines[rng.random(lines.shape) < 0.15] = NAN
    angles = np.linspace(0, 2 * np.pi, 9)[:-1]
    middle = rng.uniform([0.3, 0.3], [2.7, 0.7])
    size = rng.uniform([0.1, 0.05], [0.8, 0.2])
    polygon = middle + np.column_stack([np.cos(angles), np.sin(angles)]) * size
    found = through_lasso(lines, polygon)
    # the same by walking along every line in small steps
    from chemsuite.apps.table.plotdata.geometry import lasso_mask

    steps = np.linspace(0, 1, 2001)
    expected = np.zeros(300, dtype=bool)
    for k in range(3):
        x = np.tile(k + steps, 300)
        y = (lines[:, [k]] + steps * (lines[:, [k + 1]] - lines[:, [k]])).ravel()
        expected |= lasso_mask(x, y, polygon).reshape(300, -1).any(axis=1)
    at = np.tile(np.arange(4.0), 300)
    expected |= lasso_mask(at, lines.ravel(), polygon).reshape(300, 4).any(axis=1)
    assert 0 < expected.sum() < 300
    assert (found == expected).mean() > 0.99  # a line may graze a corner between two steps
    assert not (expected & ~found).any()


def test_a_lasso_with_an_upright_edge() -> None:
    square = np.array([[0.4, 0.4], [0.6, 0.4], [0.6, 0.6], [0.4, 0.6]])
    lines = np.array([[0.0, 1.0], [0.5, 0.5], [0.0, 0.2]])
    assert through_lasso(lines, square).tolist() == [True, True, False]


def test_the_nearest_line_is_measured_in_pixels() -> None:
    lines = np.array([[0.0, 1.0], [0.2, 0.2], [NAN, 0.9]])
    assert nearest_line(lines, 0.5, 0.48, 0.01, 0.01, 6) == 0
    assert nearest_line(lines, 0.5, 0.21, 0.01, 0.01, 6) == 1
    assert nearest_line(lines, 0.5, 0.35, 0.01, 0.01, 6) is None
    assert nearest_line(lines, 1.02, 0.9, 0.01, 0.01, 6) == 2  # a value alone
    assert nearest_line(np.empty((0, 2)), 0, 0, 1, 1, 6) is None


def test_gaps() -> None:
    lines = np.array([[0.1, NAN, 0.3], [0.1, 0.2, 0.3]])
    x, y, connect = joined(lines)
    assert connect.tolist() == [False, False, False, True, True, False]
    assert x.tolist() == [0, 1, 2, 0, 1, 2] and np.isfinite(y).all()
    assert alone(lines).tolist() == [[True, False, True], [False] * 3]


def test_saved_brushes_are_checked() -> None:
    saved = [["A", 2, 1], ["B", "x", 1], ["C", 1], "D", ["A", 5, 6], ["E", NAN, 1], [1, 2, 3]]
    assert clean_brushes(saved) == (("A", 5.0, 6.0),)
    assert clean_brushes(None) == () == clean_brushes("ABC")


def test_a_picture_of_lines() -> None:
    lines = np.array([[0.0, 1.0, NAN], [0.0, 1.0, 1.0], [NAN, 0.5, NAN]])
    red, blue = (200, 0, 0), (0, 0, 100)
    image = picture(lines, np.array([0, 1, 1]), [red, blue], (41, 101), 0.5)
    assert image.shape == (101, 41, 4)
    # both rise through the middle of the first gap: their mean color, and more solid
    assert image[50, 10].tolist() == [100, 0, 50, 157]
    assert (image[:, 5, 3] > 0).sum() in (5, 6, 7)  # steep, but without a gap from pixel to pixel
    rows = [np.flatnonzero(image[:, x, 3]) for x in range(20)]
    assert all(a.min() - b.max() <= 1 for a, b in zip(rows, rows[1:], strict=False))
    assert image[0, 30].tolist() == [0, 0, 100, 128]  # only the second goes on
    assert not image[50, 25:].any()  # a value alone is not in it
