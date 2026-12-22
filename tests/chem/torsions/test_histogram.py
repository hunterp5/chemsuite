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

from chemsuite.chem.torsions import histogram as h


def test_bins_wrap_around_the_circle() -> None:
    angles = np.array([0.0, 4.99, 5.0, 359.99, 360.0, -1.0])
    assert h.bin_of(angles).tolist() == [0, 0, 1, 71, 0, 71]


def test_smoothing_keeps_the_total_and_wraps() -> None:
    counts = np.zeros(h.BINS)
    counts[0] = 10.0
    out = h.smooth(counts)[0]
    assert np.isclose(out.sum(), 10.0)
    assert np.isclose(out[1], out[-1])  # spread equally both ways across 0°
    assert out.argmax() == 0


def test_relative_tops_out_at_one() -> None:
    rows = h.relative(np.array([[1.0, 4.0, 2.0] + [0.0] * 69, [0.0] * 72]))
    assert rows[0].max() == 1.0
    assert not rows[1].any()


def test_reading_interpolates_between_centers() -> None:
    row = np.zeros(h.BINS)
    row[0] = 1.0
    assert np.isclose(h.at(row, np.array([2.5]))[0], 1.0)  # bin 0's center
    assert np.isclose(h.at(row, np.array([5.0]))[0], 0.5)  # halfway to bin 1's
    assert np.isclose(h.at(row, np.array([360.0]))[0], 0.5)  # and halfway to bin 71's
