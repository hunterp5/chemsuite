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
"""The outline of a violin and the places of a swarm's points."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import gaussian_kde

from chemsuite.apps.table.plotdata.swarm import swarm
from chemsuite.apps.table.plotdata.violin import violin


@pytest.mark.parametrize("n", [5, 40, 3000])
def test_a_violin_is_the_kernel_density_of_its_values(n) -> None:
    rng = np.random.default_rng(n)
    values = np.concatenate([rng.normal(5, 0.4, n), rng.normal(8, 1.0, n // 2), [np.nan]])
    found = violin(values)
    finite = values[np.isfinite(values)]
    assert found.at[0] == finite.min() and found.at[-1] == finite.max()
    expected = gaussian_kde(finite)(found.at)
    np.testing.assert_allclose(found.density, expected, atol=2e-3 * expected.max())
    assert found.widths().max() == 1.0
    peak = found.at[np.argmax(found.density)]
    assert found.holds(peak, 0.99) and not found.holds(finite.max() + 0.1, 0.0)
    assert not found.holds(finite.min(), 0.99)


@pytest.mark.parametrize("values", [[], [1, 2, 3, 4], [2.0] * 9, [np.nan] * 9])
def test_too_few_or_equal_values_have_no_violin(values) -> None:
    assert violin(np.array(values, dtype=float)) is None


def test_an_outlier_far_away_keeps_the_area() -> None:
    values = np.append(np.random.default_rng(1).normal(0, 1, 50_000), 1e6)
    found = violin(values)
    assert np.isfinite(found.density).all() and found.density.min() >= 0


def distances(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    apart = np.hypot(x[:, None] - x, y[:, None] - y)
    return apart[np.triu_indices(len(x), 1)]


def test_a_swarm_never_overlaps_while_there_is_room() -> None:
    y = np.random.default_rng(3).normal(100, 25, 150)
    x = swarm(y, 5.0, 200.0)
    assert distances(x, y).min() >= 5.0 - 1e-9
    assert np.abs(x).max() + 2.5 <= 100
    assert abs(x.mean()) < 5  # about the middle
    np.testing.assert_array_equal(x, swarm(y, 5.0, 200.0))


def test_a_crowded_swarm_stays_in_its_room() -> None:
    y = np.zeros(1000)
    x = swarm(y, 5.0, 42.0)
    assert np.abs(x).max() + 2.5 <= 21
    assert len(set(x)) == 7  # every lane is used
    assert (np.unique(x, return_counts=True)[1] >= 1000 // 7 - 1).all()
    assert (swarm(y, 5.0, 1.0) == 0).all() and len(swarm(np.empty(0), 5.0, 9.0)) == 0
