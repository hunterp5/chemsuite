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
"""Stability: radius of gyration, statistical inefficiency, equilibration, error and drift."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.simulate.analysis import stability


def ar1(n: int, phi: float, seed: int = 0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    noise = rng.normal(0.0, 1.0, n)
    out = np.zeros(n)
    for k in range(1, n):
        out[k] = phi * out[k - 1] + noise[k]
    return out


def test_radius_of_gyration_of_known_shapes() -> None:
    square = np.array([[[1, 1, 0], [-1, 1, 0], [-1, -1, 0], [1, -1, 0]]], float)
    assert stability.radius_of_gyration(square)[0] == pytest.approx(np.sqrt(2))
    # a heavy atom at the origin pulls the center to it
    pair = np.array([[[0, 0, 0], [4, 0, 0]]], float)
    assert stability.radius_of_gyration(pair, np.array([3.0, 1.0]))[0] == pytest.approx(
        np.sqrt((3 * 1 + 1 * 9) / 4))  # fmt: skip
    assert stability.masses(np.array([6, 8]))[1] == pytest.approx(15.999, abs=1e-2)


def test_inefficiency_of_ar1_noise_is_its_analytic_value() -> None:
    phi = 0.5  # g = (1 + phi) / (1 - phi)
    assert stability.inefficiency(ar1(50_000, phi)) == pytest.approx(3.0, rel=0.1)
    assert stability.inefficiency(np.random.default_rng(1).normal(size=5000)) == pytest.approx(
        1.0, abs=0.15)  # fmt: skip
    assert stability.inefficiency(np.ones(10)) == 1.0


def test_equilibration_starts_after_the_transient() -> None:
    n = 1000
    settling = 20.0 * np.exp(-np.arange(n) / 30.0)
    series = 5.0 + settling + 0.5 * ar1(n, 0.3)
    found = stability.equilibration(series, step=0.01)
    assert 60 <= found.start <= 250
    assert found.mean == pytest.approx(5.0, abs=0.2)
    kept = series[found.start :]
    assert found.n_effective == pytest.approx(len(kept) / found.g)
    assert found.error == pytest.approx(kept.std() * np.sqrt(found.g / len(kept)))
    assert abs(found.drift) < 1.0  # per ns, after settling
    rising = stability.equilibration(np.arange(100.0), step=0.5)
    assert rising.drift == pytest.approx(2.0)  # 1 per frame, frames 0.5 ns apart
    flat = stability.equilibration(np.full(50, 3.0))
    assert flat.start == 0 and flat.error == 0.0
