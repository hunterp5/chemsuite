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
"""The consistency library: pair-HMM posteriors against every path enumerated, and the matrix's
own background and scale."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.align import library, matrices

DELTA, EPSILON = 0.05, 0.6


def _brute_force(a, b, odds, end_delta: float, end_epsilon: float) -> np.ndarray:
    """Match posteriors by summing the weight of every path through the pair HMM, gaps in the
    first or last row or column paying the end probabilities."""
    n, m = len(a), len(b)
    stay = 1 - 2 * DELTA

    def gap(along_edge: bool) -> tuple[float, float]:
        return (end_delta, end_epsilon) if along_edge else (DELTA, EPSILON)

    post = np.zeros((n, m))
    total = 0.0

    def walk(i: int, j: int, state: str, p: float, matched: list[tuple[int, int]]) -> None:
        nonlocal total
        if i == n and j == m:
            total += p
            for x, y in matched:
                post[x, y] += p
            return
        if i < n and j < m:  # to a match
            if state == "M":
                step = stay
            elif state == "X":
                step = 1 - gap(j in (0, m))[1]
            else:
                step = 1 - gap(i in (0, n))[1]
            walk(i + 1, j + 1, "M", p * step * odds[a[i], b[j]], [*matched, (i, j)])
        if i < n and state in "MX":  # a against nothing, in column j
            opening, extending = gap(j in (0, m))
            walk(i + 1, j, "X", p * (opening if state == "M" else extending), matched)
        if j < m and state in "MY":  # b against nothing, in row i
            opening, extending = gap(i in (0, n))
            walk(i, j + 1, "Y", p * (opening if state == "M" else extending), matched)

    walk(0, 0, "M", 1.0, [])
    return post / total


@pytest.mark.parametrize(("a", "b"), [("WAC", "WC"), ("MKT", "KTA"), ("HEAG", "PAW")])
@pytest.mark.parametrize(("end_delta", "end_epsilon"), [(DELTA, EPSILON), (0.3, 0.95)])
def test_posteriors_match_every_path_summed(
    a: str, b: str, end_delta: float, end_epsilon: float
) -> None:
    table = matrices.matrix("BLOSUM62")
    _, odds = matrices.odds("BLOSUM62")
    codes_a, codes_b = table.encode(a), table.encode(b)
    ours = library._posterior(
        codes_a, codes_b, np.ascontiguousarray(odds), DELTA, EPSILON, end_delta, end_epsilon
    )
    expected = _brute_force(codes_a, codes_b, odds, end_delta, end_epsilon)
    assert ours == pytest.approx(expected, abs=1e-9)


@pytest.mark.parametrize("name", ["BLOSUM45", "BLOSUM62", "BLOSUM80"])
def test_a_blosum_matrix_implies_a_background_that_sums_to_one(name: str) -> None:
    lam, odds = matrices.odds(name)
    core = matrices.matrix(name).scores[:20, :20]
    background = np.linalg.solve(np.exp(lam * core), np.ones(20))
    assert background.sum() == pytest.approx(1.0)
    assert (background > 0).all()
    assert np.allclose(odds[:20, :20], np.exp(lam * core))


def test_blosum62s_scale_is_near_the_published_one() -> None:
    lam, _ = matrices.odds("BLOSUM62")
    assert lam == pytest.approx(0.318, abs=0.01)  # Altschul's ungapped lambda for BLOSUM62
