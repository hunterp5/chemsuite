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
"""Structural correspondences: a seeded fit realigned on distance, and an MSA that uses them."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.align import msa, structural

AMINO = "ARNDCQEGHILKMFPSTWYV"


def _walk(rng: np.random.Generator, count: int) -> np.ndarray:
    steps = rng.normal(size=(count, 3))
    steps *= 3.8 / np.linalg.norm(steps, axis=1, keepdims=True)
    return np.cumsum(steps, axis=0)


def _rotation(rng: np.random.Generator) -> np.ndarray:
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q *= np.sign(np.diag(r))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    return q


def test_a_few_seed_pairs_recover_every_pair_across_a_deletion() -> None:
    rng = np.random.default_rng(1)
    xa = _walk(rng, 80)
    keep = [k for k in range(80) if not 30 <= k < 35]
    xb = xa[keep] @ _rotation(rng).T + 5.0 + rng.normal(scale=0.4, size=(75, 3))
    seed = np.array([0, 1, 2, 3, 10, 11])
    a, b, w = structural.correspond(xa, xb, seed, seed, structural.ROUNDS)
    assert len(a) == 75
    assert [keep[j] for j in b] == list(a)
    assert ((w > 0) & (w <= 1)).all()


def test_too_few_seeds_give_no_pairs() -> None:
    xa = _walk(np.random.default_rng(2), 10)
    a, _, _ = structural.correspond(xa, xa, np.array([0, 1]), np.array([0, 1]), 2)
    assert len(a) == 0


def test_unmodelled_residues_are_never_paired() -> None:
    rng = np.random.default_rng(3)
    xa = _walk(rng, 40)
    xb = xa.copy()
    xb[10:15] = np.nan
    seed = np.arange(5)
    a, b, _ = structural.correspond(xa, xb, seed, seed, structural.ROUNDS)
    assert not np.isin(b, np.arange(10, 15)).any()
    assert len(a) == 35


def test_structure_aligns_what_sequence_cannot() -> None:
    """Three sequences on one fold at about 40% identity, shifted against each other by
    deletions: the coordinates settle what the sequences leave open."""
    rng = np.random.default_rng(4)
    fold = _walk(rng, 90)
    keeps = [list(range(90)), [k for k in range(90) if not 20 <= k < 26],
             [k for k in range(90) if not 50 <= k < 58]]  # fmt: skip
    ancestor = rng.choice(list(AMINO), 90)
    sequences = ["".join(ancestor[k] if rng.random() < 0.4 else rng.choice(list(AMINO))
                         for k in keep) for keep in keeps]  # fmt: skip
    anchors = [fold[k] @ _rotation(rng).T + rng.normal(scale=0.5, size=(len(k), 3))
               for k in keeps]  # fmt: skip

    def right(rows: np.ndarray) -> float:
        good = total = 0
        for s in range(3):
            for t in range(s + 1, 3):
                for c in range(rows.shape[1]):
                    i, j = rows[s, c], rows[t, c]
                    if i >= 0 and j >= 0:
                        total += 1
                        good += keeps[s][i] == keeps[t][j]
        return good / max(total, 1)

    with_structure = right(msa.align(sequences, anchors=anchors))
    assert with_structure > 0.9
    assert with_structure > right(msa.align(sequences)) + 0.3


def test_anchors_must_match_their_sequence() -> None:
    with pytest.raises(ValueError, match="anchors"):
        msa.align(["ACDEFG", "ACDEFG"], anchors=[np.zeros((5, 3)), None])
