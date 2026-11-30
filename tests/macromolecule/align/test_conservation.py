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
"""Column conservation: conserved over variable, gaps discounted, near-copies weighed less."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.macromolecule.align import conservation, matrices


def test_a_conserved_rare_residue_outranks_a_mixed_column() -> None:
    rows = ["WAK", "WVR", "WLD", "WIE"]
    found = conservation.scores(rows)
    assert found[0] > 0.8
    assert found[0] > found[1]
    assert found[0] > found[2]
    assert ((found >= 0) & (found <= 1)).all()


def test_gaps_discount_a_column_and_an_all_gap_column_scores_zero() -> None:
    found = conservation.scores(["WW-", "WW-", "W--", "W--"], weights=np.ones(4))
    assert found[1] == pytest.approx(found[0] * 0.5, rel=1e-4)
    assert found[2] == 0.0


def test_a_column_like_the_background_scores_near_zero() -> None:
    background = matrices.background()
    letters = matrices.matrix().letters[:20]
    # 1,000 rows drawn in background proportions, equally weighted
    counts = np.round(background / background.sum() * 1000).astype(int)
    rows = [ch for ch, k in zip(letters, counts, strict=True) for _ in range(k)]
    found = conservation.scores(rows, weights=np.ones(len(rows)))
    assert found[0] < 0.01


def test_near_copies_share_their_weight() -> None:
    codes = conservation._codes(["ACDE", "ACDE", "ACDE", "WKLM"])
    weights = conservation.henikoff_weights(codes)
    assert weights.sum() == pytest.approx(1.0)
    assert weights[3] == pytest.approx(3 * weights[0])


def test_rows_of_different_lengths_are_refused() -> None:
    with pytest.raises(ValueError, match="one length"):
        conservation.scores(["AC", "A"])
    assert conservation.scores([]).shape == (0,)
