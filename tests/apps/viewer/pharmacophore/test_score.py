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
"""The fit score, and the three metrics a screen is judged by."""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.viewer.pharmacophore import model as m
from chemsuite.apps.viewer.pharmacophore import score


def _hypothesis(*features: m.Feature) -> m.Hypothesis:
    return m.Hypothesis(features=features)


def test_a_match_dead_center_scores_one() -> None:
    found = _hypothesis(
        m.Feature.make(m.DONOR, (0, 0, 0)),
        m.Feature.make(m.HYDROPHOBE, (5, 0, 0)),
    )
    assert score.fit(found, [(0, 0), (1, 1)], [0.0, 0.0]) == pytest.approx(1.0)


def test_a_feature_missed_costs_its_whole_weight() -> None:
    found = _hypothesis(
        m.Feature.make(m.DONOR, (0, 0, 0), weight=3.0),
        m.Feature.make(m.HYDROPHOBE, (5, 0, 0), weight=1.0),
    )
    assert score.fit(found, [(0, 0)], [0.0]) == pytest.approx(0.75)
    assert score.fit(found, [(1, 1)], [0.0]) == pytest.approx(0.25)
    assert score.fit(found, [], []) == 0.0


def test_the_further_off_center_the_lower_the_score() -> None:
    found = _hypothesis(m.Feature.make(m.DONOR, (0, 0, 0), tolerance=2.0))
    assert score.fit(found, [(0, 0)], [1.0]) == pytest.approx(0.5)
    assert score.fit(found, [(0, 0)], [2.0]) == pytest.approx(0.0)  # at the edge of the sphere
    assert score.fit(found, [(0, 0)], [9.0]) == pytest.approx(0.0)  # never below zero


def test_a_disabled_feature_is_nobody_s_business() -> None:
    found = _hypothesis(
        m.Feature.make(m.DONOR, (0, 0, 0)),
        m.Feature.make(m.HYDROPHOBE, (5, 0, 0), disabled=True),
    )
    assert score.fit(found, [(0, 0)], [0.0]) == pytest.approx(1.0)


def _labels(actives: int, decoys: int) -> np.ndarray:
    return np.array([1] * actives + [0] * decoys)


def test_the_metrics_at_their_ends() -> None:
    labels = _labels(20, 180)
    best = np.concatenate([np.linspace(1.0, 0.9, 20), np.linspace(0.5, 0.0, 180)])
    worst = np.concatenate([np.linspace(0.1, 0.0, 20), np.linspace(1.0, 0.2, 180)])
    assert score.roc_auc(labels, best) == pytest.approx(1.0)
    assert score.roc_auc(labels, worst) == pytest.approx(0.0)
    assert score.enrichment_factor(labels, best) == pytest.approx(10.0)  # 1 / the active share
    assert score.enrichment_factor(labels, worst) == pytest.approx(0.0)
    assert score.bedroc(labels, best) == pytest.approx(1.0, abs=1e-6)
    assert score.bedroc(labels, worst) == pytest.approx(0.0, abs=1e-6)


def test_a_coin_toss_scores_as_one() -> None:
    labels = _labels(20, 180)
    rng = np.random.default_rng(1)
    rocs, bedrocs = [], []
    for _ in range(400):
        scores = rng.random(labels.size)
        rocs.append(score.roc_auc(labels, scores))
        bedrocs.append(score.bedroc(labels, scores))
    assert float(np.mean(rocs)) == pytest.approx(0.5, abs=0.02)
    assert float(np.mean(bedrocs)) == pytest.approx(0.1, abs=0.03)  # the share of actives


def test_everything_tied_is_no_better_than_chance() -> None:
    """A hypothesis nothing matches scores every molecule 0, which must not read as a win."""
    labels = _labels(20, 180)
    scores = np.zeros(labels.size)
    assert score.roc_auc(labels, scores) == pytest.approx(0.5)
    assert score.enrichment_factor(labels, scores) == pytest.approx(0.0)


def test_what_cannot_be_measured() -> None:
    with pytest.raises(ValueError, match="as many labels as scores"):
        score.enrichment_factor([1, 0, 0], [0.5, 0.1])
    with pytest.raises(ValueError, match="both actives and decoys"):
        score.roc_auc([1, 1], [0.5, 0.1])
    with pytest.raises(ValueError, match="needs actives"):
        score.enrichment_factor([0, 0], [0.5, 0.1])
    with pytest.raises(ValueError, match="above 0 and at most 1"):
        score.enrichment_factor([1, 0], [0.5, 0.1], fraction=0.0)
    with pytest.raises(ValueError, match="alpha must be positive"):
        score.bedroc([1, 0], [0.5, 0.1], alpha=0.0)
