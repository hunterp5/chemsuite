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
"""ROC, precision-recall and enrichment curves (``plotdata/ranking.py``).

The curves and their metrics are checked against scikit-learn, which the app does not use to
draw them.
"""

from __future__ import annotations

import numpy as np
import pytest

from chemsuite.apps.table.plotdata.ranking import (
    CURVES,
    TESTS,
    active_mask,
    average_precision,
    curve,
)


@pytest.fixture
def sample():
    """200 compounds, 30% of them active, with a score that ranks them rather well."""
    rng = np.random.default_rng(3)
    n = 200
    labels = (rng.random(n) < 0.3).astype(int)
    return np.arange(n), rng.normal(labels * 1.5, 1.0), labels


def test_a_roc_curve_and_its_auc_match_scikit_learn(sample) -> None:
    from sklearn.metrics import roc_auc_score, roc_curve

    oids, scores, labels = sample
    drawn = curve("Score", oids, scores, labels, "roc")
    fpr, tpr, _ = roc_curve(labels, scores, drop_intermediate=False)
    assert drawn.x == pytest.approx(fpr) and drawn.y == pytest.approx(tpr)
    assert drawn.scores["roc_auc"] == pytest.approx(roc_auc_score(labels, scores))


def test_average_precision_matches_scikit_learn(sample) -> None:
    from sklearn.metrics import average_precision_score

    oids, scores, labels = sample
    drawn = curve("Score", oids, scores, labels, "pr")
    expected = average_precision_score(labels, scores)
    assert drawn.scores["average_precision"] == pytest.approx(expected)


def test_an_enrichment_curve_runs_from_nothing_to_everything(sample) -> None:
    oids, scores, labels = sample
    drawn = curve("Score", oids, scores, labels, "enrichment")
    assert (drawn.x[0], drawn.y[0]) == (0.0, 0.0)
    assert (drawn.x[-1], drawn.y[-1]) == (1.0, 1.0)
    assert (np.diff(drawn.x) > 0).all() and (np.diff(drawn.y) >= 0).all()
    assert drawn.scores["ef0.01"] > 1.0  # better than picking at random
    assert set(CURVES) == {"roc", "pr", "enrichment"}


def test_a_low_score_can_be_the_good_one(sample) -> None:
    oids, scores, labels = sample
    high = curve("Score", oids, scores, labels, "roc", "high")
    low = curve("Score", oids, -scores, labels, "roc", "low")
    assert low.scores["roc_auc"] == pytest.approx(high.scores["roc_auc"])
    assert low.oids.tolist() == high.oids.tolist()


def test_compounds_of_equal_score_move_as_one_step(sample) -> None:
    oids, scores, labels = sample
    tied = np.where(scores > 0, 1.0, 0.0)  # only two distinct scores
    drawn = curve("Score", oids, tied, labels, "roc")
    assert len(drawn.x) == 3  # the origin and one step per distinct score
    shuffled = np.random.default_rng(1).permutation(len(oids))
    again = curve("Score", oids[shuffled], tied[shuffled], labels[shuffled], "roc")
    assert again.x == pytest.approx(drawn.x) and again.y == pytest.approx(drawn.y)
    assert again.scores["roc_auc"] == pytest.approx(drawn.scores["roc_auc"])


def test_a_set_of_one_class_gets_a_curve_but_no_metrics() -> None:
    drawn = curve("Score", np.arange(4), np.array([4.0, 3, 2, 1]), np.ones(4, dtype=int), "roc")
    assert drawn.scores == {}
    assert drawn.actives == 4


def test_a_curve_point_names_the_compounds_ranked_in_its_step() -> None:
    oids = np.array([10, 11, 12, 13])
    scores = np.array([9.0, 9.0, 5.0, 1.0])
    labels = np.array([1, 0, 1, 0])
    drawn = curve("Score", oids, scores, labels, "roc")
    assert drawn.oids.tolist() == [11, 10, 12, 13]  # the inactive first within the tie
    assert drawn.rows_at(np.array([1])).tolist() == [10, 11]  # the tie moves as one step
    assert drawn.rows_at(np.array([2])).tolist() == [12]
    assert drawn.rows_at(np.array([0])).tolist() == []  # the origin stands for no compound


def test_a_cutoff_says_which_compounds_a_number_column_calls_active() -> None:
    values = np.array([5.0, 6.0, np.nan, 7.0])
    assert active_mask(values, 6.0).tolist() == [False, True, False, True]
    assert active_mask(values, 6.0, "at_most").tolist() == [True, True, False, False]
    assert set(TESTS) == {"at_least", "at_most"}


def test_an_unknown_curve_a_test_or_a_best_end_is_refused() -> None:
    oids, scores, labels = np.arange(2), np.array([1.0, 2.0]), np.array([0, 1])
    with pytest.raises(ValueError, match="unknown ranking curve"):
        curve("Score", oids, scores, labels, "gain")
    with pytest.raises(ValueError, match="unknown best end"):
        curve("Score", oids, scores, labels, "roc", "middling")
    with pytest.raises(ValueError, match="unknown activity test"):
        active_mask(scores, 1.0, "near")


def test_average_precision_of_a_single_point_is_not_a_number() -> None:
    assert np.isnan(average_precision(np.array([0.0]), np.array([1.0])))
