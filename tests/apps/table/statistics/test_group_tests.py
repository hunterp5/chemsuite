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

import math

import numpy as np
import pytest
from scipy import stats

from chemsuite.apps.table.statistics.columns import fit_curve
from chemsuite.apps.table.statistics.effect_sizes import (
    cliffs_delta,
    cohens_d,
    epsilon_squared,
    eta_squared,
    hedges_g,
    magnitude,
    omega_squared,
)
from chemsuite.apps.table.statistics.group_tests import (
    compare_groups,
    dunn,
    find_outliers_by_group,
    fit_by_group,
    fitted_values,
    holm,
    summarize_groups,
)

#: Four small groups with ties (3.0, 4.0 and 4.4 repeat).
TIED = (
    [2.9, 3.0, 2.5, 2.6, 3.2],
    [3.8, 2.7, 4.0, 2.4],
    [2.8, 3.4, 3.7, 2.2, 2.0],
    [4.1, 4.4, 3.0, 4.0, 4.4, 3.9],
)


def _flat(groups):
    values = np.concatenate([np.asarray(g, dtype=float) for g in groups])
    codes = np.concatenate([np.full(len(g), i) for i, g in enumerate(groups)])
    return values, codes


# -- effect sizes ------------------------------------------------------------------------------
def test_hedges_g_by_hand() -> None:
    # Means 2 and 5, both SDs 1: d = -3; J = 1 - 3 / (4·6 - 9) = 0.8.
    assert hedges_g(np.array([1.0, 2, 3]), np.array([4.0, 5, 6])) == pytest.approx(-2.4)
    assert math.isnan(hedges_g(np.array([1.0]), np.array([2.0, 3])))
    assert math.isnan(hedges_g(np.array([1.0, 1]), np.array([1.0, 1])))


def test_cohens_d_and_cliffs_delta_by_hand() -> None:
    assert cohens_d(np.array([1.0, 2, 3]), mu=0) == pytest.approx(2.0)
    # a > b once, a < b six times, two ties: (1 - 6) / 9.
    a, b = np.array([1.0, 2, 3]), np.array([2.0, 3, 4])
    u = stats.mannwhitneyu(a, b).statistic
    assert cliffs_delta(u, 3, 3) == pytest.approx(-5 / 9)


def test_variance_shares_by_hand() -> None:
    groups = [np.array([1.0, 2, 3]), np.array([4.0, 5, 6])]
    # SSb = 13.5, SSw = 4, MSw = 1.
    assert eta_squared(groups) == pytest.approx(13.5 / 17.5)
    assert omega_squared(groups) == pytest.approx(12.5 / 18.5)
    assert epsilon_squared(3.0, 7) == pytest.approx(0.5)


def test_magnitude_bands() -> None:
    assert magnitude("d", -0.85) == "large"
    assert magnitude("d", 0.3) == "small"
    assert magnitude("delta", 0.1) == "negligible"
    assert magnitude("eta", 0.07) == "medium"
    assert magnitude("d", math.nan) == ""


# -- post-hoc ----------------------------------------------------------------------------------
def test_holm_by_hand() -> None:
    # Sorted 0.01, 0.03, 0.04 → ×3, ×2, ×1 = 0.03, 0.06, 0.04 → running max 0.03, 0.06, 0.06.
    assert holm([0.01, 0.04, 0.03]).tolist() == pytest.approx([0.03, 0.06, 0.06])


def test_dunn_matches_scikit_posthocs() -> None:
    """Reference values from scikit-posthocs 0.18.0 (``posthoc_dunn``, SciPy 1.18.1), run once
    outside chemsuite; it is not a dependency."""
    _z, p = dunn([np.array(g) for g in TIED])
    assert p[0, 1] == pytest.approx(0.5490929793, abs=1e-9)
    assert p[0, 3] == pytest.approx(0.0135654561, abs=1e-9)
    assert p[2, 3] == pytest.approx(0.0090993396, abs=1e-9)
    values, codes = _flat(TIED)
    result = compare_groups("kruskal", values, codes, ["a", "b", "c", "d"])
    adjusted = {(pair.a, pair.b): pair.p for pair in result.pairs}
    # posthoc_dunn(p_adjust="holm")
    assert adjusted[("a", "d")] == pytest.approx(0.0678272805, abs=1e-9)
    assert adjusted[("b", "d")] == pytest.approx(0.3617463174, abs=1e-9)
    assert adjusted[("c", "d")] == pytest.approx(0.0545960379, abs=1e-9)
    assert adjusted[("a", "b")] == 1.0
    assert result.pair_measure == "Median difference"


# -- comparing groups --------------------------------------------------------------------------
@pytest.mark.parametrize("test, welch", [("anova", False), ("welch_anova", True)])
def test_anova_and_its_post_hoc_match_scipy(test, welch) -> None:
    values, codes = _flat(TIED)
    result = compare_groups(test, values, codes, ["a", "b", "c", "d"], name="pIC50")
    groups = [np.array(g) for g in TIED]
    expected = stats.f_oneway(*groups, equal_var=not welch)
    assert result.ok and result.p_value == pytest.approx(expected.pvalue)
    post = stats.tukey_hsd(*groups, equal_var=not welch)
    first = result.pairs[0]
    assert (first.a, first.b) == ("a", "b")
    assert first.difference == pytest.approx(np.mean(TIED[0]) - np.mean(TIED[1]))
    assert first.p == pytest.approx(post.pvalue[0, 1])
    assert first.low == pytest.approx(post.confidence_interval(0.95).low[0, 1])
    assert len(result.pairs) == 6
    assert result.effect == pytest.approx(eta_squared(groups))
    assert ("ω²" in result.report()) is not welch


def test_kruskal_matches_scipy() -> None:
    values, codes = _flat(TIED)
    result = compare_groups("kruskal", values, codes, ["a", "b", "c", "d"])
    expected = stats.kruskal(*TIED)
    assert result.statistic == pytest.approx(expected.statistic)
    assert result.effect == pytest.approx(expected.statistic / 19)


def test_two_groups_compare_the_chosen_pair() -> None:
    values, codes = _flat(TIED)
    labels = ["a", "b", "c", "d"]
    result = compare_groups("welch_t_groups", values, codes, labels, a="a", b="d")
    expected = stats.ttest_ind(TIED[0], TIED[3], equal_var=False)
    assert result.p_value == pytest.approx(expected.pvalue)
    assert "95% CI" in result.report() and "Hedges' g" in result.report()
    result = compare_groups("mann_whitney_groups", values, codes, labels, a="a", b="d")
    assert "Cliff's δ" in result.report()
    assert not compare_groups("welch_t_groups", values, codes, labels, a="a", b="a").ok
    assert not compare_groups("welch_t_groups", values, codes, labels, a="a").ok


def test_blank_codes_and_small_groups_are_left_out() -> None:
    values = np.array([1.0, 2, 3, 4, 5, 6, 100, 7, np.nan])
    codes = np.array([0, 0, 0, 1, 1, 1, -1, 2, 2])
    result = compare_groups("anova", values, codes, ["A", "B", "C"])
    assert result.ok and "Left out (fewer than 2 values): C" in result.report()
    assert result.p_value == pytest.approx(stats.f_oneway([1, 2, 3], [4, 5, 6]).pvalue)
    lone = compare_groups("anova", values, np.where(codes == 1, 0, codes), ["A", "B", "C"])
    assert not lone.ok


def test_summaries_and_outliers_per_group() -> None:
    values = np.array([1.0, 1.1, 0.9, 1.0, 5.0, 50.0, 51, 49, 50.5, 49.5])
    codes = np.array([0, 0, 0, 0, 0, 1, 1, 1, 1, 1])
    summaries = summarize_groups("x", values, codes, ["low", "high"])
    assert [s.n for s in summaries] == [5, 5]
    assert summaries[1].median == 50
    # Pooled, 5.0 sits inside the spread; within its own group it is far out.
    found = find_outliers_by_group(values, codes, ["low", "high"], "iqr")
    assert np.flatnonzero(found.mask).tolist() == [4]
    assert "within each of 2 groups" in found.description


def test_curves_fit_each_group_on_its_own() -> None:
    x = np.array([1.0, 2, 3, 4, 1, 2, 3, 4, 5, 9])
    y = np.array([2.0, 4, 6, 8, 10, 8, 6, 4, 2, 1])
    codes = np.array([0, 0, 0, 0, 1, 1, 1, 1, 1, -1])
    fits = fit_by_group(x, y, codes, ["up", "down"], "polynomial", x_name="cLogP")
    assert [label for label, _fit in fits] == ["up", "down"]
    assert fits[0][1].coefficients == pytest.approx(fit_curve(x[:4], y[:4]).coefficients)
    assert fits[1][1].coefficients == pytest.approx((-2.0, 12.0))
    assert "cLogP" in fits[0][1].equation
    fitted = fitted_values(x, fits, codes)
    assert fitted[:9] == pytest.approx(y[:9])
    assert math.isnan(fitted[9]), "a row in no group gets no value"
    (whole,) = fit_by_group(x, y, None, [], "polynomial")
    assert whole[0] == "" and whole[1].n == 10


def test_fitted_values_leave_unfittable_groups_blank() -> None:
    x = np.array([1.0, 2, 3, 4, -1.0, 2.0])
    y = np.array([1.0, 2, 3, 4, 1.0, 2.0])
    codes = np.array([0, 0, 0, 0, 1, 1])
    fits = fit_by_group(x, y, codes, ["a", "b"], "logx")
    assert fits[0][1].ok and not fits[1][1].ok
    fitted = fitted_values(x, fits, codes)
    assert np.isfinite(fitted[:4]).all() and np.isnan(fitted[4:]).all()
