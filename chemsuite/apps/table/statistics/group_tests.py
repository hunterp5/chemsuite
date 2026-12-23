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
"""Statistics of one number column split into groups of rows (a series, an assay run).

Every function takes *values* (float, NaN for missing) and *codes* (an int per value: the
index of its group in *labels*, or −1 to leave the row out, e.g. a blank group cell).
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np

from chemsuite.apps.table.statistics.columns import (
    OUTLIER_METHODS,
    CurveFit,
    Outliers,
    Pair,
    Summary,
    TestResult,
    effect_text,
    find_outliers,
    fit_curve,
    p_text,
    summarize,
    two_samples,
)
from chemsuite.apps.table.statistics.effect_sizes import epsilon_squared, eta_squared, omega_squared

#: key: (title, compares two chosen groups rather than all of them)
GROUP_TESTS = {
    "welch_anova": ("Welch's ANOVA + Games-Howell (all groups)", False),
    "anova": ("One-way ANOVA + Tukey HSD (all groups)", False),
    "kruskal": ("Kruskal-Wallis + Dunn (all groups)", False),
    "welch_t_groups": ("Welch t-test (two groups)", True),
    "mann_whitney_groups": ("Mann-Whitney U (two groups)", True),
}
#: The fewest values a group needs to take part in a test.
MIN_GROUP_SIZE = 2


def samples(values: np.ndarray, codes: np.ndarray, groups: int) -> list[np.ndarray]:
    """The finite values of each group, in group order."""
    values = np.asarray(values, dtype=np.float64)
    codes = np.asarray(codes, dtype=np.int64)
    ok = np.isfinite(values) & (codes >= 0)
    return [values[ok & (codes == g)] for g in range(groups)]


def summarize_groups(
    name: str, values: np.ndarray, codes: np.ndarray, labels: Sequence[str]
) -> list[Summary]:
    """One :func:`summarize` per group (rows with code −1 are left out)."""
    values = np.asarray(values, dtype=np.float64)
    codes = np.asarray(codes, dtype=np.int64)
    return [summarize(name, values[codes == g]) for g in range(len(labels))]


def find_outliers_by_group(
    values: np.ndarray,
    codes: np.ndarray,
    labels: Sequence[str],
    method: str = "iqr",
    threshold: float | None = None,
) -> Outliers:
    """:func:`find_outliers` within each group, so a series' own spread sets its fences."""
    values = np.asarray(values, dtype=np.float64)
    codes = np.asarray(codes, dtype=np.int64)
    mask = np.zeros(len(values), dtype=np.bool_)
    for g in range(len(labels)):
        member = codes == g
        mask[member] = find_outliers(values[member], method, threshold).mask
    title, _label, default = OUTLIER_METHODS[method]
    t = default if threshold is None else float(threshold)
    return Outliers(mask, f"{title}, threshold {t:g}, within each of {len(labels)} groups")


# -- curve fits ---------------------------------------------------------------------------------
def fit_by_group(
    x: np.ndarray,
    y: np.ndarray,
    codes: np.ndarray | None,
    labels: Sequence[str],
    model: str = "polynomial",
    *,
    degree: int = 1,
    x_name: str = "x",
    y_name: str = "y",
) -> list[tuple[str, CurveFit]]:
    """:func:`fit_curve` of *y* on *x* for each group, or once over every row (label "")
    when *codes* is None."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if codes is None:
        return [("", fit_curve(x, y, model, degree=degree, x_name=x_name, y_name=y_name))]
    codes = np.asarray(codes, dtype=np.int64)
    return [
        (
            label,
            fit_curve(
                x[codes == g], y[codes == g], model, degree=degree, x_name=x_name, y_name=y_name
            ),
        )
        for g, label in enumerate(labels)
    ]


def fitted_values(
    x: np.ndarray, fits: Sequence[tuple[str, CurveFit]], codes: np.ndarray | None
) -> np.ndarray:
    """Each row's value on its own group's curve (the one curve when *codes* is None); NaN
    for a row in no group, in a group that could not be fitted, or off the curve's domain."""
    x = np.asarray(x, dtype=np.float64)
    fitted = np.full(len(x), np.nan)
    for g, (_label, fit) in enumerate(fits):
        if not fit.ok:
            continue
        member = np.ones(len(x), dtype=np.bool_) if codes is None else np.asarray(codes) == g
        fitted[member] = fit.predict(x[member])
    fitted[~np.isfinite(fitted)] = np.nan
    return fitted


# -- post-hoc tests ----------------------------------------------------------------------------
def holm(p: Sequence[float]) -> np.ndarray:
    """Holm's step-down adjustment of a family of p-values (Holm 1979)."""
    p = np.asarray(p, dtype=np.float64)
    m = len(p)
    order = np.argsort(p)
    adjusted = np.empty(m)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (m - rank) * p[i]))
        adjusted[i] = running
    return adjusted


def dunn(groups: Sequence[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """Dunn's (1964) pairwise test after Kruskal-Wallis: ``(z, unadjusted two-sided p)``,
    k × k, from the groups' mean ranks over all values, with the correction for ties."""
    from scipy.stats import norm, rankdata

    sizes = np.array([len(g) for g in groups], dtype=np.float64)
    everything = np.concatenate(groups)
    n = len(everything)
    ranks = rankdata(everything)
    bounds = np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64)
    mean_ranks = np.array([ranks[bounds[i] : bounds[i + 1]].mean() for i in range(len(groups))])
    _values, ties = np.unique(everything, return_counts=True)
    tie_term = float(np.sum(ties**3 - ties)) / (12 * (n - 1))
    spread = n * (n + 1) / 12 - tie_term
    with np.errstate(divide="ignore", invalid="ignore"):
        se = np.sqrt(spread * (1 / sizes[:, None] + 1 / sizes[None, :]))
        z = (mean_ranks[:, None] - mean_ranks[None, :]) / se
    return z, 2 * norm.sf(np.abs(z))


# -- comparing groups --------------------------------------------------------------------------
def compare_groups(
    test: str,
    values: np.ndarray,
    codes: np.ndarray,
    labels: Sequence[str],
    *,
    a: str | None = None,
    b: str | None = None,
    name: str = "",
) -> TestResult:
    """Run one of :data:`GROUP_TESTS` on *values* split by *codes*; two-sided p-values.

    The two-group tests compare groups *a* and *b*; the others compare every group with at
    least :data:`MIN_GROUP_SIZE` values and follow up with each pair.
    """
    if test not in GROUP_TESTS:
        raise ValueError(f"unknown group test: {test!r}")
    groups = samples(values, codes, len(labels))
    if GROUP_TESTS[test][1]:
        return _two_groups(test, groups, list(labels), a, b)
    kept = [i for i, g in enumerate(groups) if len(g) >= MIN_GROUP_SIZE]
    lines: list[str] = []
    dropped = [labels[i] for i in range(len(labels)) if i not in kept]
    if dropped:
        lines.append(f"Left out (fewer than {MIN_GROUP_SIZE} values): {', '.join(dropped)}")
    if len(kept) < 2:
        return TestResult(False, [*lines, f"Needs 2 groups with {MIN_GROUP_SIZE}+ values."])
    names = [labels[i] for i in kept]
    chosen = [groups[i] for i in kept]
    if test == "kruskal":
        return _kruskal(chosen, names, lines, name)
    return _anova(test, chosen, names, lines, name)


def _two_groups(
    test: str, groups: list[np.ndarray], labels: list[str], a: str | None, b: str | None
) -> TestResult:
    if a not in labels or b not in labels:
        return TestResult(False, ["Choose two groups."])
    if a == b:
        return TestResult(False, ["Choose two different groups."])
    fa, fb = groups[labels.index(a)], groups[labels.index(b)]
    minimum = 2 if test == "welch_t_groups" else 1
    if len(fa) < minimum or len(fb) < minimum:
        return TestResult(False, [f"Each group needs at least {minimum} number(s)."])
    kind = "welch_t" if test == "welch_t_groups" else "mann_whitney"
    stat, p, effect, lines = two_samples(kind, fa, fb, a, b)
    return TestResult(True, lines, stat, p, effect)


def _group_lines(groups: list[np.ndarray], names: list[str], *, medians: bool) -> list[str]:
    lines = []
    for label, g in zip(names, groups, strict=True):
        if medians:
            q1, median, q3 = np.percentile(g, [25, 50, 75])
            lines.append(f"  {label}: n = {len(g):,}, median {median:.4g} (IQR {q1:.4g}–{q3:.4g})")
        else:
            lines.append(f"  {label}: n = {len(g):,}, mean {g.mean():.4g}, SD {g.std(ddof=1):.4g}")
    return lines


def _anova(
    test: str, groups: list[np.ndarray], names: list[str], lines: list[str], name: str
) -> TestResult:
    from scipy import stats

    welch = test == "welch_anova"
    if any(float(np.var(g)) == 0 for g in groups) and welch:
        return TestResult(False, [*lines, "Welch's ANOVA needs spread within every group."])
    result = stats.f_oneway(*groups, equal_var=not welch)
    stat, p = float(result.statistic), float(result.pvalue)
    n = sum(len(g) for g in groups)
    title = "Welch's ANOVA" if welch else "One-way ANOVA"
    effect = eta_squared(groups)
    lines += [
        f"{title}{f' of {name}' if name else ''} across {len(groups)} groups (n = {n:,})",
        *_group_lines(groups, names, medians=False),
        f"F = {stat:.4g}, {p_text(p)}",
        effect_text("η²", effect, "eta"),
    ]
    if not welch:
        lines.append(effect_text("ω²", omega_squared(groups), "eta"))
    post = stats.tukey_hsd(*groups, equal_var=not welch)
    ci = post.confidence_interval(0.95)
    pairs = tuple(
        Pair(
            names[i],
            names[j],
            float(post.statistic[i, j]),
            float(ci.low[i, j]),
            float(ci.high[i, j]),
            float(post.pvalue[i, j]),
        )
        for i in range(len(groups))
        for j in range(i + 1, len(groups))
    )
    lines.append(f"Pairs: {'Games-Howell' if welch else 'Tukey HSD'}, p adjusted for {len(pairs)}")
    return TestResult(True, lines, stat, p, effect, pairs)


def _kruskal(groups: list[np.ndarray], names: list[str], lines: list[str], name: str) -> TestResult:
    from scipy import stats

    everything = np.concatenate(groups)
    if np.ptp(everything) == 0:
        return TestResult(False, [*lines, "Every value is the same."])
    result = stats.kruskal(*groups)
    stat, p = float(result.statistic), float(result.pvalue)
    effect = epsilon_squared(stat, len(everything))
    lines += [
        f"Kruskal-Wallis{f' of {name}' if name else ''} across {len(groups)} groups "
        f"(n = {len(everything):,})",
        *_group_lines(groups, names, medians=True),
        f"H = {stat:.4g}, {p_text(p)}",
        effect_text("ε²", effect, "eta"),
    ]
    _z, raw = dunn(groups)
    index = [(i, j) for i in range(len(groups)) for j in range(i + 1, len(groups))]
    adjusted = holm([raw[i, j] for i, j in index])
    pairs = tuple(
        Pair(
            names[i],
            names[j],
            float(np.median(groups[i]) - np.median(groups[j])),
            math.nan,
            math.nan,
            float(q),
        )
        for (i, j), q in zip(index, adjusted, strict=True)
    )
    lines.append(f"Pairs: Dunn, p adjusted by Holm for {len(pairs)}")
    return TestResult(True, lines, stat, p, effect, pairs, "Median difference")
