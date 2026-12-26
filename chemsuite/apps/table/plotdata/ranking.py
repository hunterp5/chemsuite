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
"""How well a score ranks the actives first: ROC, precision-recall and enrichment curves.

One score column makes one curve. The compounds are ranked best first, and **compounds of equal
score move as one step**, so the arbitrary order of a tie can neither flatter nor spoil a curve;
within a tie the inactives are counted first, as :mod:`chemsuite.chem.pharmacophore.score` does,
so no metric is flattered by the order either.

- **ROC**: the share of inactives passed (X) against the share of actives found (Y). The diagonal
  is what picking at random gives.
- **Precision-Recall**: the share of actives found (X) against how many of the compounds taken so
  far are active (Y). Chance is the share of actives in the set.
- **Enrichment**: the share of the ranked list taken (X) against the share of actives found (Y),
  the accumulation curve of virtual screening.

ROC-AUC, the enrichment factors and BEDROC are :mod:`chemsuite.chem.pharmacophore.score`'s, the
same numbers the pharmacophore benchmark reports; average precision is defined here, as the
recall-weighted mean of the precision at each step.

Qt-free; ``plots/ranking.py`` draws it.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from chemsuite.chem.pharmacophore.score import bedroc, enrichment_factor, roc_auc

#: what is drawn against what: key -> title
CURVES = {"roc": "ROC", "pr": "Precision-Recall", "enrichment": "Enrichment"}
#: when a number column says a compound is active: key -> (title, tooltip phrase)
TESTS = {"at_least": "At least", "at_most": "At most"}
#: which end of a score is the good one: key -> title
BEST = {"high": "High", "low": "Low"}
#: the most score columns drawn at once
MAX_SCORES = 8
#: the enrichment factors reported, as shares of the ranked list
FACTORS = (0.01, 0.05)


def active_mask(values: np.ndarray, cutoff: float, test: str = "at_least") -> np.ndarray:
    """Which rows a number column calls active; NaN is neither active nor inactive."""
    if test not in TESTS:
        raise ValueError(f"unknown activity test {test!r}")
    with np.errstate(invalid="ignore"):
        if test == "at_least":
            return values >= cutoff
        return values <= cutoff


@dataclass(frozen=True)
class Curve:
    """One score column's curve, with the compounds in the order it ranks them."""

    name: str
    oids: np.ndarray  # ranked, best first
    labels: np.ndarray  # 1 for an active, 0 for an inactive, in that order
    x: np.ndarray  # the curve's points, the origin first
    y: np.ndarray
    upto: np.ndarray  # ranked rows covered by each point (the origin covers none)
    scores: dict[str, float] = field(default_factory=dict)

    @property
    def actives(self) -> int:
        return int(self.labels.sum())

    def rows_at(self, points: np.ndarray) -> np.ndarray:
        """The compounds the curve's *points* stand for: those ranked within their steps."""
        found: list[np.ndarray] = []
        for i in np.atleast_1d(points):
            i = int(i)
            if 0 < i < len(self.upto):
                found.append(self.oids[self.upto[i - 1] : self.upto[i]])
        if not found:
            return np.empty(0, dtype=np.int64)
        return np.unique(np.concatenate(found))


def _ranked(oids: np.ndarray, scores: np.ndarray, labels: np.ndarray, best: str) -> tuple:
    """The compounds best first, the inactives first within a tie: their oids, labels and scores
    in that order, and where each run of equal scores ends."""
    if best not in BEST:
        raise ValueError(f"unknown best end {best!r}")
    ordered = scores if best == "low" else -scores
    order = np.lexsort((labels, ordered))
    ranked_scores = scores[order]
    # a step for each distinct score: the last place of every run of equal scores
    changes = np.flatnonzero(np.diff(ranked_scores)) + 1
    ends = np.append(changes, len(order)) if len(order) else np.empty(0, dtype=np.int64)
    return oids[order], labels[order], ranked_scores, ends.astype(np.int64)


def _curve_points(labels: np.ndarray, ends: np.ndarray, kind: str) -> tuple[np.ndarray, ...]:
    """``(x, y)`` at the origin and after each step, for *kind*."""
    if kind not in CURVES:
        raise ValueError(f"unknown ranking curve {kind!r}")
    found = np.concatenate([[0], np.cumsum(labels)[ends - 1]]) if len(ends) else np.zeros(1)
    taken = np.concatenate([[0], ends]) if len(ends) else np.zeros(1)
    actives, n = float(labels.sum()), float(len(labels))
    passed = taken - found  # inactives taken so far
    inactives = n - actives
    if kind == "roc":
        return passed / max(inactives, 1.0), found / max(actives, 1.0)
    if kind == "enrichment":
        return taken / max(n, 1.0), found / max(actives, 1.0)
    recall = found / max(actives, 1.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        precision = np.where(taken > 0, found / np.maximum(taken, 1.0), np.nan)
    precision[0] = precision[1] if len(precision) > 1 else 1.0  # the first step's, at recall 0
    return recall, precision


def average_precision(recall: np.ndarray, precision: np.ndarray) -> float:
    """The recall-weighted mean of the precision over the curve's steps."""
    if len(recall) < 2:
        return float("nan")
    return float(np.sum(np.diff(recall) * precision[1:]))


def _metrics(
    labels: np.ndarray, scores: np.ndarray, best: str, ends: np.ndarray
) -> dict[str, float]:
    """ROC-AUC, average precision, the enrichment factors and BEDROC of one ranking.

    Average precision is taken over the tie-grouped steps (*ends*), so compounds of equal score
    count once, as they do on the curve itself.
    """
    signed = scores if best == "high" else -scores
    recall, precision = _curve_points(labels, ends, "pr")
    found = {
        "roc_auc": roc_auc(labels, signed),
        "average_precision": average_precision(recall, precision),
        "bedroc": bedroc(labels, signed),
    }
    for fraction in FACTORS:
        found[f"ef{fraction:g}"] = enrichment_factor(labels, signed, fraction)
    return found


def curve(
    name: str,
    oids: np.ndarray,
    scores: np.ndarray,
    labels: np.ndarray,
    kind: str = "roc",
    best: str = "high",
) -> Curve:
    """One score column's *kind* curve over the rows given (every row needs a score and a label).

    The metrics are left empty when the set holds only actives or only inactives, which no
    ranking metric is defined for.
    """
    ranked_oids, ranked_labels, ranked_scores, ends = _ranked(oids, scores, labels, best)
    x, y = _curve_points(ranked_labels, ends, kind)
    upto = (
        np.concatenate([[0], ends]).astype(np.int64) if len(ends) else np.zeros(1, dtype=np.int64)
    )
    found: dict[str, float] = {}
    actives = int(ranked_labels.sum())
    if actives and actives < len(ranked_labels):
        found = _metrics(ranked_labels, ranked_scores, best, ends)
    return Curve(name, ranked_oids, ranked_labels, x, y, upto, found)
