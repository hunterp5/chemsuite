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
"""How good a match is, and how well a hypothesis sorts actives from decoys.

:func:`fit` is **chemsuite's own score**, defined here and nowhere else. Phase's survival score
could not be verified from its paper and LigandScout's is not published, so neither is copied or
imitated:

    Each matched feature earns its weight times how centered it is, ``1 - distance / tolerance``.
    The score is what the matched features earn over what **every enabled feature** of the
    hypothesis could have earned, so a feature left unmatched costs its whole weight. It runs from
    0 to 1, and 1 means every feature was matched dead center.

A direction is a **constraint and not a gradient**: the matcher rejects a pose whose aligned
direction lies outside a feature's angle and does not grade the ones inside it, because a
receptor-derived direction points at the partner while a ligand's own points along its lone pair,
so even the crystal pose meets it at an angle. Grading that angle would score the pose that made
the hypothesis below 1.

That makes the score comparable between poses of one ligand and between ligands against one
hypothesis, and **not** comparable between hypotheses of different sizes — the same as every other
engine's, and said so in the user guide.

The three screening metrics are the standard ones, in numpy so the engine stays free of
scikit-learn: ROC-AUC, the enrichment factor at a fraction of the ranked list, and BEDROC
(Truchon & Bayly, *JCIM* 2007, 47, 488), whose α = 20 weights roughly the first 8% of the list.
Scores are "higher is better" throughout, and a molecule that did not match at all scores 0.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from .model import Hypothesis

#: BEDROC's default α: the early part of the list it rewards (Truchon & Bayly 2007)
ALPHA = 20.0


def fit(
    hypothesis: Hypothesis,
    pairs: Sequence[tuple[int, int]],
    distances: Sequence[float],
) -> float:
    """The fit score of a match: *pairs* are (hypothesis feature, probe feature) by index into
    :attr:`~.model.Hypothesis.enabled`, and *distances* how far each matched probe feature sits
    from its feature's center, in Å."""
    enabled = hypothesis.enabled
    possible = sum(feature.weight for feature in enabled)
    if possible <= 0.0:
        return 0.0
    earned = 0.0
    for (target, _probe), distance in zip(pairs, distances, strict=True):
        feature = enabled[target]
        earned += feature.weight * max(0.0, 1.0 - float(distance) / feature.tolerance)
    return float(np.clip(earned / possible, 0.0, 1.0))


def ranked(labels: Sequence[int] | np.ndarray, scores: Sequence[float] | np.ndarray) -> np.ndarray:
    """The labels in score order, best first, ties broken by putting the decoys first so a
    metric is never flattered by an arbitrary order."""
    labels = np.asarray(labels, int)
    scores = np.asarray(scores, float)
    if labels.shape != scores.shape:
        raise ValueError("as many labels as scores")
    order = np.lexsort((labels, -scores))
    return labels[order]


def roc_auc(labels: Sequence[int] | np.ndarray, scores: Sequence[float] | np.ndarray) -> float:
    """The area under the ROC curve: the chance a random active outranks a random decoy, ties
    counting half."""
    labels = np.asarray(labels, int)
    scores = np.asarray(scores, float)
    actives, decoys = scores[labels == 1], scores[labels == 0]
    if not actives.size or not decoys.size:
        raise ValueError("ROC-AUC needs both actives and decoys")
    order = np.argsort(scores, kind="stable")
    rank = np.empty(scores.size, float)
    sorted_scores = scores[order]
    start = 0
    while start < sorted_scores.size:  # average the ranks of a run of equal scores
        stop = start + int(np.searchsorted(sorted_scores[start:], sorted_scores[start], "right"))
        rank[order[start:stop]] = 0.5 * (start + stop + 1)
        start = stop
    total = rank[labels == 1].sum()
    return float((total - actives.size * (actives.size + 1) / 2) / (actives.size * decoys.size))


def enrichment_factor(
    labels: Sequence[int] | np.ndarray,
    scores: Sequence[float] | np.ndarray,
    fraction: float = 0.01,
) -> float:
    """How many times more actives the top *fraction* of the ranking holds than chance would
    give. EF1% is ``fraction=0.01``."""
    if not 0.0 < fraction <= 1.0:
        raise ValueError("a fraction of the list must be above 0 and at most 1")
    order = ranked(labels, scores)
    actives = int(order.sum())
    if not actives:
        raise ValueError("an enrichment factor needs actives")
    top = max(1, int(round(order.size * fraction)))
    return float((order[:top].sum() / top) / (actives / order.size))


def bedroc(
    labels: Sequence[int] | np.ndarray,
    scores: Sequence[float] | np.ndarray,
    alpha: float = ALPHA,
) -> float:
    """BEDROC (Truchon & Bayly, *JCIM* 2007, 47, 488): ROC with the early part of the ranking
    weighted, 1 for every active first and 0 for every active last."""
    if alpha <= 0.0:
        raise ValueError("BEDROC's alpha must be positive")
    order = ranked(labels, scores)
    n = order.size
    actives = int(order.sum())
    if not actives or actives == n:
        raise ValueError("BEDROC needs both actives and decoys")
    ratio = actives / n
    places = (np.flatnonzero(order == 1) + 1) / n
    # Truchon & Bayly's eq. 36: the actives' exponentially weighted sum against what a random
    # ranking would give (the RIE), then scaled so that best is 1 and worst is 0
    observed = float(np.exp(-alpha * places).sum())
    random = ratio * (1.0 - np.exp(-alpha)) / (np.exp(alpha / n) - 1.0)
    rie = observed / random
    half = alpha / 2.0
    scale = ratio * np.sinh(half) / (np.cosh(half) - np.cosh(half - alpha * ratio))
    return float(rie * scale + 1.0 / (1.0 - np.exp(alpha * (1.0 - ratio))))
