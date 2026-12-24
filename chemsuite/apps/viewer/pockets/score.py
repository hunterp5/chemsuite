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
"""How druggable a pocket looks: the published model, written from the papers.

**The model** is Schmidtke & Barril, *J. Med. Chem.* **53**, 5858–5867 (2010),
doi:10.1021/jm100574m — three single-descriptor logistic models feeding a fourth, eqs 1–3 with
Table 3's constants::

    drugscore = sigmoid(Z0 + A1·f1(d1) + A2·f2(d2) + A3·f3(d3))
    f1 = sigmoid(-5.141 + 6.579·d1)   d1 = mean local hydrophobic density, normalized
    f2 = sigmoid(-2.669 + 0.056·d2)   d2 = hydrophobicity score
    f3 = sigmoid(-2.445 + 2.762·d3)   d3 = polarity score, normalized

Eqs 1 and 3 are typeset in the paper as ``e^-z/(1+e^-z)``, which *decreases* in z; with every
coefficient positive and every descriptor rising with druggability, the intended form is the
ordinary logistic ``1/(1+e^-z)``, and the sub-models' published ranges confirm it. The threshold
is 0.5. It was trained on 70 druggable and 16 nondruggable cavities of the NRDD plus 354 decoys,
so it says what that training set says and no more.

**The hydrophobicity scale** is Monera et al., *J. Pept. Sci.* **1**, 319–329 (1995),
doi:10.1002/psc.310010507, Table 2's normalized sidechain column, ``(Δt_R / 7.8) × 100``: Phe 100
and Gly 0. Pro is absent from Table 2 — its melting point was not determined — and is **−46**:
Table 1's Δt_R of −2.2 would make it −28, but solving the scale out of fpocket's own reported
hydrophobicity scores over 739 pockets gives every one of the other nineteen values to the
printed precision and Pro as −46, so −46 is the value the model's constants were fitted with
(`docs/pockets/p3-review.md`).

**Two things the papers leave open** were settled by measurement against fpocket's own reported
descriptors on the benchmark set, not by guessing, and are frozen in `docs/pockets/p3-review.md`:
which residues count as polar (:data:`POLAR`), and what "normalized compared to other binding
pockets on the same protein" means (:func:`normalized`). Nothing here is read from fpocket's
source: only the numbers its runs write out (`docs/DECISIONS.md`).
"""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np

#: Monera's normalized sidechain hydrophobicity, by three-letter residue name
MONERA = {
    "PHE": 100.0,
    "ILE": 99.0,
    "LEU": 97.0,
    "TRP": 97.0,
    "VAL": 76.0,
    "MET": 74.0,
    "TYR": 63.0,
    "CYS": 49.0,
    "ALA": 41.0,
    "THR": 13.0,
    "HIS": 8.0,
    "GLY": 0.0,
    "SER": -5.0,
    "GLN": -10.0,
    "ARG": -14.0,
    "LYS": -23.0,
    "ASN": -28.0,
    "GLU": -31.0,
    "PRO": -46.0,
    "ASP": -55.0,
}

#: the residues counted as polar: the classic polar set with Trp and Tyr, which reproduces the
#: polarity score fpocket reports on every one of the benchmark's 739 pockets
POLAR = frozenset({"ARG", "ASN", "ASP", "GLN", "GLU", "HIS", "LYS", "SER", "THR", "TRP", "TYR"})

#: the fourth model's intercept and the weights of its three sub-models (Table 3)
Z0 = -6.238
WEIGHTS = (4.592, 5.717, 3.985)
#: each sub-model's own intercept and slope, in the order d1, d2, d3
SUB_MODELS = ((-5.141, 6.579), (-2.669, 0.056), (-2.445, 2.762))
#: at or above this, the model calls a pocket druggable
DRUGGABLE = 0.5


def sigmoid(z: float) -> float:
    """``1/(1+e^-z)``, worked out so that a large negative z cannot overflow."""
    if z >= 0.0:
        return float(1.0 / (1.0 + np.exp(-z)))
    taken = float(np.exp(z))
    return taken / (1.0 + taken)


def hydrophobicity(names: Iterable[str]) -> float:
    """d2: the mean of Monera's scale over the residues lining a pocket, each counted once.

    A residue the scale does not name — a nucleotide, a modified amino acid — is left out, and a
    pocket lined by none of the twenty scores 0.0.
    """
    values = [MONERA[name] for name in _upper(names) if name in MONERA]
    return float(np.mean(values)) if values else 0.0


def polarity(names: Iterable[str], polar: Iterable[str] = POLAR) -> float:
    """d3, raw: how many of a pocket's lining residues are polar (:data:`POLAR`)."""
    wanted = frozenset(_upper(polar))
    return float(sum(1 for name in _upper(names) if name in wanted))


def normalized(values: Iterable[float]) -> list[float]:
    """The values of one protein's pockets, each "normalized compared to other binding pockets
    on the same protein": min–max over them, the reading that came nearest fpocket's own scores
    (`docs/pockets/p3-review.md`).

    Pockets that all share one value — a protein with a single pocket above all — take 1.0,
    since each of them is the largest there is; nothing to normalize over takes 0.0.
    """
    taken = [float(v) for v in values]
    if not taken:
        return []
    low, high = min(taken), max(taken)
    if high <= low:
        return [1.0 if high > 0.0 else 0.0 for _ in taken]
    return [(v - low) / (high - low) for v in taken]


def drug_score(density: float, hydrophobic: float, polar: float) -> float:
    """The druggability of one pocket, from 0 to 1: its normalized mean local hydrophobic
    density, its hydrophobicity score and its normalized polarity score."""
    z = Z0
    for weight, (intercept, slope), value in zip(
        WEIGHTS, SUB_MODELS, (density, hydrophobic, polar), strict=True
    ):
        z += weight * sigmoid(intercept + slope * float(value))
    return sigmoid(z)


def _upper(names: Iterable[str]) -> list[str]:
    return [str(name).strip().upper() for name in names]
