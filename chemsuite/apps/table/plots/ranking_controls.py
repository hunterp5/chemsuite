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
"""The Ranking Curves kind's own controls: which compounds count as active, and which end of a
score is the good one.

A text column says a compound is active by its value ("Active", "Yes"); a number column by a
cutoff, at least or at most it. The row for the one is hidden while the other is chosen
(``kind_rows._ranking_rows``).
"""

from __future__ import annotations

from dataclasses import dataclass

from PySide6.QtWidgets import QComboBox, QDoubleSpinBox, QWidget

from chemsuite.apps.table.plotdata.ranking import BEST, CURVES, MAX_SCORES, TESTS
from chemsuite.ui.widgets.flow_layout import compact

from .scale_controls import side_by_side


@dataclass(frozen=True)
class RankingControls:
    ranking: QComboBox  # which curve is drawn
    actives: QComboBox  # the column that says which compounds are active
    active_value: QComboBox  # a text column's value meaning active
    cutoff_row: QWidget  # a number column's test and cutoff, side by side
    active_test: QComboBox
    active_cutoff: QDoubleSpinBox
    best_scores: QComboBox

    @property
    def combos(self) -> tuple[QComboBox, ...]:
        return (self.ranking, self.actives, self.active_value, self.active_test, self.best_scores)


def make_ranking_controls() -> RankingControls:
    ranking, actives = QComboBox(), QComboBox()
    active_value, active_test, best_scores = QComboBox(), QComboBox(), QComboBox()
    for combo, choices in ((ranking, CURVES), (active_test, TESTS), (best_scores, BEST)):
        for key, title in choices.items():
            combo.addItem(title, key)
    ranking.setToolTip(
        "ROC: the share of inactives passed against the share of actives found. "
        "Precision-Recall: how many of the compounds taken are active, which suits a set with few "
        "actives. Enrichment: the actives found as the ranked list is worked down"
    )
    actives.setToolTip("The column that says which compounds are active")
    active_value.setEditable(True)
    active_value.setToolTip("The value that means active; the other values are inactive")
    active_cutoff = QDoubleSpinBox()
    active_cutoff.setRange(-1e9, 1e9)
    active_cutoff.setDecimals(3)
    active_cutoff.setToolTip("Compounds on this side of the cutoff are the actives")
    best_scores.setToolTip(
        "Which end of a score is the good one: High for a probability or a similarity, Low for a "
        "docking score or an IC50"
    )
    compact(ranking, actives, active_value, best_scores, chars=16)
    cutoff_row = side_by_side(active_test, active_cutoff)
    return RankingControls(
        ranking, actives, active_value, cutoff_row, active_test, active_cutoff, best_scores
    )


SCORES_TIP = (
    f"The score columns ranked, a curve each (up to {MAX_SCORES}); every curve is drawn over the "
    "compounds that have an activity and a value in all of them"
)
