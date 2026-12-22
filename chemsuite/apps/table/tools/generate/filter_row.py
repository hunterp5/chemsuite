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
"""The diversity filter's rows: the one REINVENT offers, and the settings it alone reads.

A diversity filter is what stops a campaign settling on one scaffold. REINVENT has five, and
they do not take the same settings — ``PenalizeSameSmiles`` reads neither the bucket nor the
threshold the other four live by, and three of them read one number nobody else does
(``runmodes/RL/validation.py``'s ``SectionDiversityFilter``). So the rows a chemist sees are
only the ones the chosen filter will act on; a setting that would be written and ignored is
worse than one that is absent, because it looks as though it did something.
"""

from __future__ import annotations

from PySide6.QtCore import QObject, Signal
from PySide6.QtWidgets import QComboBox, QDoubleSpinBox, QSpinBox

from chemsuite.apps.table.generate.stage import BUCKETED, FILTERS, PENALTY_FUNCTIONS, LearnOptions
from chemsuite.ui.widgets.dialogs import Section, Segmented

#: what each of REINVENT's filters is called in the dialog
TITLES = {
    "": "None",
    "IdenticalMurckoScaffold": "Murcko scaffold",
    "IdenticalTopologicalScaffold": "Topological scaffold",
    "ScaffoldSimilarity": "Similar scaffold",
    "PenalizeSameSmiles": "Repeated molecule",
    "BitBirchDiversityFilter": "Clustered (BitBIRCH)",
}
FILTER_HELP = (
    "Stops a run settling on one scaffold: once this many molecules of a scaffold have scored "
    "above the threshold, further ones score 0. Similar scaffold groups scaffolds that are alike "
    "rather than identical; Repeated molecule penalizes the same molecule again; Clustered keeps "
    "the batch spread over fingerprint clusters."
)
SHAPES = tuple((key, key) for key in PENALTY_FUNCTIONS)


class FilterRows(QObject):
    """The diversity filter's rows, built into *section* as :class:`SeedInput` builds its own."""

    changed = Signal()

    def __init__(self, section: Section) -> None:
        super().__init__()
        self.section = section
        self.kind = QComboBox()
        for key in FILTERS:
            self.kind.addItem(TITLES[key], key)
        section.row("Diversity filter", self.kind, help=FILTER_HELP)

        self.bucket = QSpinBox()
        self.bucket.setRange(1, 10_000)
        self.bucket.setValue(25)
        section.row("Scaffold memory", self.bucket, help="Molecules remembered per scaffold.")
        self.minscore = _spin(0.4, step=0.05)
        section.row("Remember above", self.minscore, help="The score a molecule has to beat.")
        self.minsimilarity = _spin(0.4, step=0.05)
        section.row(
            "Same scaffold above",
            self.minsimilarity,
            help="How alike two scaffolds have to be to count as one.",
        )
        self.penalty = _spin(0.5, step=0.05)
        section.row(
            "Repeat penalty",
            self.penalty,
            help="What a molecule's score is multiplied by when it comes back.",
        )
        self.shape = Segmented(SHAPES, "Step")
        section.row(
            "Penalty shape", self.shape, help="How the penalty grows as a molecule repeats."
        )
        self.merge = _spin(0.65, step=0.05)
        section.row(
            "Merge clusters above",
            self.merge,
            help="The fingerprint similarity at which two clusters become one.",
        )
        self.branching = QSpinBox()
        self.branching.setRange(1, 1_000_000)
        self.branching.setValue(2500)
        section.row("Branching factor", self.branching, help="How wide the clustering tree grows.")

        self.kind.currentIndexChanged.connect(self._follow)
        for field in (self.bucket, self.minscore, self.minsimilarity, self.penalty, self.merge):
            field.valueChanged.connect(lambda _v: self.changed.emit())
        self.branching.valueChanged.connect(lambda _v: self.changed.emit())
        self.shape.changed.connect(lambda *_: self.changed.emit())
        self._follow()

    def fields(self) -> dict:
        """The fields the dialog remembers between runs, by the name it stores them under."""
        return {
            "filter_kind": self.kind,
            "bucket": self.bucket,
            "minscore": self.minscore,
            "minsimilarity": self.minsimilarity,
            "penalty_multiplier": self.penalty,
            "penalty_function": self.shape,
            "merge_threshold": self.merge,
            "branching_factor": self.branching,
        }

    def into(self, options: LearnOptions) -> LearnOptions:
        """*options* with the filter's own settings put in."""
        from dataclasses import replace

        return replace(
            options,
            filter_kind=self.kind.currentData(),
            bucket_size=self.bucket.value(),
            minscore=self.minscore.value(),
            minsimilarity=self.minsimilarity.value(),
            penalty_multiplier=self.penalty.value(),
            penalty_function=self.shape.value(),
            merge_threshold=self.merge.value(),
            branching_factor=self.branching.value(),
        )

    def _follow(self) -> None:
        """Show the rows the chosen filter reads, and only those."""
        kind = self.kind.currentData()
        shown = {
            self.bucket: kind in BUCKETED,
            self.minscore: kind in BUCKETED,
            self.minsimilarity: kind == "ScaffoldSimilarity",
            self.penalty: kind == "PenalizeSameSmiles",
            self.shape: kind == "PenalizeSameSmiles",
            self.merge: kind == "BitBirchDiversityFilter",
            self.branching: kind == "BitBirchDiversityFilter",
        }
        for field, visible in shown.items():
            self.section.set_row_visible(field, visible)
        self.changed.emit()


def _spin(value: float, *, step: float = 0.05) -> QDoubleSpinBox:
    spin = QDoubleSpinBox()
    spin.setRange(0.0, 1.0)
    spin.setDecimals(2)
    spin.setSingleStep(step)
    spin.setValue(value)
    return spin
