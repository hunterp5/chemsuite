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
"""Inception: the campaign starts with molecules that are already good.

REINVENT keeps a memory of high-scoring molecules and mixes a sample of them into each step's
batch, so the agent learns from something worth copying before it has found anything itself.
Upstream warns in the log of every run that has it off, and it is the one option of staged
learning that changes how a campaign *begins*.

The molecules come from the document, not from a file: whichever rows the chemist points at,
through the same :class:`~chemsuite.ui.widgets.dialogs.RowsChoice` the rest of the app uses.
They are written beside the run's config, as a seeded generator's structures are. This is
separate from the Input section, which is the generator's own seeds: a de novo campaign has no
seeds at all and can still be given a memory.
"""

from __future__ import annotations

from PySide6.QtCore import QObject, Signal
from PySide6.QtWidgets import QComboBox, QSpinBox

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.generate.config import inception_problem
from chemsuite.ui.widgets.dialogs import RowsChoice, Section

MEMORY_HELP = (
    "How many of the best molecules the memory keeps. 0 turns inception off; REINVENT's own "
    "default is 50."
)
SAMPLE_HELP = "How many of them are mixed into each step's batch."
#: REINVENT's own defaults, used the moment a memory is asked for
MEMORY = 50
SAMPLE = 10


class InceptionRow(QObject):
    """The inception rows, built into *section*: which molecules, how many kept, how many used."""

    changed = Signal()

    def __init__(self, ctx: ToolContext, section: Section) -> None:
        super().__init__()
        self.ctx = ctx
        self.section = section
        self.memory = QSpinBox()
        self.memory.setRange(0, 100_000)
        self.memory.setValue(0)
        section.row("Start from", self.memory, help=MEMORY_HELP)
        self.structure = QComboBox()
        self.structure.addItems(ctx.structure_columns())
        default = ctx.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        section.row("Structures", self.structure, help="The column the molecules are read from.")
        start = "selected" if len(ctx.selection) else "all"
        self.rows = section.row("Rows", RowsChoice(ctx, start), help="Which rows to start from.")
        self.sample = QSpinBox()
        self.sample.setRange(1, 100_000)
        self.sample.setValue(SAMPLE)
        section.row("Mix in", self.sample, help=SAMPLE_HELP)

        self.memory.valueChanged.connect(lambda _v: self._follow())
        self.sample.valueChanged.connect(lambda _v: self.changed.emit())
        self.structure.currentIndexChanged.connect(lambda _i: self.changed.emit())
        self.rows.changed.connect(lambda *_: self.changed.emit())
        self._follow()

    def fields(self) -> dict:
        """The fields the dialog remembers between runs."""
        return {"inception": self.memory, "inception_sample": self.sample}

    @property
    def on(self) -> bool:
        return self.memory.value() > 0

    def molecules(self) -> list[str]:
        """The structures the memory starts with, from the chosen column and rows."""
        if not self.on:
            return []
        column = self.structure.currentText()
        if not column:
            return []
        oids = self.rows.oids()
        wanted = self.ctx.table.oids if oids is None else oids
        return [text.strip() for text in self.ctx.texts(column, wanted) if text.strip()]

    def problem(self) -> str:
        """Why the memory cannot be filled, or ``""``."""
        if not self.on:
            return ""
        if not self.structure.currentText():
            return "Inception needs a structure column to read its molecules from."
        return inception_problem(self.molecules())

    def _follow(self) -> None:
        for field in (self.structure, self.rows, self.sample):
            self.section.set_row_visible(field, self.on)
        self.changed.emit()
