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

"""The Input section Generate and Optimize share: structures from the table, or one of them.

Both dialogs seed REINVENT the same way, so the rows, what counts as a seed and what blocks a run
live here once rather than in each dialog. The structures come either from a column and a choice
of rows, as every other tool takes them, or from a single structure typed or drawn in the sketcher
— which is how a chemist makes a scaffold, since the sketcher's R button places the attachment
points for them.

A drawn structure becomes text differently for each generator (:data:`CONVERTERS`), because
``ReactionText`` would otherwise write a substructure query: SMARTS, whose R-groups match any
atom. That is right for a search and wrong for a seed.
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import QObject, Signal
from PySide6.QtWidgets import QComboBox
from rdkit import Chem

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.apps.table.generate.config import ATTACHMENT, WARHEAD_SEPARATOR, Generator
from chemsuite.apps.table.reactions.rgroup_library import core_from_drawing
from chemsuite.apps.table.sketcher.reaction_text import ReactionText
from chemsuite.core.mols import smiles_of
from chemsuite.ui.widgets.dialogs import RowsChoice, Section, Segmented

SOURCES = (("table", "Table"), ("single", "One structure"))

#: what each generator's seeds are, on the structure column and on the single field alike
SEED_HELP = {
    "analogs": "The structures to find analogs of.",
    "rgroups": "The scaffolds to grow R-groups on, each marked with one or more [*] atoms.",
    "linker": "The warhead pairs to link, the two parts separated by a pipe.",
}
#: the gray text in the single field, which says what markup that generator wants
PLACEHOLDERS = {
    "analogs": "SMILES",
    "rgroups": "SMILES with [*] attachment points",
    "linker": f"Two warheads separated by a pipe, e.g. {ATTACHMENT}c1ccccc1|{ATTACHMENT}C(=O)NC",
}


def warheads_from_drawing(mol: Chem.Mol) -> str:
    """Two drawn fragments as a LinkInvent seed: ``*c1ccccc1|*C(=O)NC``.

    The attachment points are written as a bare ``*``. LibInvent discards their map numbers
    (``docs/generate/phase0.md`` §4d), but nothing has measured whether LinkInvent does, and bare
    ``*`` is the only markup that model has ever been run with here, so the drawing is reduced to
    it rather than assuming the finding carries over.
    """
    work = Chem.RWMol(mol)
    for atom in work.GetAtoms():
        if atom.GetAtomicNum() == 0:
            atom.SetAtomMapNum(0)
            atom.SetIsotope(0)
            if atom.HasProp("_MolFileRLabel"):
                atom.ClearProp("_MolFileRLabel")
    text = smiles_of(work.GetMol())
    return text.replace(".", WARHEAD_SEPARATOR)


#: how a drawing becomes the text each generator is seeded with
CONVERTERS: dict[str, Callable[[Chem.Mol], str]] = {
    "analogs": smiles_of,
    "rgroups": core_from_drawing,  # a drawn R1 becomes [*:1]; REINVENT ignores the number (§4d)
    "linker": warheads_from_drawing,
}


class SeedInput(QObject):
    """The rows of a seeded generator's Input section, built into *section*.

    *verb* finishes the sentences a blocked run shows ("generate from", "optimize around"), so
    each dialog reads as its own. Not a widget: the rows are the *section*'s, so the kit keeps
    the label column aligned with every other field.
    """

    changed = Signal()

    def __init__(self, ctx: ToolContext, section: Section, verb: str) -> None:
        super().__init__()
        self.ctx = ctx
        self.section = section
        self.verb = verb

        columns = ctx.structure_columns()
        self.source = section.row("From", Segmented(SOURCES, "table" if columns else "single"))
        self.structure = QComboBox()
        self.structure.addItems(columns)
        default = ctx.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        section.row("Structures", self.structure)
        start = "selected" if len(ctx.selection) else "all"
        self.rows = section.row("Rows", RowsChoice(ctx, start))
        self.single = section.row("Structure", ReactionText(current=self._current_row))
        self.single.set_reactions(False)  # a structure, not a reaction

        self.source.changed.connect(lambda *_: self._follow_source())
        self.rows.changed.connect(lambda *_: self.changed.emit())
        self.single.changed.connect(self.changed.emit)
        self._follow_source()

    # -- what it is set to -------------------------------------------------------------------
    def from_table(self) -> bool:
        return self.source.value() == "table"

    def _follow_source(self) -> None:
        table = self.from_table()
        self.section.set_row_visible(self.structure, table)
        self.section.set_row_visible(self.rows, table)
        self.section.set_row_visible(self.single, not table)
        self.changed.emit()

    def set_generator(self, generator: Generator) -> None:
        """Say what this generator's seeds are, and how a drawing becomes one of them."""
        help_text = SEED_HELP.get(generator.key, "")
        self.section.set_help(self.structure, help_text)
        self.section.set_help(self.single, help_text)
        self.single.edit.setPlaceholderText(PLACEHOLDERS.get(generator.key, "SMILES"))
        converter = CONVERTERS.get(generator.key)
        if converter is not None:
            self.single.set_drawn_text(converter)

    def _current_row(self) -> str:
        """The structure in the table's current row, for the field's Current Row button."""
        oid = self.ctx.current_oid()
        if oid is None:
            return ""
        texts = self.ctx.texts(self.structure.currentText(), [oid])
        return texts[0].strip() if texts else ""

    # -- what the dialog asks it -------------------------------------------------------------
    def seeds(self) -> list[str]:
        """The structures to generate from (blank cells, and a blank field, are not seeds)."""
        if self.from_table():
            texts = self.ctx.texts(self.structure.currentText(), self.rows.oids())
            return [text.strip() for text in texts if text.strip()]
        typed = self.single.text()
        return [typed] if typed else []

    def problem(self) -> str:
        """Why there is nothing to seed the run with, or ``""``. The markup is not checked
        here: that is :func:`chemsuite.apps.table.generate.config.seed_problem`, which both dialogs
        call on :meth:`seeds` afterwards."""
        if not self.from_table():
            return "" if self.single.text() else f"Enter a structure to {self.verb}."
        if not self.structure.currentText():
            return f"There is no structure column to {self.verb}."
        if not len(self.rows.oids()):
            return f"There are no rows to {self.verb}."
        return ""
