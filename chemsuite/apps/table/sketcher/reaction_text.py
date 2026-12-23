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

"""A reaction (or a structure) typed, drawn in the sketcher or taken from the current row: the
field the reaction tools and the reaction filter card share."""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QHBoxLayout, QLineEdit, QPushButton, QVBoxLayout, QWidget

from chemsuite.core.reactions import reaction_from_text, reaction_smiles
from chemsuite.ui.widgets.dialogs.kit import FIELD_WIDTH


class ReactionText(QWidget):
    """A reaction typed as reaction SMILES or SMARTS, or drawn in the sketcher (which comes
    back as reaction SMILES with its atom maps). With ``reactions=False`` it takes a structure
    instead, for a structure query. *current* gives the current row's reaction, for a
    "Current Row" button."""

    changed = Signal()

    def __init__(
        self,
        placeholder: str = "Reaction SMILES or SMARTS",
        current: Callable[[], str] | None = None,
        parent: QWidget | None = None,
        *,
        dialog_width: bool = True,
    ) -> None:
        super().__init__(parent)
        self.reactions = True
        self._current = current
        self._drawn_text: Callable[[object], str] | None = None
        self.edit = QLineEdit()
        self.edit.setPlaceholderText(placeholder)
        self.edit.setClearButtonEnabled(True)
        self.draw_button = QPushButton("Draw…")
        self.draw_button.setAutoDefault(False)
        # The text takes the dialog's field width; the buttons sit under it, so the field's
        # right edge lines up with every other field.
        column = QVBoxLayout(self)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(4)
        column.addWidget(self.edit)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(6)
        row.addWidget(self.draw_button)
        self.current_button: QPushButton | None = None
        if current is not None:
            self.current_button = QPushButton("Current Row")
            self.current_button.setAutoDefault(False)
            self.current_button.setToolTip("Use the reaction in the table's current row")
            self.current_button.clicked.connect(self.use_current_row)
            row.addWidget(self.current_button)
        row.addStretch(1)
        column.addLayout(row)
        if dialog_width:  # in a tool dialog; a filter card sets its own width
            self.setFixedWidth(FIELD_WIDTH)
        self.edit.textChanged.connect(lambda _t: self.changed.emit())
        self.draw_button.clicked.connect(self.draw)

    def text(self) -> str:
        return self.edit.text().strip()

    def set_text(self, text: str) -> None:
        self.edit.setText(text)

    def set_reactions(self, on: bool) -> None:
        """Take a reaction (True) or a structure (False)."""
        self.reactions = on
        self.edit.setPlaceholderText("Reaction SMILES or SMARTS" if on else "SMILES or SMARTS")
        if self.current_button is not None:
            what = "reaction" if on else "structure"
            self.current_button.setToolTip(f"Use the {what} in the table's current row")

    def set_current_visible(self, on: bool) -> None:
        """Show or hide the Current Row button.

        Separate from :meth:`set_reactions`, because whether the button means anything depends on
        what *current* reads rather than on what the field takes: a callback giving the current
        row's reaction is useless in a structure role, while one giving its structure is exactly
        what a structure field wants.
        """
        if self.current_button is not None:
            self.current_button.setVisible(on)

    def set_drawn_text(self, convert: Callable[[object], str]) -> None:
        """Turn a drawing into text with *convert* instead of as a substructure query.

        A query means an R-group to match any atom; a core means a numbered attachment point
        (:func:`chemsuite.apps.table.reactions.rgroup_library.core_from_drawing`), so the field that
        takes a core says so.
        """
        self._drawn_text = convert

    def use_current_row(self) -> None:
        text = self._current() if self._current else ""
        if text:
            self.edit.setText(text)

    def draw(self) -> None:
        from chemsuite.apps.table.sketcher import SketcherDialog

        if not self.reactions:
            return self._draw_structure()
        dialog = SketcherDialog(self.text(), "Draw Reaction", self, reaction_only=True)
        if not dialog.exec() or not dialog.rxn:
            return None
        rxn = reaction_from_text(dialog.rxn)
        if rxn is not None:
            self.edit.setText(reaction_smiles(rxn))
        return None

    def _draw_structure(self) -> None:
        from chemsuite.apps.table.model.structure_input import read_structure
        from chemsuite.apps.table.sketcher import SketcherDialog
        from chemsuite.apps.table.structures.structure_search import drawn_query_text

        title = "Query Structure" if self._drawn_text is None else "Structure"
        dialog = SketcherDialog(self.text(), title, self)
        if not dialog.exec() or not dialog.molblock:
            return
        parsed = read_structure(dialog.molblock)
        if parsed.mol is None:
            return
        convert = self._drawn_text or drawn_query_text
        text = convert(parsed.mol)
        if text:
            self.edit.setText(text)
