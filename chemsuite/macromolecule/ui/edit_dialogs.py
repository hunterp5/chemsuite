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

"""Rename a residue or a chain, renumber residues: small dialogs on the selection, or on a part
of the proteins list (:func:`part_command`, which also duplicates and deletes parts).

Each asks for one value and makes its edit on OK; an edit that cannot be made (a name another
chain has, a number already taken) is shown in the dialog, which stays open to fix it.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

import numpy as np
from PySide6.QtWidgets import QLineEdit, QSpinBox, QWidget

from chemsuite.app.widgets.dialogs.kit import ToolDialog
from chemsuite.macromolecule.look.display import Display
from chemsuite.macromolecule.structure.edit import EditError
from chemsuite.macromolecule.workspace import parts

from .tree import CHAIN, DELETE, DUPLICATE, RENAME, residue_word

if TYPE_CHECKING:
    from .panel import MacromoleculePanel


class EditDialog(ToolDialog):
    """One field and the edit it makes (*apply*, which raises EditError)."""

    def __init__(
        self,
        parent: QWidget,
        title: str,
        label: str,
        field: QLineEdit | QSpinBox,
        apply: Callable[[str], None],
        help: str = "",
    ) -> None:
        super().__init__(parent, title, guide="macromolecules")
        self.field = field
        self._apply = apply
        self.section("Edit").row(label, field, help)
        if isinstance(field, QLineEdit):
            field.textChanged.connect(self.refresh)
        self.refresh()

    def value(self) -> str:
        return self.field.text() if isinstance(self.field, QLineEdit) else str(self.field.value())

    def problem(self) -> str:
        return "" if self.value().strip() else "Type a value"

    def verb(self) -> str:
        return "Apply"

    def accept(self) -> None:
        if self.problem():
            self.refresh()
            return
        try:
            self._apply(self.value())
        except EditError as error:
            self.report(str(error))
            return
        self.done(ToolDialog.DialogCode.Accepted)


def part_command(
    panel: MacromoleculePanel, command: str, protein: str, expression: str, what: str, kind: str
) -> EditDialog | None:
    """Rename, duplicate or delete a part of *protein* (the proteins list's menu); a problem
    goes to the status line."""
    session = panel.session
    shown = session.display(protein)
    if shown is None:
        return None
    atoms = parts.atoms_of(session, protein, expression)
    if not atoms.any():
        return None
    s = shown.structure
    if command == RENAME:
        if kind == CHAIN:
            return rename_chain(panel, (shown, int(s.atom_chain[atoms][0])))
        return rename_residue(panel, (shown, np.unique(s.residue_of[atoms])))
    try:
        if command == DUPLICATE:
            added = parts.duplicate(session, protein, atoms, what, chain=kind == CHAIN)
            panel.status.setText(f"Duplicated {what}: {added} residue(s) added")
        elif command == DELETE:
            named = session.rows_naming(protein, atoms)
            count = parts.delete(session, protein, atoms, what)
            said = f"Deleted {what} ({count} atom{'s' if count != 1 else ''})"
            if named:
                said += f"; {named} table row(s) name a residue that lost atoms"
            panel.status.setText(said)
    except EditError as error:
        panel.status.setText(f"⚠ {error}")
    return None


def rename_residue(
    panel: MacromoleculePanel, part: tuple[Display, np.ndarray] | None = None
) -> EditDialog | None:
    """Rename the selected residues, or *part*'s."""
    found = part or panel.session.selected_residues()
    if found is None:
        return None
    shown, residues = found
    names = {str(n) for n in shown.structure.res_name[residues]}
    field = QLineEdit(names.pop() if len(names) == 1 else "")
    field.setMaxLength(5)
    title = (f"Rename {residue_word(shown.structure, int(residues[0]))}" if len(residues) == 1
             else f"Rename {len(residues)} Residues")  # fmt: skip

    def apply(name: str) -> None:
        panel.session.rename_residues(shown.id, residues, name)

    return _show(EditDialog(panel, title, "Name", field, apply,
                            "1 to 5 letters or digits, as in the PDB (HOH, LIG)"))  # fmt: skip


def rename_chain(
    panel: MacromoleculePanel, part: tuple[Display, int] | None = None
) -> EditDialog | None:
    """Rename the chain holding the selection, or *part*'s."""
    found = part or panel.session.selected_chain()
    if found is None:
        return None
    shown, chain = found
    field = QLineEdit(str(shown.structure.chain_name[chain]))
    field.setMaxLength(4)

    def apply(name: str) -> None:
        panel.session.rename_chain(shown.id, chain, name)

    return _show(EditDialog(panel, "Rename Chain", "Name", field, apply,
                            "1 to 4 letters or digits; no other chain may have it"))  # fmt: skip


def renumber(panel: MacromoleculePanel) -> EditDialog | None:
    found = panel.session.selected_residues()
    if found is None:
        return None
    shown, residues = found
    field = QSpinBox()
    field.setRange(-999_999, 9_999_999)
    field.setValue(int(shown.structure.res_seq[residues[0]]))

    def apply(first: str) -> None:
        panel.session.renumber(shown.id, residues, int(first))

    title = "Renumber Residue" if len(residues) == 1 else f"Renumber {len(residues)} Residues"
    help = "The selected residues are numbered from here up, in order"
    return _show(EditDialog(panel, title, "First number", field, apply, help))


def _show(dialog: EditDialog) -> EditDialog:
    dialog.show()
    return dialog
