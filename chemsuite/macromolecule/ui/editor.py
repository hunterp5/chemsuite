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
"""The Editor pane: the elements, charges, groups and bond orders of a structure, beside the
viewer.

Every button acts on the selection at once and makes one undoable step of the document:

- **Element** gives the selected atoms another element (… asks for any).
- **Charge** gives them a formal charge (… asks for any).
- **Bond** is the bond the selection names — two atoms that are bonded, which a click on a
  bond's collar in the view selects (:mod:`.edit_bonds`) — made single, double, triple or
  aromatic.
- **Group** puts a functional group in place of one selected atom, which must have one bond
  (:mod:`..structure.groups`): a hydrogen, or any terminal atom.

Every palette is one block of the same width, so the buttons' edges line up down the pane, and
a wider pane leaves them the size they are.

A problem goes to the viewer's status line, as the Edit menu's edits do; a button whose edit
cannot be made now is disabled, so there is nothing to explain.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QGridLayout,
    QLabel,
    QPushButton,
    QScrollArea,
    QVBoxLayout,
    QWidget,
)

from chemsuite.app.shell.look import SCROLL_BAR
from chemsuite.app.widgets.dialogs import Section, ask
from chemsuite.app.widgets.panel import ToolPanel
from chemsuite.macromolecule.structure import groups as group_edits
from chemsuite.macromolecule.structure.edit import MAX_CHARGE, EditError
from chemsuite.macromolecule.structure.model import AROMATIC
from chemsuite.macromolecule.workspace.session import WorkbenchSession

from .edit_bonds import bond_label

TOOL_ID = "protein-editor"
#: the elements the pane offers (the last button asks for any), the halogens on their own row
ELEMENTS = ("C", "N", "O", "S", "P", "H", "F", "Cl", "Br", "I")
CHARGES = (-2, -1, 0, 1, 2)
#: the values of the buttons that ask for an element or a charge the palettes do not offer
OTHER = "other"
ASK = "…"  # what those buttons show
ORDERS = ((1, "Single"), (2, "Double"), (3, "Triple"), (AROMATIC, "Aromatic"))
#: how many buttons stand side by side: element symbols and charges, or words
SYMBOL_COLUMNS = 6
WORD_COLUMNS = 2
SYMBOL_WIDTH = 32
GAP = 4
#: every palette, and the headings over them, are this wide
BLOCK_WIDTH = SYMBOL_COLUMNS * SYMBOL_WIDTH + (SYMBOL_COLUMNS - 1) * GAP
MARGIN = 12
#: the pane asks for the block, its margins and a scroll bar
PANE_WIDTH = BLOCK_WIDTH + 2 * MARGIN + SCROLL_BAR


class EditorPanel(ToolPanel):
    """The pane. It works on the session alone, so it can stay open while the viewer closes;
    *say* puts a problem on the viewer's status line and *collars* turns the view's bond
    collars on and off."""

    tool_id = TOOL_ID
    opens_narrow = True  # its buttons keep their size: more width would only be taken from the view

    def __init__(
        self,
        session: WorkbenchSession,
        say: Callable[[str], None] | None = None,
        collars: Callable[[bool], None] | None = None,
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(parent)
        self.session = session
        self._say = say or (lambda _text: None)
        self._collars = collars or (lambda _on: None)
        self._element = ELEMENTS[0]
        self._group = group_edits.names()[0]

        inside = QWidget()
        layout = QVBoxLayout(inside)
        layout.setContentsMargins(MARGIN, 8, MARGIN, 8)
        layout.setSpacing(8)
        self.elements = _palette(
            [*((s, s) for s in ELEMENTS), (ASK, OTHER)], SYMBOL_COLUMNS, self._element_pressed
        )
        self.charges = _palette(
            [*((charge_text(q), q) for q in CHARGES), (ASK, OTHER)],
            SYMBOL_COLUMNS,
            self._charge_pressed,
        )
        _button_for(self.elements, OTHER).setToolTip("Another element")
        _button_for(self.charges, OTHER).setToolTip("Another charge")
        self.bond = QLabel()
        self.bond.setWordWrap(True)
        self.orders = _palette(
            [(title, order) for order, title in ORDERS],
            WORD_COLUMNS,
            self._order_pressed,
            checkable=True,
        )
        self.groups = _palette(
            [(name, name) for name in group_edits.names()], WORD_COLUMNS, self._group_pressed
        )
        sections = (
            ("Element", "Give the selected atoms another element", [self.elements]),
            ("Charge", "Give the selected atoms a formal charge", [self.charges]),
            (
                "Bond",
                "The bond the selection holds — two bonded atoms, which a click on a "
                "bond's collar in the view selects",
                [self.bond, self.orders],
            ),
            (
                "Group",
                "Put a group in place of the one selected atom, which must have one "
                "bond: a hydrogen, or any terminal atom",
                [self.groups],
            ),
        )
        for title, tip, widgets in sections:
            section = Section(title, collapsed=False)
            section.title.setToolTip(tip)
            section.setFixedWidth(BLOCK_WIDTH)
            for widget in widgets:
                section.form.addRow(widget)
            layout.addWidget(section)
        layout.addStretch(1)

        area = QScrollArea()
        area.setWidget(inside)
        area.setWidgetResizable(True)
        area.setFrameShape(QScrollArea.Shape.NoFrame)
        area.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setMinimumWidth(PANE_WIDTH)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.addWidget(area)

        self._stop = [
            session.selectionChanged.connect(self.refresh),
            session.edited.connect(self.refresh),
            session.proteinsChanged.connect(self.refresh),
        ]
        self._collars(True)
        self.refresh()

    def title(self) -> str:
        return "Editor"

    # what can be done now
    def refresh(self) -> None:
        """Enable what the selection allows and name the bond it holds."""
        selected = self.session.selected_count() > 0
        self.elements.setEnabled(selected)
        self.charges.setEnabled(selected)
        self.groups.setEnabled(self.session.selected_atom() is not None)
        found = self.session.selected_bond()
        self.orders.setEnabled(found is not None)
        order = found[2] if found is not None else None
        for button in self.orders.findChildren(QPushButton):
            button.setChecked(button.property("value") == order)
        if found is None:
            self.bond.setText("No bond")
            return
        shown, atoms, _order = found
        self.bond.setText(bond_label(shown.structure, atoms))

    # the edits
    def _element_pressed(self, value: str) -> None:
        if value == OTHER:
            symbol = ask.text(self, "Element", "Element symbol", self._element)
            if not symbol:
                return
            value = symbol
        self._element = value
        self._edit(lambda: self.session.set_element(value))

    def _charge_pressed(self, value: object) -> None:
        if value == OTHER:
            charge = ask.number(self, "Charge", "Formal charge", 0, -MAX_CHARGE, MAX_CHARGE)
            if charge is None:
                return
            value = charge
        self._edit(lambda: self.session.set_charge(int(value)))

    def _group_pressed(self, name: str) -> None:
        found = self.session.selected_atom()
        if found is None:
            return
        shown, atom = found
        self._group = name
        self._edit(lambda: self.session.place_group(shown.id, atom, name))

    def _order_pressed(self, order: object) -> None:
        found = self.session.selected_bond()
        if found is None:
            return
        shown, atoms, _order = found
        self._edit(lambda: self.session.set_bond_order(shown.id, atoms, int(order)))

    def _edit(self, edit: Callable[[], None]) -> bool:
        """Make the edit, or put why it cannot be made on the viewer's status line."""
        try:
            edit()
        except EditError as error:
            self._say(f"⚠ {error}")
            return False
        self.refresh()
        return True

    # saving and closing
    def state(self) -> dict:
        return {"element": self._element, "group": self._group}

    def set_state(self, state: Mapping) -> None:
        element = state.get("element")
        if isinstance(element, str) and element:
            self._element = element
        group = state.get("group")
        if isinstance(group, str) and group in group_edits.names():
            self._group = group

    def close_panel(self) -> None:
        for stop in self._stop:
            stop()
        self._stop = []
        self._collars(False)


def charge_text(charge: int) -> str:
    """A formal charge as its button shows it, with a true minus sign."""
    return f"{charge:+d}".replace("-", "\N{MINUS SIGN}") if charge else "0"


def _palette(
    buttons: Sequence[tuple[str, object]],
    columns: int,
    pressed: Callable[..., None],
    *,
    checkable: bool = False,
) -> QWidget:
    """A grid of buttons, *columns* wide; each calls *pressed* with its value. A *checkable*
    palette shows which value holds now (the bond orders)."""
    box = QWidget()
    grid = QGridLayout(box)
    grid.setContentsMargins(0, 0, 0, 0)
    grid.setSpacing(GAP)
    width = (BLOCK_WIDTH - (columns - 1) * GAP) // columns
    for k, (title, value) in enumerate(buttons):
        button = QPushButton(title)
        button.setProperty("value", value)
        button.setFixedWidth(width)
        button.setCheckable(checkable)
        button.clicked.connect(lambda _checked=False, v=value: pressed(v))
        grid.addWidget(button, k // columns, k % columns)
    return box


def _button_for(palette: QWidget, value: object) -> QPushButton:
    """The button of *palette* that gives *value*."""
    return next(b for b in palette.findChildren(QPushButton) if b.property("value") == value)
