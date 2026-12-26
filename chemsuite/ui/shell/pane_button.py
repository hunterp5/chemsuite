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
"""A flat button on a pane's top line, shown only while it has something to do.

Both torsion panes use these — the table Browser's torsion mode (Fix Bad Torsions, Reset Angle,
Scan with GFN2) and the Protein Viewer's ligand torsions pane (Scan with GFN2) — so the button
lives here rather than in either of them. It starts hidden: a pane offers an action when it is
available and shows nothing where it is not, which is why there is no text under the plot
explaining when it would be.
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping

from PySide6.QtWidgets import QApplication, QMenu, QToolButton

__all__ = ["Choices", "offer"]


def offer(text: str) -> QToolButton:
    """A flat button reading *text*, hidden until the pane shows it."""
    button = QToolButton()
    button.setText(text)
    button.setAutoRaise(True)
    button.setFont(QApplication.font())  # macOS gives tool buttons a smaller one
    button.hide()
    return button


class Choices:
    """A flat button that opens a menu of *choices* (what each is, to its name), for an action
    that can be done in more than one way: one button's width in a narrow pane, however many ways
    there are. *chosen* is called with the choice picked."""

    def __init__(
        self, text: str, choices: Mapping[str, str], chosen: Callable[[str], None]
    ) -> None:
        # the arrow is part of the text: a style draws its own over the end of the words
        self.button = offer(f"{text} ▾")
        self.button.setStyleSheet("QToolButton::menu-indicator { image: none; width: 0px; }")
        self.button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QMenu(self.button)
        self.actions = {choice: menu.addAction(name) for choice, name in choices.items()}
        for choice, action in self.actions.items():
            action.triggered.connect(lambda _on=False, choice=choice: chosen(choice))
        self.button.setMenu(menu)

    def show(self, available: Collection[str]) -> None:
        """Offer only the choices in *available*; with none, the button goes."""
        for choice, action in self.actions.items():
            action.setVisible(choice in available)
        self.button.setVisible(bool(available))
