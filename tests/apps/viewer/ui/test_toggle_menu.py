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
"""The viewer's menus stay open while their toggles are clicked, and close on anything else."""

from __future__ import annotations

import pytest
from PySide6.QtCore import QPoint, Qt

from chemsuite.apps.viewer.ligands import interactions as contacts
from chemsuite.apps.viewer.structure.model import WATER

from .test_protein_ui import action_in, panel, table  # noqa: F401 (fixtures)


def opened(panel, title: str, sub: str = ""):  # noqa: F811
    """The menu *title* on screen, or its submenu *sub* with it."""
    menu = panel.menu_bar.menus()[title]
    menu.popup(QPoint(50, 50))
    if not sub:
        return menu
    action = action_in(menu, sub)
    menu.setActiveAction(action)  # opens it
    action.menu().popup(QPoint(400, 50))
    return action.menu()


def click(qtbot, menu, text: str) -> None:
    where = menu.actionGeometry(action_in(menu, text)).center()
    qtbot.mouseMove(menu, where)
    menu.setActiveAction(action_in(menu, text))
    qtbot.mouseClick(menu, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, where)


def test_interactions_are_ticked_one_after_another(panel, qtbot) -> None:  # noqa: F811
    session = panel.session
    menu = opened(panel, "Ligand", "Interactions")
    kinds = list(contacts.NAMES.items())[:2]
    before = {kind: session.interaction_kind_shown(kind) for kind, _title in kinds}
    for flipped in (True, False):
        for kind, title in kinds:
            click(qtbot, menu, title)
            assert menu.isVisible()
            assert session.interaction_kind_shown(kind) is (before[kind] != flipped)
            assert action_in(menu, title).isChecked() is (before[kind] != flipped)
    click(qtbot, menu, "Show Interactions")
    assert menu.isVisible() and session.interactions_shown
    menu.setActiveAction(action_in(menu, "Show Interactions"))
    qtbot.keyClick(menu, Qt.Key.Key_Return)
    assert menu.isVisible() and not session.interactions_shown
    qtbot.keyClick(menu, Qt.Key.Key_Escape)
    assert not menu.isVisible()


def test_sequence_rows_are_ticked_and_unticked(panel, qtbot) -> None:  # noqa: F811
    menu = opened(panel, "Sequence", "Rows")
    for hidden in (True, False):
        click(qtbot, menu, "Waters")
        assert menu.isVisible() and (WATER in panel.sequence_hidden_kinds()) is hidden
        assert action_in(menu, "Waters").isChecked() is not hidden


def test_the_view_menus_toggles_stay_and_its_commands_close(panel, qtbot) -> None:  # noqa: F811
    menu = opened(panel, "View")
    for on in (True, False):
        click(qtbot, menu, "Orthographic")
        assert menu.isVisible() and panel.orthographic is on
    click(qtbot, menu, "Reset View")
    assert not menu.isVisible()


@pytest.mark.parametrize("title, key", [("White", "white"), ("Gray", "grey")])
def test_a_choice_closes_the_menu(panel, qtbot, title, key) -> None:  # noqa: F811
    menu = opened(panel, "View", "Background")
    click(qtbot, menu, title)
    assert not menu.isVisible() and panel.background == key
