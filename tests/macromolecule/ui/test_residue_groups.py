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
"""Residue groups in the Structures list and the menus: their rows, swatches and keys, and the
selection put into a group or taken out of one."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QMenu, QWidget

from chemsuite.app.shell import ask
from chemsuite.macromolecule.ui import menus, residue_groups, select_menu
from chemsuite.macromolecule.ui.regions import ALL, NONE, RESIDUES, SHOWS, SOME
from chemsuite.macromolecule.ui.residue_groups import key_of
from chemsuite.macromolecule.workspace import residue_groups as kept
from tests.gui import gui

from .test_regions import Viewer

pytestmark = gui


@pytest.fixture
def viewer(qtbot, monkeypatch):
    made = Viewer(copies=2)
    qtbot.addWidget(made.tree)
    made.tree.resize(420, 900)
    made.tree.show()
    made.asked = []

    def text(_parent, _title, _label, value="", **_more):
        made.asked.append(value)
        return value

    monkeypatch.setattr(ask, "text", text)
    return made


def _select(viewer, text: str, protein: str | None = "1ATP") -> None:
    viewer.session.select_text(text, protein=protein)


def _menu(viewer) -> QMenu:
    menu = QMenu(viewer.tree)
    residue_groups.fill(menu, viewer.session, viewer.tree)
    return menu


def _action(menu: QMenu, *path: str):
    for title in path[:-1]:
        menu = next(a.menu() for a in menu.actions() if a.text() == title)
    return next(a for a in menu.actions() if a.text() == path[-1])


def _rows(viewer) -> list:
    return viewer.tree.residue_groups.rows()


def _site(viewer):
    _select(viewer, "chain E and resi 50-55")
    _action(_menu(viewer), "New…").trigger()
    return _rows(viewer)[-1]


def test_a_new_group_is_listed_after_the_chains_and_opened_on(viewer) -> None:
    top = viewer.tree.entry("1ATP")
    top.setExpanded(False)
    row = _site(viewer)
    top = viewer.tree.entry("1ATP")
    assert viewer.asked == ["Residue Group 1"] and row.text(0) == "Residue Group 1"
    assert row.parent() is top and top.isExpanded()
    before = [top.child(k).text(0) for k in range(top.indexOfChild(row))]
    assert before and all(t.startswith("Chain ") for t in before)
    assert row.data(0, RESIDUES) == "G50–G55" and row.data(0, SHOWS) == NONE
    assert not row.flags() & Qt.ItemFlag.ItemIsUserCheckable or row.data(
        0, Qt.ItemDataRole.CheckStateRole) is None  # fmt: skip


def test_the_swatch_and_the_keys(viewer, qtbot) -> None:
    row = _site(viewer)
    viewer.session.clear_selection()
    viewer.tree.scrollToItem(row)
    qtbot.mouseClick(viewer.tree.viewport(), Qt.MouseButton.LeftButton, pos=viewer.swatch(row))
    assert row.data(0, SHOWS) == ALL and not viewer.session.selected_count()
    _select(viewer, "chain E and resi 50-51")
    viewer.session.colour((1.0, 0.0, 0.0))  # a color given since shows instead
    assert row.data(0, SHOWS) == SOME
    viewer.tree.setCurrentItem(row)
    QTest.keyClick(viewer.tree, Qt.Key.Key_Space)
    assert row.data(0, SHOWS) == ALL
    removed = []
    viewer.tree.removeRequested.connect(removed.append)
    atoms = viewer.session.display("1ATP").structure.n_atoms
    QTest.keyClick(viewer.tree, Qt.Key.Key_Delete)
    assert not removed and not _rows(viewer)
    assert viewer.session.display("1ATP").structure.n_atoms == atoms
    assert set(viewer.session.display("1ATP").ribbon.tolist()) == {-1}


def test_a_row_selects_its_residues_and_is_marked(viewer) -> None:
    row = _site(viewer)
    viewer.session.clear_selection()
    viewer.tree.select_item(row)
    s = viewer.session.display("1ATP")
    assert np.unique(s.structure.res_seq[s.structure.residue_of[s.selected]]).tolist() == [
        50, 51, 52, 53, 54, 55]  # fmt: skip
    assert row.background(0).style() != Qt.BrushStyle.NoBrush
    _select(viewer, "chain E and resi 50")
    assert row.font(0).bold()
    assert viewer.tree.group_at(row) is None  # a protein dropped on it


def test_the_row_menu_edits_the_group(viewer) -> None:
    row = _site(viewer)
    menu = viewer.tree.menu_for(row)
    assert not _action(menu, "Add Selection").isEnabled()  # all of it is in the group
    _select(viewer, "chain E and resi 55-57")
    _action(viewer.tree.menu_for(row), "Add Selection").trigger()
    (row,) = _rows(viewer)
    assert row.data(0, RESIDUES).startswith("G50–") and row.data(0, RESIDUES).endswith("57")
    _action(viewer.tree.menu_for(row), "Remove Selection").trigger()
    (row,) = _rows(viewer)
    assert row.data(0, RESIDUES).endswith("54")
    _action(viewer.tree.menu_for(row), "Show Color").trigger()
    assert row.data(0, SHOWS) == ALL
    assert _action(viewer.tree.menu_for(row), "Hide Color").isEnabled()
    _action(viewer.tree.menu_for(row), "Delete").trigger()
    assert not _rows(viewer)


def test_the_menu_works_across_proteins_by_name(viewer) -> None:
    menu = _menu(viewer)
    assert not menu.isEnabled()  # nothing is selected
    _select(viewer, "chain E and resi 50-52", None)
    _action(_menu(viewer), "New…").trigger()
    assert [r.text(0) for r in _rows(viewer)] == ["Residue Group 1"] * 2
    _select(viewer, "chain E and resi 52-53", None)
    _action(_menu(viewer), "Add to", "Residue Group 1").trigger()
    assert {len(g.uids) for g in viewer.session.residue_groups} == {4}
    _action(_menu(viewer), "Remove from", "Residue Group 1").trigger()
    assert {len(g.uids) for g in viewer.session.residue_groups} == {2}
    assert not _action(_menu(viewer), "Remove from").isEnabled()


def test_the_menu_is_in_select_and_the_right_click_menu(viewer, qtbot) -> None:
    parent = QWidget()
    qtbot.addWidget(parent)
    menu = QMenu(parent)
    select_menu.fill(menu, viewer.session, parent, lambda _text: None)
    assert _action(menu, "Residue Group")
    here = menus.context_menu(viewer.session, -1, parent, frame=lambda: None, center=lambda: None)
    assert _action(here, "Residue Group")


def test_an_annotated_region_makes_a_group_and_stays(viewer) -> None:
    region = viewer.row("activation_loop")
    title = region.text(0)
    _action(viewer.tree.menu_for(region), "New Residue Group…").trigger()
    (row,) = _rows(viewer)
    assert viewer.asked == [title] and row.text(0) == title and key_of(row)
    assert viewer.row("activation_loop").text(0) == title


def test_residues_of_several_chains_say_which(viewer) -> None:
    s = viewer.session.display("1ATP").structure
    _select(viewer, "(chain E and resi 50-51) or (chain I and resi 10)")
    residues = kept.selected(viewer.session)["1ATP"]
    text = residue_groups.residue_text(s, residues)
    assert text.startswith("E: G50–") and "; I: " in text
