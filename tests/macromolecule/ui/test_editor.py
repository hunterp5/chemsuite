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
"""The Editor pane: elements, charges, groups and the order of the bond the selection holds."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtWidgets import QPushButton

from chemsuite.core.table import Table
from chemsuite.macromolecule.structure.model import AROMATIC
from chemsuite.macromolecule.ui.edit_bonds import BONDS
from chemsuite.macromolecule.ui.editor import EditorPanel

from .test_protein_ui import action_in, add_protein, menu_of


@pytest.fixture
def panel(qtbot, monkeypatch):
    from chemsuite.app.shell import graphics
    from chemsuite.macromolecule.ui.panel import MacromoleculePanel

    monkeypatch.setattr(graphics, "_problem", None)
    table = Table()
    add_protein(table, "3BE2", "3be2.cif.gz")  # VEGFR2 with a type II inhibitor
    widget = MacromoleculePanel(table)
    qtbot.addWidget(widget)
    widget.resize(900, 600)
    widget.view.resize(600, 400)
    return widget


@pytest.fixture
def editor(qtbot, panel):
    said: list[str] = []
    pane = EditorPanel(panel.session, said.append, panel.edit_bonds)
    qtbot.addWidget(pane)
    pane.said = said
    return pane


def button(pane: EditorPanel, palette: str, title: str) -> QPushButton:
    found = [b for b in getattr(pane, palette).findChildren(QPushButton) if b.text() == title]
    assert len(found) == 1, f"no {title} in {palette}"
    return found[0]


def ligand_atoms(panel) -> np.ndarray:
    shown = panel.session.display("3BE2")
    s = shown.structure
    (residue,) = [r for r in range(s.n_residues) if str(s.res_name[r]) == "RAJ"]
    span = s.atoms_of(residue)
    return np.arange(span.start, span.stop)


def test_the_pane_edits_the_selected_atoms_element_and_charge(editor, panel) -> None:
    session = panel.session
    session.select_text("resn HOH")
    assert editor.elements.isEnabled() and editor.charges.isEnabled()
    button(editor, "elements", "S").click()
    button(editor, "charges", "−2").click()
    s = session.display("3BE2").structure
    waters = s.res_kind[s.residue_of] == 3  # WATER
    assert (s.element[waters] == 16).all() and (s.charge[waters] == -2).all()
    count = int(waters.sum())
    assert session.store.history.undo_label == f"Set the charge of {count} atoms to -2"
    session.clear_selection()
    assert not editor.elements.isEnabled() and not editor.charges.isEnabled()


def test_a_group_takes_the_place_of_one_selected_atom(editor, panel) -> None:
    session = panel.session
    shown = session.display("3BE2")
    s = shown.structure
    counts = np.bincount(s.bonds.ravel(), minlength=s.n_atoms)
    atoms = ligand_atoms(panel)
    atom = int(atoms[counts[atoms] == 1][0])  # a terminal atom of the ligand
    before = s.n_atoms
    mask = np.zeros(s.n_atoms, bool)
    mask[atom] = True
    session.select({"3BE2": mask & shown.active})
    assert editor.groups.isEnabled()
    button(editor, "groups", "Methyl").click()
    assert session.display("3BE2").structure.n_atoms == before  # one atom out, one carbon in
    assert session.store.history.undo_label.startswith("Place methyl on ")
    assert editor.said == []


def test_a_group_needs_exactly_one_atom_selected(editor, panel) -> None:
    session = panel.session
    session.select_text("resn RAJ")
    assert not editor.groups.isEnabled()  # the whole ligand: no single atom
    session.clear_selection()
    assert not editor.groups.isEnabled()


def test_the_bond_the_selection_holds_is_given_another_order(editor, panel) -> None:
    session = panel.session
    shown = session.display("3BE2")
    s = shown.structure
    atoms = ligand_atoms(panel)
    inside = s.bonds[np.isin(s.bonds, atoms).all(axis=1)]
    pair = (int(inside[0, 0]), int(inside[0, 1]))
    assert editor.bond.text() == "No bond" and not editor.orders.isEnabled()
    mask = np.zeros(s.n_atoms, bool)
    mask[list(pair)] = True
    session.select({"3BE2": mask & shown.active})
    assert editor.orders.isEnabled()
    # a bond inside one residue names it once, then its two atoms
    text = editor.bond.text()
    assert text.startswith("A/RAJ 501  ") and text.count("RAJ") == 1 and "–" in text
    button(editor, "orders", "Triple").click()
    made = session.display("3BE2").structure
    where = np.flatnonzero((made.bonds[:, 0] == pair[0]) & (made.bonds[:, 1] == pair[1]))
    assert made.order[where[0]] == 3
    assert session.store.history.undo_label.startswith("Make ")
    assert session.store.history.undo_label.endswith("triple")
    assert button(editor, "orders", "Triple").isChecked()
    button(editor, "orders", "Aromatic").click()
    made = session.display("3BE2").structure
    assert made.order[where[0]] == AROMATIC


def test_two_atoms_that_are_not_bonded_name_no_bond(editor, panel) -> None:
    session = panel.session
    shown = session.display("3BE2")
    s = shown.structure
    atoms = ligand_atoms(panel)
    mask = np.zeros(s.n_atoms, bool)
    mask[[int(atoms[0]), int(atoms[-1])]] = True  # two ends of the ligand
    session.select({"3BE2": mask & shown.active})
    assert session.selected_bond() is None
    assert editor.bond.text() == "No bond" and not editor.orders.isEnabled()


def test_the_pane_collars_the_bonds_in_hand_and_a_click_selects_one(editor, panel) -> None:
    session = panel.session
    assert panel.bonds.on and not panel.bonds.drawn  # nothing in hand yet
    session.select_text("resn RAJ")
    assert BONDS in panel.view.mesh_names
    assert len(panel.bonds.drawn) >= 10
    assert {one.protein for one in panel.bonds.drawn} == {"3BE2"}
    panel.bonds.clicked(0)
    one = panel.bonds.drawn[0]
    found = session.selected_bond()
    assert found is not None and found[1] == one.atoms
    assert editor.orders.isEnabled()
    # the pane names it, and the status strip names it while the pointer is over its collar
    panel.bonds.hovered(0)
    assert "–" in panel.status.detail.text()


def test_the_torsion_grades_and_the_editable_bonds_take_turns(editor, panel) -> None:
    from chemsuite.macromolecule.ui.torsions import TORSIONS

    assert panel.bonds.on and not panel.torsions.on
    panel.session.select_text("resn RAJ")
    assert BONDS in panel.view.mesh_names
    action_in(menu_of(panel, "Display"), "Torsions").trigger()
    assert panel.torsions.on and not panel.bonds.on
    assert TORSIONS in panel.view.mesh_names and BONDS not in panel.view.mesh_names
    panel.edit_bonds(True)
    assert panel.bonds.on and not panel.torsions.on
    assert BONDS in panel.view.mesh_names and TORSIONS not in panel.view.mesh_names


def test_closing_the_pane_takes_the_collars_away(editor, panel) -> None:
    panel.session.select_text("resn RAJ")
    assert BONDS in panel.view.mesh_names
    editor.close_panel()
    assert not panel.bonds.on and BONDS not in panel.view.mesh_names
    panel.session.select_text("resn RAJ")  # the pane is let go of: no stale callback
    assert not panel.bonds.drawn


def test_what_the_pane_remembers(editor, panel) -> None:
    panel.session.select_text("resn HOH")
    button(editor, "elements", "Br").click()
    assert editor.state()["element"] == "Br"
    editor.set_state({"element": "I", "group": "Phenyl"})
    assert editor.state() == {"element": "I", "group": "Phenyl"}
    editor.set_state({"group": "Nonesuch"})  # a group that has gone from the catalogue
    assert editor.state()["group"] == "Phenyl"


def test_the_palettes_share_their_edges_at_any_width(qtbot, editor) -> None:
    from chemsuite.macromolecule.ui.editor import BLOCK_WIDTH, PANE_WIDTH

    for width in (PANE_WIDTH, 2 * PANE_WIDTH):
        editor.resize(width, 400)
        editor.show()
        qtbot.waitExposed(editor)
        for palette in (editor.elements, editor.charges, editor.orders, editor.groups):
            buttons = palette.findChildren(QPushButton)
            assert palette.mapTo(editor, palette.rect().topLeft()).x() == 12
            assert max(b.geometry().right() + 1 for b in buttons) == BLOCK_WIDTH


def test_the_last_element_and_charge_buttons_ask_for_any_other(editor, panel, monkeypatch) -> None:
    from chemsuite.macromolecule.ui import editor as module

    session = panel.session
    session.select_text("resn HOH")
    monkeypatch.setattr(module.ask, "text", lambda *_args: "Se")
    monkeypatch.setattr(module.ask, "number", lambda *_args: -4)
    button(editor, "elements", "…").click()
    button(editor, "charges", "…").click()
    s = session.display("3BE2").structure
    waters = s.res_kind[s.residue_of] == 3  # WATER
    assert (s.element[waters] == 34).all() and (s.charge[waters] == -4).all()
