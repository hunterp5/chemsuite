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

"""The chemist's aids in the sketcher window: formula and mass."""

from __future__ import annotations

import pytest
from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QPushButton
from rdkit import Chem

from chemsuite.chem.sketch import edits, templates, user_templates
from chemsuite.chem.sketch.convert import from_text, to_smiles
from chemsuite.chem.sketch.model import Sketch
from chemsuite.chem.sketch.reaction import from_text as reaction_from_text
from chemsuite.chem.sketch.reaction import to_smiles as reaction_smiles
from chemsuite.ui.sketcher import SketcherDialog
from chemsuite.ui.sketcher import library as sk_library
from chemsuite.ui.sketcher.canvas import Hit
from chemsuite.ui.sketcher.composition_line import formula_html
from chemsuite.ui.sketcher.periodic import PeriodicTable
from tests.gui import gui

pytestmark = gui


@pytest.fixture
def dialog(qapp):
    window = SketcherDialog("")
    window.show()
    yield window
    window.close()


# -- formula and mass ------------------------------------------------------------------------------


def shown(dialog) -> list[str]:
    return [v.value for v in dialog.composition.values if v.isVisible()]


def test_the_line_follows_the_drawing_and_the_selection(dialog):
    canvas = dialog.canvas
    assert shown(dialog) == []
    height = canvas.height()
    canvas.set_sketch(from_text("CCO"))
    assert shown(dialog) == ["C2H6O", "46.07", "46.0419"]
    canvas.select_atoms([a for a, atom in canvas.sketch.atoms.items() if atom.symbol == "O"])
    assert shown(dialog)[0] == "HO"
    canvas.clear_selection()
    assert shown(dialog)[0] == "C2H6O"
    canvas.undo()
    assert shown(dialog) == []
    QGuiApplication.processEvents()
    assert canvas.height() == height  # the drawing does not jump


def test_a_reaction_shows_only_the_component_chosen(dialog):
    canvas = dialog.canvas
    canvas.set_sketch(reaction_from_text("CCO>>CC=O"))
    assert shown(dialog) == []
    canvas.select_atoms(canvas.sketch.fragment(max(canvas.sketch.atoms)))
    assert shown(dialog)[0] == "C2H4O"


def test_clicking_a_value_copies_it(dialog):
    dialog.canvas.set_sketch(from_text("CCO"))
    QTest.mouseClick(dialog.composition.exact, Qt.MouseButton.LeftButton)
    assert QGuiApplication.clipboard().text() == "46.0419"


def test_formulas_are_written_as_chemists_write_them():
    assert formula_html("C2H6O") == "C<sub>2</sub>H<sub>6</sub>O"
    assert formula_html("H4N+") == "H<sub>4</sub>N<sup>+</sup>"
    assert formula_html("Ca+2") == "Ca<sup>2+</sup>"
    assert formula_html("C3H2O4-2").endswith("<sup>2−</sup>")


# -- cleaning a reaction ---------------------------------------------------------------------------


def test_clean_lines_up_a_reaction_as_one_step(dialog):
    canvas = dialog.canvas
    canvas.set_sketch(reaction_from_text("CCO.CC(=O)O>[H+]>CCOC(C)=O"))
    sketch = canvas.sketch
    (rid,) = sketch.arrows
    moved = sorted(sketch.fragment(min(sketch.atoms)))
    canvas.edit("Move", lambda ch: edits.move(ch, moved, -1.0, 2.0, merge=False))
    crooked = {a: atom.pos for a, atom in sketch.atoms.items()}
    smiles = reaction_smiles(sketch)
    canvas.clear_selection()
    canvas.clean()
    assert reaction_smiles(canvas.sketch) == smiles
    middle = [canvas.sketch.atoms[a].y for a in moved]
    assert (min(middle) + max(middle)) / 2 == pytest.approx(canvas.sketch.arrows[rid].y0)
    canvas.undo()
    assert {a: atom.pos for a, atom in canvas.sketch.atoms.items()} == crooked


def test_clean_with_a_selection_leaves_the_arrow_alone(dialog):
    canvas = dialog.canvas
    canvas.set_sketch(reaction_from_text("CCO>>CC=O"))
    canvas.edit("Move", lambda ch: edits.move_objects(ch, list(canvas.sketch.arrows), 0, 1))
    arrows = dict(canvas.sketch.arrows)
    canvas.select_atoms(canvas.sketch.fragment(min(canvas.sketch.atoms)))
    canvas.clean()
    assert canvas.sketch.arrows == arrows


# -- the periodic table ----------------------------------------------------------------------------


def test_an_element_picked_from_the_periodic_table_is_drawn_with(dialog):
    buttons = dialog.toolbar.buttons
    window = dialog.open_elements()
    window.buttons["Pd"].click()
    assert dialog.canvas.tool.label == "Pd" and buttons["elements"].isChecked()
    assert not window.isVisible()
    assert dialog.open_elements().buttons["Pd"].isChecked()


def test_closing_the_periodic_table_leaves_the_tool(dialog):
    buttons = dialog.toolbar.buttons
    buttons["atom:N"].click()
    buttons["elements"].click()  # checks itself until something is picked
    dialog.findChild(PeriodicTable).reject()
    assert dialog.canvas.tool.label == "N" and buttons["atom:N"].isChecked()


# -- Check Structure -------------------------------------------------------------------------------


def lines(window) -> list[str]:
    return [window.list.topLevelItem(i).text(0) for i in range(window.list.topLevelItemCount())]


def test_check_structure_selects_repairs_and_follows_the_drawing(dialog, qapp):
    canvas = dialog.canvas
    canvas.set_sketch(from_text("CCO"))
    window = dialog.open_checks()
    assert lines(window) == ["No problems found."] and not window.isModal()
    canvas.edit("Add", lambda ch: edits.atom_on_canvas(ch, (8.0, 0.0), "C"))
    qapp.processEvents()
    (line,) = lines(window)
    assert "on its own" in line and not canvas.selected_atoms  # nothing is chosen for the user
    item = window.list.topLevelItem(0)
    window.list.setCurrentItem(item)
    assert canvas.selected_atoms == {max(canvas.sketch.atoms)}
    window.list.itemWidget(item, 1).findChild(QPushButton).click()
    qapp.processEvents()
    assert lines(window) == ["No problems found."]
    canvas.undo()
    qapp.processEvents()
    assert lines(window) == [line]


def test_the_structure_menu_offers_what_can_be_done(dialog):
    menu = next(a for a in dialog.menu_bar.actions() if a.text() == "&Structure").menu()
    menu.aboutToShow.emit()
    assert not any(a.isEnabled() for a in menu.actions() if not a.isSeparator())
    dialog.canvas.set_sketch(from_text("CCO"))
    menu.aboutToShow.emit()
    assert all(action.isEnabled() for action in menu.actions())
    dialog.canvas.select_atoms(dialog.canvas.sketch.atoms)
    menu.aboutToShow.emit()
    assert "&Clean Selection" in [action.text() for action in menu.actions()]


# -- the user's own templates ----------------------------------------------------------------------


def save_as(monkeypatch, dialog, name: str, atom: int | None = None) -> bool:
    monkeypatch.setattr(sk_library.ask, "text", lambda *a, **k: name)
    return sk_library.save_template(dialog, dialog.canvas, atom)


def test_a_drawing_is_saved_picked_and_drawn_with(dialog, monkeypatch):
    canvas = dialog.canvas
    canvas.set_sketch(from_text("C[C@H](N)C(=O)O"))
    nitrogen = next(a for a, atom in canvas.sketch.atoms.items() if atom.symbol == "N")
    assert save_as(monkeypatch, dialog, "Alanine", nitrogen)
    canvas.set_sketch(Sketch())
    window = dialog.open_library()
    window.groups.setCurrentRow(window.groups.count() - 1)
    assert window.names() == ["Alanine"]
    window.accept()
    assert canvas.tool.template.name == "Alanine"
    assert dialog.toolbar.buttons["library"].isChecked()
    canvas.edit("Add", lambda ch: templates.on_canvas(ch, canvas.tool.template, (0.0, 0.0)))
    assert to_smiles(canvas.sketch) == Chem.CanonSmiles("C[C@H](N)C(=O)O")


def test_only_the_molecule_clicked_or_the_selection_is_saved(dialog, monkeypatch):
    canvas = dialog.canvas
    canvas.set_sketch(from_text("CCO.c1ccncc1"))
    said = []
    monkeypatch.setattr(sk_library.ask, "tell", lambda *a, **k: said.append(k["detail"]))
    assert not save_as(monkeypatch, dialog, "Both")
    assert "one molecule" in said[0]
    assert save_as(monkeypatch, dialog, "Pyridine-ish", max(canvas.sketch.atoms))
    canvas.select_atoms(canvas.sketch.fragment(min(canvas.sketch.atoms)))
    assert save_as(monkeypatch, dialog, "Ethanol")
    sizes = {e.name: len(user_templates.template(e).atoms)
             for e in user_templates.load(sk_library.user_file())}  # fmt: skip
    assert sizes == {"Pyridine-ish": 6, "Ethanol": 3}


def test_own_templates_are_renamed_and_deleted_and_names_are_not_reused(dialog, monkeypatch):
    dialog.canvas.set_sketch(from_text("CCO"))
    save_as(monkeypatch, dialog, "Mine")
    taken = sk_library._taken()
    assert taken("mine") and taken("Pyridine") and not taken("New")
    assert not sk_library._taken(but="Mine")("MINE")
    window = dialog.open_library()
    assert window.tile_menu("Pyridine") is None
    titles = [action.text() for action in window.tile_menu("Mine").actions()]
    assert titles == ["Rename…", "Delete…"]
    monkeypatch.setattr(sk_library.ask, "text", lambda *a, **k: "Yours")
    window.rename("Mine")
    window.search.setText("yours")
    assert window.names() == ["Yours"]
    monkeypatch.setattr(sk_library.ask, "confirm", lambda *a, **k: False)
    window.delete("Yours")
    assert window.names() == ["Yours"]
    monkeypatch.setattr(sk_library.ask, "confirm", lambda *a, **k: True)
    window.delete("Yours")
    assert window.names() == [] and user_templates.load(sk_library.user_file()) == []


def test_an_atoms_menu_saves_a_template(dialog):
    dialog.canvas.set_sketch(from_text("CCO"))
    menu = dialog.canvas.context_menu(Hit("atom", min(dialog.canvas.sketch.atoms)))
    assert "Save as Template…" in [action.text() for action in menu.actions()]
