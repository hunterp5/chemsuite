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

from chemsuite.chem.sketch.convert import from_text
from chemsuite.chem.sketch.reaction import from_text as reaction_from_text
from chemsuite.ui.sketcher import SketcherDialog
from chemsuite.ui.sketcher.composition_line import formula_html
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
