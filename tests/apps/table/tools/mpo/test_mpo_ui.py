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

"""Analyze ▸ MPO Score: the profile it builds, and the curve panel that edits it."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtWidgets import QCheckBox

from chemsuite.apps.table.analysis.mpo import Desirability, MpoProfile, dragged, steepened
from chemsuite.apps.table.plotdata.data import numbers
from chemsuite.apps.table.tools.mpo.dialog import HARD, HIGH, LOW, SHAPE, STEEP
from tests.gui import gui

pytestmark = gui


def a_dialog(window, qtbot, curve: Desirability | None = None):
    """The dialog on the window fixture's table (ID, pIC50), with one row ready."""
    from chemsuite.apps.table.document.tools import ToolContext
    from chemsuite.apps.table.tools.mpo.dialog import MpoDialog

    dialog = MpoDialog(ToolContext(window))
    qtbot.addWidget(dialog)
    dialog.set_profile(MpoProfile((curve or Desirability("pIC50", "maximize", 5.0, 7.0),)))
    dialog.grid.setCurrentCell(0, 0)
    return dialog


def shape_box(dialog):
    return dialog.grid.cellWidget(0, SHAPE)


def test_the_curve_shows_the_chosen_row_and_its_column(window, qtbot) -> None:
    dialog = a_dialog(window, qtbot)
    shown = dialog.curve.curve()
    assert shown.column == "pIC50"  # the window fixture's one number column
    assert shown.low == 5.0 and shown.high == 7.0
    assert dialog.curve._counts is not None  # the column's own values are behind it

    shape_box(dialog).setCurrentIndex(shape_box(dialog).findData("doublesigmoid"))
    assert dialog.curve.curve().shape == "doublesigmoid"


def test_a_drag_writes_back_into_the_row(window, qtbot) -> None:
    dialog = a_dialog(window, qtbot)
    dialog._curve_dragged(dragged(dialog.curve.curve(), "low", 4.25))
    assert dialog.grid.cellWidget(0, LOW).value() == pytest.approx(4.25)
    first = dialog.profile().properties[0]
    assert first.low == pytest.approx(4.25)
    assert first.high == dialog.grid.cellWidget(0, HIGH).value()  # the rest is left alone


def test_bending_an_s_curve_writes_back_its_steepness(window, qtbot) -> None:
    dialog = a_dialog(window, qtbot, Desirability("pIC50", "sigmoid", 5.0, 7.0))
    dialog._curve_dragged(steepened(dialog.curve.curve(), 3.0))
    assert dialog.grid.cellWidget(0, STEEP).value() == pytest.approx(3.0)
    assert dialog.profile().properties[0].steepness == pytest.approx(3.0)


def test_steepness_is_offered_only_to_the_s_curves(window, qtbot) -> None:
    dialog = a_dialog(window, qtbot)
    for key, steep, hard in (
        ("maximize", False, True),
        ("target", False, True),
        ("gaussian", False, False),
        ("sigmoid", True, False),
        ("reversesigmoid", True, False),
        ("doublesigmoid", True, False),
    ):
        shape_box(dialog).setCurrentIndex(shape_box(dialog).findData(key))
        assert dialog.grid.cellWidget(0, STEEP).isEnabled() is steep, key
        step = dialog.grid.cellWidget(0, HARD).findChild(QCheckBox)
        assert step.isEnabled() is hard, key


def test_a_profile_saved_before_steepness_still_loads(window, qtbot) -> None:
    """Old documents and shared profiles have no steepness; it takes its default."""
    dialog = a_dialog(window, qtbot)
    old = (
        '{"format": "chemsuite-mpo", "version": 1, "method": "geometric", "skip_missing": false,'
        ' "properties": [{"column": "pIC50", "shape": "maximize", "low": 5.0, "high": 8.0,'
        ' "target": null, "width": 1.0, "weight": 1.0, "hard": false}]}'
    )
    dialog.set_profile(MpoProfile.from_json(old))
    assert dialog.profile().properties[0] == Desirability("pIC50", "maximize", 5.0, 8.0)


def test_scoring_with_an_s_curve_writes_the_column(window, qtbot) -> None:
    dialog = a_dialog(window, qtbot, Desirability("pIC50", "sigmoid", 5.0, 7.0))
    assert dialog.problem() == ""
    names = dialog.score(dialog.profile())
    table = window.workspace.table
    scored = numbers(table, names["MPO Score"], table.oids)
    assert np.allclose(scored, [0.01, 0.5, 0.99], atol=0.005)  # the rows are pIC50 5, 6 and 7
