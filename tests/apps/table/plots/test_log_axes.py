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

"""Log axes on the 2D plots: the renderer draws log10 values, the axis labels them."""

from __future__ import annotations

import math

import pytest
from PySide6.QtCore import Qt

from tests.gui import gui

pytestmark = gui

NONE = Qt.KeyboardModifier.NoModifier


@pytest.fixture
def data(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "ID": ["A", "B", "C", "D", "E", "F"],
            "Conc": ["1", "10", "100", "1000", "0", ""],
            "IC50": ["5", "50", "500", "5000", "50000", "7"],
            "Series": ["x", "x", "y", "y", "x", "y"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    return window


def ids(window, oids) -> list[str]:
    table = window.workspace.table
    return sorted(table.cell("ID", int(o)) for o in oids)


def test_log_axes_draw_log10_values_and_select_in_them(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(x="Conc", y="IC50", log_x=True, log_y=True)
    assert panel.renderer.x.tolist() == [0.0, 1.0, 2.0, 3.0]
    assert panel.plot.getAxis("bottom").logMode and panel.plot.getAxis("left").logMode
    assert "1 rows at or below zero left out (log axis)" in panel.summary.text()
    assert "1 rows without both values" in panel.summary.text()
    panel.view_box.boxSelected.emit(0.5, 0, 2.5, 4, NONE)  # 10^0.5 to 10^2.5
    assert ids(data, data.workspace.selection.oids) == ["B", "C"]
    panel.set_spec(log_x=False, log_y=False)
    assert not panel.plot.getAxis("bottom").logMode
    assert panel.renderer.x.tolist() == [1.0, 10.0, 100.0, 1000.0, 0.0]


def test_turning_a_log_axis_on_fits_the_view_again(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(x="Conc", y="IC50")
    panel.plot.vb.disableAutoRange()  # as after a pan or zoom
    panel.set_spec(log_x=True)
    assert all(panel.plot.vb.autoRangeEnabled())


def test_a_fit_on_log_axes_says_so(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(x="Conc", y="IC50", log_x=True, log_y=True, fit=True)
    assert "fitted to the log₁₀ values" in panel.summary.text()


def test_box_plot_on_a_log_axis_shows_the_values(data) -> None:
    panel = data.open_tool("box")
    panel.set_spec(x="Series", y="IC50", log_y=True)
    renderer = panel.renderer
    assert renderer.stats[0].median == pytest.approx(math.log10(50))  # of 5, 50 and 50000
    hover = renderer.hover(data.workspace.table, 0.3, 1.7, 0.001, 0.001)
    assert hover is not None and "median 50 " in hover.lines[0]  # the value, not its log


def test_histogram_log_x_for_numbers_only_and_without_a_curve(data) -> None:
    panel = data.open_tool("histogram")
    controls = panel.controls
    panel.set_spec(x="Conc", log_x=True, curve="normal")
    spec = panel.spec()
    assert spec.log_x and spec.curve is None
    assert not controls.form.isRowVisible(controls.curve)
    assert "1 rows at or below zero left out" in panel.summary.text()
    assert "1 blank or not a number" in panel.summary.text()
    hover = panel.renderer.hover(data.workspace.table, 0.01, 0.5, 0, 0)
    assert hover is not None and hover.title.startswith("1 to")
    panel.set_spec(x="Series")
    assert not panel.spec().log_x
    assert not controls.form.isRowVisible(controls.log_row)


def test_log_rows_follow_the_kind(data) -> None:
    panel = data.open_tool("scatter")
    controls = panel.controls
    assert controls.form.isRowVisible(controls.log_row)
    assert not controls.log_x.isHidden() and not controls.log_y.isHidden()
    panel.set_spec(kind="box", x="Series", y="IC50")
    assert controls.log_x.isHidden() and not controls.log_y.isHidden()
    panel.set_spec(kind="bar", log_y=True)
    assert not controls.form.isRowVisible(controls.log_row)
    assert not panel.spec().log_y
    assert not panel.plot.getAxis("left").logMode


def test_log_axes_are_saved_with_the_plot(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(x="Conc", y="IC50", log_y=True)
    state = panel.state()
    assert state["log_x"] is False and state["log_y"] is True
