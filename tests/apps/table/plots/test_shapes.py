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
"""Marker shapes by a column."""

from __future__ import annotations

import pytest

from tests.gui import gui

pytestmark = gui


@pytest.fixture
def data(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    # A alone would give Beta the first shape: it is the commonest there
    series = ["Beta", "Beta", "Alpha", "Alpha", "Alpha", "Alpha", ""]
    table.add_rows(
        {
            "ID": [f"C{i}" for i in range(7)],
            "Group": ["A", "A", "A", "B", "B", "B", "B"],
            "Series": series,
            "Many": [f"v{i}" for i in range(7)],
            "MW": [str(200 + 10 * i) for i in range(7)],
            "pIC50": [str(5 + i / 4) for i in range(7)],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    return window


def shapes_drawn(renderer) -> dict[str, int]:
    return {layer.opts["symbol"]: len(layer.data) for layer in renderer._layers}


def test_each_value_has_a_shape_and_the_legend_names_it(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(x="MW", y="pIC50", shape="Series")
    assert shapes_drawn(panel.renderer) == {"o": 4, "s": 2, "x": 1}
    (section,) = panel.renderer.sections
    assert section.title == "Series"
    assert section.items == (("o", "Alpha (4)"), ("s", "Beta (2)"), ("x", "(blank) (1)"))
    panel.grab()  # the legend paints its shapes
    panel.set_spec(color="pIC50")  # a color of its own for each point, still by shape
    assert shapes_drawn(panel.renderer) == {"o": 4, "s": 2, "x": 1}
    assert len(panel.renderer.sections) == 2
    panel.set_spec(shape=None, color=None)
    assert shapes_drawn(panel.renderer) == {"o": 7}


def test_values_past_the_shapes_share_one() -> None:
    from chemsuite.apps.table.plots.shapes import OTHER_SHAPE, SHAPES, shape_of

    assert [shape_of(i, f"v{i}") for i in range(7)] == list(SHAPES)
    assert shape_of(7, "Other") == OTHER_SHAPE and shape_of(0, "Other") == SHAPES[0]


def test_a_selected_point_keeps_its_shape(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(x="MW", y="pIC50", shape="Series")
    oids = data.workspace.table.oids
    data.workspace.selection.set([int(oids[0]), int(oids[2])], "elsewhere")
    assert list(panel.renderer._overlay.data["symbol"]) == ["s", "o"]
    panel.set_spec(shape=None)
    assert len(panel.renderer._overlay.data) == 2


def test_the_panes_of_a_split_plot_agree_on_shapes(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(x="MW", y="pIC50", shape="Series", split="Group")
    a, b = (p.renderer for p in panel.trellis.panes)
    assert shapes_drawn(a) == {"s": 2, "o": 1} and shapes_drawn(b) == {"o": 3, "x": 1}
    (section,) = panel.trellis.legend.sections
    assert section.items[0] == ("o", "Alpha (4)")


@pytest.mark.parametrize("kind", ["line", "obspred", "histogram"])
def test_the_kinds_that_take_a_shape(data, kind) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(kind=kind, x="MW", y="pIC50", shape="Series")
    takes = kind != "histogram"
    shape = panel.controls.series.shape
    assert panel.controls.form.isRowVisible(shape) == takes
    assert panel.spec().shape == ("Series" if takes else None)
    assert panel.state()["shape"] == "Series"
    assert panel.controls.form.isRowVisible(panel.controls.legend) == takes
    if takes:
        assert len(shapes_drawn(panel.renderer)) == 3


def test_a_column_that_colors_and_shapes_is_explained_once(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(x="MW", y="pIC50", shape="Series", color="Series")
    (section,) = panel.renderer.sections
    assert [shape for shape, _label in section.items] == ["o", "s", "x"]
    assert len(set(section.colors)) == 3
    panel.grab()


def test_a_scatter_after_a_line_is_not_joined(data) -> None:
    panel = data.open_tool("scatter")
    panel.set_spec(kind="line", x="MW", y="pIC50")
    assert panel.renderer._lines
    line = panel.renderer._lines[0]
    panel.set_spec(kind="scatter")
    assert line.scene() is None and not hasattr(panel.renderer, "_lines")
