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
"""Several Y columns on one plot, on one axis or two."""

from __future__ import annotations

import numpy as np
import pytest

from tests.gui import gui

pytestmark = gui


@pytest.fixture
def panel(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "ID": ["A", "A", "B", "B", "C", "C"],
            "Group": ["g", "h", "g", "h", "g", "h"],
            "X": ["1", "1", "2", "2", "4", "4"],
            "P": ["5", "6", "6", "7", "8", "9"],
            "Q": ["4", "5", "", "6", "7", "7.5"],
            "Sol": ["10", "20", "100", "200", "1000", "1010"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    window.resize(1200, 800)
    window.show()
    panel = window.open_tool("scatter")
    panel.set_spec(x="X", y="P")
    return panel


def rows(panel) -> list[int]:
    return [int(o) for o in panel.table.oids]


def right(panel):
    return panel.plot.getAxis("right")


def points_of(panel, name: str) -> np.ndarray:
    found = panel.renderer.several
    return np.flatnonzero(found.series == found.names.index(name))


def test_columns_on_the_same_axis(panel) -> None:
    panel.set_spec(more_y=["Q"])
    renderer = panel.renderer
    assert len(renderer.oids) == 11 and "11 points of 2 columns · 1 without" in (
        panel.summary.text()
    )
    assert renderer.y[points_of(panel, "Q")].tolist() == [4, 5, 6, 7, 7.5]
    assert not right(panel).isVisible()
    assert panel.plot.getAxis("left").labelText == "P, Q" and panel.title() == "P, Q vs X"
    (section,) = renderer.sections
    assert [label for _rgb, label in section.items] == ["P", "Q"]
    assert len({rgb for rgb, _label in section.items}) == 2
    panel.set_spec(more_y=[])
    assert renderer.several is None and len(renderer.oids) == 6


@pytest.mark.parametrize("log_y", [False, True])
def test_a_right_hand_point_is_level_with_its_value_on_the_right_axis(panel, qtbot, log_y) -> None:
    panel.set_spec(right_y=["Sol"], log_y=log_y)
    qtbot.wait(50)
    axis, box = right(panel), panel.view_box
    assert axis.isVisible() and axis.labelText == "Sol" and axis.logMode == log_y
    for zoomed in (False, True):
        if zoomed:
            box.setRange(yRange=(5.5, 7) if not log_y else (0.75, 0.85), padding=0)
        low, high = axis.range
        (_x, (bottom, top)) = box.viewRange()
        for i, value in zip(points_of(panel, "Sol"), (10, 20, 100, 200, 1000, 1010), strict=True):
            value = np.log10(value) if log_y else value
            on_axis = (value - low) / (high - low)
            drawn = (panel.renderer.y[i] - bottom) / (top - bottom)
            assert on_axis == pytest.approx(drawn)
    assert axis.grid is False, "one set of grid lines"
    panel.set_spec(right_y=[])
    assert not axis.isVisible()


def test_a_row_is_selected_once_from_any_of_its_points(panel) -> None:
    panel.set_spec(right_y=["Sol"])
    renderer, oids = panel.renderer, rows(panel)
    assert renderer.hit_box(0, 0, 10, 100).tolist() == oids
    square = np.array([[0, 0], [10, 0], [10, 100], [0, 100]], dtype=float)
    assert renderer.hit_lasso(square).tolist() == oids
    i = points_of(panel, "Sol")[2]  # row 2, on the right axis
    assert renderer.hit_point(renderer.x[i], renderer.y[i], 0.001, 0.001).tolist() == [oids[2]]
    panel.selection.set([oids[2]], "elsewhere")
    assert len(renderer._overlay.data) == 2, "both of its points are marked"
    lines = panel.card_content(oids[2]).lines
    assert "P: 6" in lines and "Sol: 100" in lines


def test_a_row_has_one_pinned_card(panel, monkeypatch) -> None:
    panel.set_spec(more_y=["Q"], right_y=["Sol"])
    pinned = []
    monkeypatch.setattr(panel.pinned, "show", lambda points, _content: pinned.append(points))
    panel._pin([(3, 1.0, 2.0), (4, 1.0, 1.0), (3, 1.0, 9.0)])
    assert pinned == [[(3, 1.0, 2.0), (4, 1.0, 1.0)]]


def test_a_fit_is_in_its_columns_own_units(panel) -> None:
    panel.set_spec(y="Sol", fit=True)
    alone = panel.summary.text().split(" points · ")[1]
    curve = panel.renderer._fit_lines[0].yData
    panel.set_spec(y="P", right_y=["Sol"])
    assert f"Sol: {alone}" in panel.summary.text()
    found = panel.renderer.several
    assert found.placing.value(panel.renderer._fit_lines[1].yData) == pytest.approx(curve)


def test_error_bars_are_in_their_columns_own_units(panel) -> None:
    panel.set_spec(right_y=["Sol"], error_bars="sd")
    means = panel.renderer.errors.means
    assert means.n.tolist() == [2] * 6
    at = [i for i in range(6) if panel.renderer.several.series[means.first[i]] == 1]
    hover = panel.renderer._hover_mean(panel.table, at[1])
    assert hover.lines == ("X: 2", "Sol: 150 ± 70.7", "SD, n = 2")
    panel.set_spec(error_bars="column", error_column="Q")
    assert "need a single Y column" in panel.summary.text()
    assert not panel.controls.form.isRowVisible(panel.controls.series.error_column)


def test_a_line_for_each_column(panel) -> None:
    panel.set_spec(kind="line", more_y=["Q"], right_y=["Sol"])
    assert len(panel.renderer._lines) == 3
    placing = panel.renderer.several.placing
    assert placing.value(panel.renderer._lines[2].yData) == pytest.approx([15, 150, 1005])


def test_shapes_count_rows_not_points(panel) -> None:
    panel.set_spec(right_y=["Sol"], shape="Group")
    shapes = panel.renderer.sections[-1]
    assert [label for _shape, label in shapes.items] == ["g (3)", "h (3)"]


def test_the_panes_share_the_right_axis(panel, qtbot) -> None:
    panel.set_spec(right_y=["Sol"], right_label="Solubility", split="Group")
    qtbot.wait(50)
    trellis = panel.trellis
    g, h = trellis.panes
    assert g.renderer.several.placing == h.renderer.several.placing
    assert trellis.right_title.text == "Solubility"
    trellis.resize(300, 900)  # one above the other: nothing is to the right of either
    assert trellis.columns == 1
    assert all(p.plot.getAxis("right").isVisible() for p in trellis.panes)
    trellis.resize(900, 300)
    assert trellis.columns == 2
    assert not g.plot.getAxis("right").isVisible() and h.plot.getAxis("right").isVisible()
    assert g.box.width() == pytest.approx(h.box.width(), abs=1)
    panel.set_spec(free_y=True)
    assert all(p.plot.getAxis("right").isVisible() for p in trellis.panes)
    assert g.box.width() == pytest.approx(h.box.width(), abs=1)
    panel.set_spec(right_y=[])
    assert not any(p.plot.getAxis("right").isVisible() for p in trellis.panes)
    assert not trellis.right_title.text


def test_the_settings(panel) -> None:
    controls, form = panel.controls, panel.controls.form
    panel.set_spec(color="Group")
    assert form.isRowVisible(controls.color) and not form.isRowVisible(controls.right_label)
    controls.series.right_y._toggle("Sol", True)
    assert not form.isRowVisible(controls.color) and form.isRowVisible(controls.right_label)
    assert form.isRowVisible(controls.legend)
    assert panel.spec().color is None and panel.state()["color"] == "Group"
    controls.series.more_y._toggle("Sol", True)
    assert panel.spec().more_y == ("Sol",) and panel.spec().right_y == ()
    controls.series.more_y._fill()
    offered = [a.text() for a in controls.series.more_y._menu.actions()]
    assert "Sol" in offered and "P" not in offered, "P is Y already"
    panel.set_spec(y="Sol")
    assert panel.spec().ys == ("Sol",)
    panel.set_spec(kind="histogram")
    assert not panel.spec().several and not form.isRowVisible(controls.series.more_y)


def test_the_columns_are_saved_and_a_gone_one_is_dropped(panel) -> None:
    panel.set_spec(more_y=["Q"], right_y=["Sol"], right_label="S", color="Group")
    saved = panel.state()
    panel.set_spec(more_y=[], right_y=[], right_label="", color=None)
    panel.set_state(saved)
    spec = panel.spec()
    assert (spec.more_y, spec.right_y, spec.right_label) == (("Q",), ("Sol",), "S")
    panel.set_state(saved | {"right_y": ["gone"], "more_y": []})
    assert not panel.spec().several and panel.spec().color == "Group"


def test_no_rows_and_a_single_value(panel) -> None:
    from chemsuite.apps.table.plotdata.several_y import several_y

    none = np.empty(0, dtype=np.int64)
    args = (panel.table, "X", ("P",), ("Sol",))
    assert not len(several_y(*args, none, None, log_x=False, log_y=False).oids)
    one = several_y(*args, panel.table.oids[:1], None, log_x=False, log_y=False)
    assert one.placed.tolist() == [5, 5] and one.placing.value(5.0) == 10
