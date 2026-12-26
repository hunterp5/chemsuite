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
"""The Box Plot's shapes and points."""

from __future__ import annotations

import numpy as np
import pytest
from PySide6.QtCore import Qt

from tests.gui import gui

pytestmark = gui
NONE = Qt.KeyboardModifier.NoModifier


@pytest.fixture
def panel(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    rng = np.random.default_rng(7)
    table = Table()
    table.add_rows(
        {
            "Series": ["a"] * 60 + ["b"] * 40 + ["c"] * 3,
            "P": [f"{v:.3f}" for v in np.concatenate([rng.normal(6, 1, 100), [5, 6, 7]])],
            "Half": ["x", "y"] * 51 + ["x"],
        },
        undoable=False,
    )
    window._install(Workspace(table))
    window.resize(1200, 800)
    window.show()
    panel = window.open_tool("box")
    panel.set_spec(x="Series", y="P")
    return panel


def selected(panel) -> set[int]:
    return set(panel.selection.oids)


def rows_of(panel, group: int) -> set[int]:
    drawn = panel.renderer
    return set(drawn.oids[drawn.codes == group].tolist())


def overlaps(panel) -> int:
    """How many pairs of points of the first group are nearer than a marker, on screen."""
    drawn = panel.renderer
    mine = drawn.codes == 0
    sx, sy = panel.view_box.viewPixelSize()
    x, y = drawn.x[mine] / sx, drawn.y[mine] / sy
    apart = np.hypot(x[:, None] - x, y[:, None] - y)[np.triu_indices(len(x), 1)]
    return int((apart < drawn.point_size - 0.5).sum())


@pytest.mark.parametrize("points", ["strip", "swarm", "none"])
@pytest.mark.parametrize("shape", ["box", "violin", "both", "none"])
def test_every_shape_with_every_points(panel, shape, points) -> None:
    panel.set_spec(box_shape=shape, box_points=points)
    drawn = panel.renderer
    violins = [v is not None for v in drawn.violins]
    assert violins == ([True, True, False] if shape in ("violin", "both") else [False] * 3)
    items = {"box": 2, "violin": 2, "both": 4, "none": 0}[shape]
    assert len(drawn._shape_items) == items + 1  # and what keeps each group its place
    panel.plot.scene().prepareForPaint()  # the view fits its data only now
    (left, right), _y = panel.view_box.viewRange()
    assert left + right == pytest.approx(2.0, abs=0.15)  # the three groups in the middle
    assert len(drawn._layers) == (points != "none")
    assert (np.round(drawn.x) == drawn.codes).all()  # each point in its own group's place
    panel.selection.set(list(rows_of(panel, 1)), "test")
    assert len(drawn._overlay.data) == 40  # the selected rows show, with or without points
    state = panel.controls.state()
    assert (state["box_shape"], state["box_points"]) == (shape, points)


def test_the_first_box_plot_looks_as_it_always_did(panel) -> None:
    assert (panel.spec().box_shape, panel.spec().box_points) == ("box", "strip")


@pytest.mark.parametrize("shape", ["box", "violin", "both"])
def test_without_points_a_click_takes_the_group(panel, shape) -> None:
    panel.set_spec(box_shape=shape, box_points="none")
    middle = panel.renderer.stats[1].median
    panel.view_box.clicked.emit(1.02, middle, NONE)
    assert selected(panel) == rows_of(panel, 1)
    panel.view_box.clicked.emit(1.5, middle, NONE)
    assert selected(panel) == set()
    hover = panel.renderer.hover(panel.table, 0.0, panel.renderer.stats[0].median, 0.01, 0.01)
    assert hover.oid is None and hover.title.startswith("a") and "median" in hover.lines[0]
    # a rectangle over part of a shape takes the group's rows with values in it
    panel.view_box.boxSelected.emit(0.9, 0.0, 1.1, middle, NONE)
    drawn = panel.renderer
    low = drawn.oids[(drawn.codes == 1) & (drawn.y <= middle)]
    assert selected(panel) == set(low.tolist())


def test_a_violin_is_clicked_only_inside_its_outline(panel) -> None:
    panel.set_spec(box_shape="violin", box_points="none")
    outline = panel.renderer.violins[0]
    panel.view_box.clicked.emit(0.33, float(outline.at[1]), NONE)  # beside its thin end
    assert selected(panel) == set()


def test_a_swarm_is_laid_out_for_the_plot_and_again_after_a_resize(panel, qtbot) -> None:
    panel.set_spec(box_shape="none", box_points="swarm")
    panel.renderer.lay_out_again()
    panel.reset_view()
    qtbot.wait(50)
    assert overlaps(panel) == 0
    before = panel.renderer.x.copy()
    panel.view_box.scaleBy((0.5, 0.5))
    qtbot.wait(200)
    np.testing.assert_array_equal(panel.renderer.x, before)  # zooming moves nothing
    panel.reset_view()
    panel.selection.set([int(panel.renderer.oids[0])], "test")
    panel.window().resize(1200, 420)
    qtbot.waitUntil(lambda: not np.array_equal(panel.renderer.x, before))
    drawn = panel.renderer
    assert overlaps(panel) <= 2
    assert drawn._overlay.data["x"][0] == drawn.x[0]  # the marked point moved along


def test_a_swarm_in_panes(panel, qtbot) -> None:
    panel.set_spec(box_shape="both", box_points="swarm", split="Half")
    assert len(panel.trellis.panes) == 2
    qtbot.wait(250)
    for pane in panel.trellis.panes:
        assert (np.round(pane.renderer.x) == pane.renderer.codes).all()
        assert len(np.unique(pane.renderer.x)) > 3


def test_on_a_log_axis_the_violin_is_that_of_the_logs(panel) -> None:
    panel.set_spec(box_shape="violin", log_y=True)
    drawn = panel.renderer
    mine = drawn.y[drawn.codes == 0]
    assert drawn.violins[0].at[-1] == pytest.approx(np.log10(10 ** mine.max()))
    assert mine.max() < 1.1


@pytest.mark.parametrize("kind", ["png", "svg", "pdf"])
def test_exported(panel, tmp_path, kind) -> None:
    panel.set_spec(box_shape="both", box_points="swarm")
    path = tmp_path / f"box.{kind}"
    assert panel.export(path) and path.stat().st_size > 1000
