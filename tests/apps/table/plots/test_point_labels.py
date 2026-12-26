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
"""Labels beside a plot's points, from a column."""

from __future__ import annotations

import json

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
            "ID": ["A1", "A1", "B2", "B2", "C3", "C4"],
            "Group": ["g", "h", "g", "h", "g", "h"],
            "X": ["1", "1", "2", "2", "4", "4"],
            "P": ["5", "6", "6", "7", "8", "9"],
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


def labels(holder) -> list[str]:
    return sorted(item.textItem.toPlainText() for item in holder.labels.items)


def boxes(holder) -> list:
    return [i.mapRectToScene(i.boundingRect()) for i in holder.labels.items]


def settle(panel, qtbot) -> None:
    qtbot.waitUntil(lambda: not panel.labels._timer.isActive())
    panel.plot_widget.scene().prepareForPaint()
    panel.plot_widget.grab()
    qtbot.waitUntil(lambda: not panel.labels._timer.isActive())


def test_points_are_named_beside_themselves(panel, qtbot) -> None:
    panel.set_spec(label_column="ID")
    settle(panel, qtbot)
    assert labels(panel) == ["A1", "A1", "B2", "B2", "C3", "C4"]
    found = boxes(panel)
    assert not any(a.intersects(b) for i, a in enumerate(found) for b in found[:i])
    for item, box in zip(panel.labels.items, found, strict=True):
        point = panel.view_box.mapViewToScene(item.pos())
        assert not box.contains(point)
        assert box.adjusted(-15, -15, 15, 15).contains(point)
    panel.set_spec(label_column=None)
    assert not panel.labels.items


def test_a_number_column_too(panel, qtbot) -> None:
    panel.set_spec(label_column="Sol")
    settle(panel, qtbot)
    assert "1010" in labels(panel)


def test_only_the_selected(panel, qtbot) -> None:
    panel.set_spec(label_column="ID", labels_selected=True)
    settle(panel, qtbot)
    assert labels(panel) == []
    panel.selection.set([int(panel.table.oids[4])], "elsewhere")
    settle(panel, qtbot)
    assert labels(panel) == ["C3"]
    panel.set_spec(labels_selected=False)
    settle(panel, qtbot)
    assert len(labels(panel)) == 6 and panel.labels.items[0].textItem.toPlainText() == "C3"


def test_placed_again_after_a_zoom(panel, qtbot) -> None:
    panel.set_spec(label_column="ID")
    settle(panel, qtbot)
    panel.view_box.setRange(xRange=(3.5, 4.5), yRange=(7, 10), padding=0)
    settle(panel, qtbot)
    assert labels(panel) == ["C3", "C4"]


def test_a_mean_is_named_when_its_rows_agree(panel, qtbot) -> None:
    panel.set_spec(label_column="ID", error_bars="sd")
    settle(panel, qtbot)
    assert labels(panel) == ["A1", "B2"]  # at X = 4 the rows are C3 and C4
    means = panel.renderer.errors.means
    assert {i.pos().y() for i in panel.labels.items} == set(means.y[:2])


def test_the_legend_is_kept_clear(panel, qtbot) -> None:
    panel.set_spec(label_column="ID", color="Group")
    settle(panel, qtbot)
    legend = panel.renderer.legend
    area = legend.mapRectToScene(legend.boundingRect())
    assert not any(box.intersects(area) for box in boxes(panel))


@pytest.mark.parametrize("reverse", [False, True])
def test_reversed_axes(panel, qtbot, reverse) -> None:
    look = {"reverse": reverse}
    panel.set_spec(label_column="ID", axes={"x": look, "y": look})
    settle(panel, qtbot)
    for item, box in zip(panel.labels.items, boxes(panel), strict=True):
        point = panel.view_box.mapViewToScene(item.pos())
        assert box.adjusted(-15, -15, 15, 15).contains(point)


def test_each_pane_names_its_own(panel, qtbot, tmp_path) -> None:
    panel.set_spec(label_column="ID", split="Group")
    panel.export(tmp_path / "now.svg")  # before the moment of quiet
    assert (tmp_path / "now.svg").read_text().count("C4") == 1
    first, second = panel.trellis.panes
    assert labels(first) == ["A1", "B2", "C3"] and labels(second) == ["A1", "B2", "C4"]
    panel.set_spec(split=None)
    assert not first.labels.items


def test_saved_with_the_document(panel) -> None:
    panel.set_spec(label_column="ID", labels_selected=True)
    state = json.loads(json.dumps(panel.state()))
    panel.set_spec(label_column=None, labels_selected=False)
    panel.set_state(state)
    assert panel.spec().label_column == "ID" and panel.spec().labels_selected
    panel.set_spec(kind="density")
    assert panel.spec().label_column is None and panel.state()["label_column"] == "ID"
