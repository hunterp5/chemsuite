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
"""Reference lines and bands on a plot, and the confidence band of a fit."""

from __future__ import annotations

import json

import pyqtgraph as pg
import pytest
from PySide6.QtGui import QColor, QImage
from PySide6.QtWidgets import QGraphicsPolygonItem

from tests.gui import gui

pytestmark = gui


@pytest.fixture
def panel(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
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


def mark(axis, low, high=None, note="", color="gray") -> dict:
    return {"axis": axis, "low": low, "high": high, "note": note, "color": color}


def lines(items) -> list[pg.InfiniteLine]:
    return [item for item in items if isinstance(item, pg.InfiniteLine)]


def bands(items) -> list[pg.LinearRegionItem]:
    return [item for item in items if isinstance(item, pg.LinearRegionItem)]


def test_a_line_and_a_band_behind_the_points(panel) -> None:
    marks = [mark("y", 7, note="Potent {x}"), mark("x", 1.5, 2.5, "Best", "green")]
    panel.set_spec(references=marks)
    items = panel.references.items
    line, inside = lines(items)
    assert line.value() == 7 and line.angle == 0
    assert line.label.toPlainText() == "Potent {x}" and inside.label.toPlainText() == "Best"
    (band,) = bands(items)
    assert band.getRegion() == (1.5, 2.5)
    points = panel.renderer._layers[0].zValue()
    assert all(item.zValue() < points for item in items)
    panel.set_spec(references=[])
    assert not panel.references.items and line.scene() is None


def test_they_do_not_widen_the_view_or_take_clicks(panel) -> None:
    panel.plot_widget.scene().prepareForPaint()
    before = panel.view_box.viewRange()
    panel.set_spec(references=[mark("y", 500), mark("x", -100, 100)])
    panel.reset_view()
    panel.plot_widget.scene().prepareForPaint()
    for now, then in zip(panel.view_box.viewRange(), before, strict=True):
        assert now == pytest.approx(then)


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("axis", ["x", "y"])
def test_a_bands_note_is_inside_it(panel, qtbot, axis, reverse) -> None:
    look = {"low": 0, "high": 10, "reverse": reverse}
    panel.set_spec(axes={axis: look}, references=[mark(axis, 2, 8, "Here")])
    qtbot.wait(50)
    (line,) = lines(panel.references.items)
    (band,) = bands(panel.references.items)
    note = line.label.mapRectToScene(line.label.boundingRect())
    assert band.sceneBoundingRect().adjusted(-3, -3, 3, 3).contains(note)


def test_values_on_log_and_right_axes(panel) -> None:
    marks = [mark("y", 100), mark("right", 1000)]
    panel.set_spec(y="Sol", log_y=True, references=marks)
    (line,) = lines(panel.references.items)  # there is no right axis
    assert line.value() == 2
    panel.set_spec(y="P", log_y=False, right_y=["Sol"], references=marks[1:])
    (line,) = lines(panel.references.items)
    placed = panel.renderer.several.placing.place(1000)
    assert line.value() == pytest.approx(placed) and placed < 9


def test_every_pane_has_them(panel) -> None:
    panel.set_spec(split="Group", references=[mark("y", 7, note="Cutoff")])
    for pane in panel.trellis.panes:
        assert [line.value() for line in lines(pane.references.items)] == [7]


@pytest.mark.parametrize(
    ("kind", "axes"),
    [("bar", ["y"]), ("obspred", ["x", "y"]), ("golden_triangle", ["x", "y"]), ("radar", [])],
)
def test_only_on_axes_of_numbers(panel, kind, axes) -> None:
    marks = [mark("x", 2), mark("y", 7), mark("right", 5)]
    panel.set_spec(kind=kind, references=marks)
    assert [r.axis for r in panel.spec().references] == axes
    assert len(panel.state()["references"]) == 3  # the others wait for their axis


def test_the_dialog(panel, qtbot) -> None:
    panel.set_spec(references=[mark("y", 7, note="Potent")])
    button = panel.controls.references
    button.click()
    dialog = button.dialog
    dialog.add.click()
    row = dialog.rows[1]
    assert dialog.problem() == "" and len(panel.spec().references) == 1  # nothing typed yet
    qtbot.keyClicks(row.low, "6")
    row.shape.setCurrentIndex(1)
    qtbot.keyClicks(row.high, "5")
    assert "start below" in dialog.status.text() and not dialog.primary.isEnabled()
    row.high.selectAll()
    qtbot.keyClicks(row.high, "6.5")
    qtbot.keyClicks(row.note, "Fair")
    assert panel.state()["references"][1] == mark("y", 6, 6.5, "Fair")
    dialog.rows[0].remove.click()
    assert [r["note"] for r in panel.state()["references"]] == ["Fair"]
    dialog.reject()
    assert panel.state()["references"] == [mark("y", 7, note="Potent")]


def test_the_dialog_knows_a_log_axis(panel, qtbot) -> None:
    panel.set_spec(y="Sol", log_y=True)
    panel.controls.references.click()
    dialog = panel.controls.references.dialog
    row = dialog.rows[0]
    row.axis.setCurrentIndex(row.axis.findData("y"))
    qtbot.keyClicks(row.low, "-1")
    assert "above zero" in dialog.status.text()
    qtbot.keyClicks(row.low, "x")
    assert "not a number" in dialog.status.text()


def polygons(panel) -> list[QGraphicsPolygonItem]:
    return [i for i in panel.renderer._fit_lines if isinstance(i, QGraphicsPolygonItem)]


def test_a_fits_band_is_drawn_round_its_curve(panel) -> None:
    panel.set_spec(fit=True)
    assert not polygons(panel)
    panel.set_spec(fit_band=True)
    (band,) = polygons(panel)
    (curve,) = [i for i in panel.renderer._fit_lines if i is not band]
    x, y = curve.getData()
    middle = band.polygon().boundingRect().center()
    assert band.polygon().boundingRect().left() == x[0]
    assert y[0] < middle.y() < y[-1]
    panel.set_spec(color="Group")
    assert len(polygons(panel)) == 2 and band.scene() is None
    panel.set_spec(color=None, right_y=["Sol"])
    left, right = polygons(panel)
    top = right.polygon().boundingRect().bottom()
    assert top < 20  # drawn on the left axis's scale, not at a thousand


@pytest.mark.parametrize("suffix", [".png", ".svg"])
def test_exported(panel, tmp_path, suffix) -> None:
    marks = [mark("y", 7, note="Potent", color="red"), mark("x", 1.5, 2.5, "Best", "green")]
    panel.set_spec(references=marks)
    path = tmp_path / f"plot{suffix}"
    panel.export(path)
    if suffix == ".svg":
        text = path.read_text()
        assert "Potent" in text and "Best" in text and "#d64541" in text
        return
    image = QImage(str(path))
    found = {image.pixelColor(x, y).name() for x in range(image.width()) for y in range(0, 400, 1)
             if y < image.height()}  # fmt: skip
    assert QColor(214, 69, 65).name() in found


def test_they_reopen_with_the_document(panel) -> None:
    marks = [mark("y", 7, note="Potent", color="red"), mark("right", 1, 2)]
    panel.set_spec(references=marks, fit=True, fit_band=True)
    state = json.loads(json.dumps(panel.state()))
    panel.set_spec(references=[], fit_band=False)
    panel.set_state(state)
    assert panel.state()["references"] == marks and panel.spec().fit_band
