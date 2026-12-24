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
"""A plot's own background: what it draws in, saves and exports."""

from __future__ import annotations

import pytest

from tests.gui import gui

pytestmark = gui

NAVY = (10, 20, 80)
CREAM = (250, 240, 200)


@pytest.fixture(autouse=True)
def theme_ink():
    """The ink is the process's: leave it as found."""
    from chemsuite.apps.table.plotdata.ink import follow

    yield
    follow((255, 255, 255))


@pytest.fixture
def data(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    rows = {"ID": ["A", "B", "C"], "MW": ["100", "200", "300"], "pIC50": ["5", "6", "7"]}
    table.add_rows(rows, undoable=False)
    window._install(Workspace(table))
    return window


def ground(panel) -> tuple[int, ...]:
    return panel.plot_widget.backgroundBrush().color().getRgb()[:3]


def choose(picker, title: str) -> None:
    index = picker.findText(title)
    picker.setCurrentIndex(index)
    picker.activated.emit(index)


def test_a_chosen_background_is_drawn_with_ink_that_reads_on_it(data) -> None:
    panel = data.open_tool("scatter")
    theme = ground(panel)
    axis = panel.plot.getAxis("left")
    choose(panel.controls.background, "Black")
    assert ground(panel) == (0, 0, 0) and axis.pen().color().lightness() > 180
    choose(panel.controls.background, "White")
    assert ground(panel) == (255, 255, 255) and axis.pen().color().lightness() < 80
    panel.set_spec(background=list(NAVY))
    assert ground(panel) == NAVY and axis.pen().color().lightness() > 180
    choose(panel.controls.background, "Theme")
    assert ground(panel) == theme and panel.state()["background"] is None


def test_any_color_can_be_picked_and_canceling_keeps_the_last(data, monkeypatch) -> None:
    from PySide6.QtGui import QColor
    from PySide6.QtWidgets import QColorDialog

    panel = data.open_tool("scatter")
    picker = panel.controls.background
    monkeypatch.setattr(QColorDialog, "getColor", lambda *_a: QColor(*CREAM))
    choose(picker, "Choose Color…")
    assert ground(panel) == CREAM and picker.currentText() == "Custom"
    monkeypatch.setattr(QColorDialog, "getColor", lambda *_a: QColor())
    choose(picker, "Choose Color…")
    assert ground(panel) == CREAM and picker.currentText() == "Custom"
    choose(picker, "Black")
    assert picker.findText("Custom") < 0


def test_the_background_is_saved_and_a_damaged_one_is_the_themes(data) -> None:
    first = data.open_tool("scatter")
    first.set_spec(background=list(NAVY))
    state = first.state()
    assert state["background"] == list(NAVY)
    again = data.open_tool("scatter")
    again.set_state(state)
    assert again.spec().background == NAVY and ground(again) == NAVY
    for bad in ("navy", [1, 2], [0, 0, 999], [True, 0, 0], 7):
        again.set_state({**state, "background": bad})
        assert again.spec().background is None


@pytest.mark.parametrize("suffix", [".png", ".svg"])
def test_an_exported_picture_has_the_chosen_background(data, tmp_path, suffix) -> None:
    from PySide6.QtGui import QImage

    panel = data.open_tool("scatter")
    panel.set_spec(background=list(NAVY))
    path = tmp_path / f"plot{suffix}"
    panel.export(path)
    if suffix == ".svg":
        assert 'fill="#0a1450"' in path.read_text(encoding="utf-8")
    else:
        assert QImage(str(path)).pixelColor(2, 2).getRgb()[:3] == NAVY


def test_selecting_draws_in_the_plots_own_ink_not_the_last_plots(data, monkeypatch) -> None:
    from chemsuite.apps.table.plotdata.ink import ink

    dark = data.open_tool("scatter")
    dark.set_spec(background=[0, 0, 0])
    data.open_tool("histogram").set_spec(background=[255, 255, 255])
    assert not ink().dark
    seen = []
    monkeypatch.setattr(dark.renderer, "show_selection", lambda _oids: seen.append(ink().ground))
    data.workspace.selection.set([int(dark.oids()[0])], "elsewhere")
    assert seen == [(0, 0, 0)]


def test_a_3d_plot_takes_the_background(data, monkeypatch) -> None:
    from chemsuite.apps.table.plots.panel import PlotPanel

    monkeypatch.setattr(PlotPanel, "_3d_failed", lambda self: None)  # no GPU offscreen
    panel = data.open_tool("scatter")
    panel.set_spec(kind="scatter3d", background=list(NAVY))
    assert panel.view3d.ink.ground == NAVY and panel.view3d.ink.dark


@pytest.mark.parametrize("rgb", [(255, 255, 0), (128, 128, 128), (0, 0, 255), (255, 128, 0)])
def test_text_stands_out_on_strong_and_middling_colors(rgb) -> None:
    from chemsuite.apps.table.plotdata.ink import SEEN, _contrast, draw_on

    ink = draw_on(rgb)
    for color in (ink.text, ink.strong, ink.faint, ink.label):
        assert _contrast(color, rgb) >= SEEN
