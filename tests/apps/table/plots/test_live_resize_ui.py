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
"""A plot being resized stretches its last drawing and draws properly once it settles."""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg

from tests.gui import gui

pytestmark = gui


class CountedScatter(pg.ScatterPlotItem):
    paints = 0

    def paint(self, *args) -> None:
        type(self).paints += 1
        super().paint(*args)


def test_points_are_drawn_once_per_resize_not_once_per_step(qtbot) -> None:
    from chemsuite.apps.table.plots.live_resize import LivePlotWidget

    plot = LivePlotWidget()
    qtbot.addWidget(plot)
    rng = np.random.default_rng(0)
    plot.addItem(CountedScatter(x=rng.random(500), y=rng.random(500), size=4))
    plot.resize(400, 300)
    plot.show()
    qtbot.waitExposed(plot)
    qtbot.waitUntil(lambda: not plot.resizing)

    CountedScatter.paints = 0
    for step in range(1, 7):  # a drag of the pane's edge, within the stretch allowed
        plot.resize(400 + step * 5, 300)
        qtbot.wait(1)
    assert plot.resizing
    assert CountedScatter.paints == 1  # the picture taken at the first step

    qtbot.waitUntil(lambda: not plot.resizing)
    qtbot.wait(20)
    assert CountedScatter.paints == 2  # drawn properly at the final size
    assert plot.sceneRect().width() == plot.viewport().width()


def test_a_long_resize_draws_properly_on_its_way(qtbot) -> None:
    from chemsuite.apps.table.plots.live_resize import LivePlotWidget

    plot = LivePlotWidget()
    qtbot.addWidget(plot)
    plot.addItem(CountedScatter(x=[0, 1], y=[0, 1], size=4))
    plot.resize(400, 300)
    plot.show()
    qtbot.waitExposed(plot)
    qtbot.waitUntil(lambda: not plot.resizing)

    CountedScatter.paints = 0
    for width in (420, 440, 600):  # the last is stretched over 20%
        plot.resize(width, 300)
        qtbot.wait(1)
    assert CountedScatter.paints == 2
    assert plot.sceneRect().width() == plot.viewport().width()
