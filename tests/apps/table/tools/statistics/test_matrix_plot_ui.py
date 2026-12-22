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
"""The Correlation tab's heatmap: cells, their r, the order and the cell under the mouse."""

from __future__ import annotations

import numpy as np

from tests.gui import gui

pytestmark = gui


def test_cells_carry_r_and_map_back_to_the_matrix(qapp) -> None:
    from chemsuite.apps.table.tools.statistics import matrix_plot
    from chemsuite.apps.table.tools.statistics.matrix_plot import MatrixPlot

    r = np.array([[1.0, -0.8, np.nan], [-0.8, 1.0, 0.1], [np.nan, 0.1, 1.0]])
    n = np.array([[10, 9, 0], [9, 10, 8], [0, 8, 10]])
    plot = MatrixPlot()
    plot.set_matrix(("a", "b", "c"), r, n)
    texts = [i for i in plot._items if i.__class__.__name__ == "TextItem"]
    assert len(texts) == 7  # the two blank pairs carry no number
    image = next(i for i in plot._items if i.__class__.__name__ == "ImageItem")
    assert tuple(image.levels) == (0, 255)  # cells colored as the bar shows
    assert plot.cell_at(1.5, 0.5) == (0, 1) and plot.cell_at(3.1, 0.5) is None
    assert plot.tip(0, 1) == "a vs b\nr = -0.8000\nn = 9\nDouble-click to plot the pair."
    plot.order = np.array([2, 0, 1])  # drawn in another order: the matrix's own indices out
    assert plot.cell_at(0.5, 1.5) == (0, 2)

    many = np.eye(matrix_plot.MAX_TEXT + 1)
    plot.set_matrix(tuple("abcdefghijklmnopq"), many, many.astype(int))
    assert not [i for i in plot._items if i.__class__.__name__ == "TextItem"]
    plot.set_matrix((), np.empty((0, 0)), np.empty((0, 0)))
    assert plot.count == 0
