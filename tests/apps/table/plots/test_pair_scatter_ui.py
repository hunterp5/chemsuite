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

from __future__ import annotations

import time

import numpy as np
import pytest

from chemsuite.apps.table.plots.pair_scatter import PairScatter
from tests.gui import gui

pytestmark = gui


@pytest.fixture
def scatter(qtbot):
    widget = PairScatter()
    qtbot.addWidget(widget)
    widget.resize(500, 400)
    widget.show()
    qtbot.waitExposed(widget)
    widget.set_axes("Similarity", "|Δ|")
    widget.set_pairs(
        np.array([0.5, 0.7, 0.9, 0.95]), np.array([0.2, 2.0, 0.1, 3.0]), np.array([1, 2, 3, np.nan])
    )
    widget.plot.getViewBox().setRange(xRange=(0.4, 1.0), yRange=(0.0, 3.2), padding=0)
    return widget


def test_the_point_under_the_mouse_is_found_within_a_few_pixels(scatter) -> None:
    box = scatter.plot.getViewBox()
    on = box.mapViewToScene(pg_point(0.9, 0.1))
    assert scatter.nearest(on) == 2
    sx, sy = box.viewPixelSize()
    near = box.mapViewToScene(pg_point(0.9 + 4 * sx, 0.1))
    far = box.mapViewToScene(pg_point(0.9 + 30 * sx, 0.1 + 30 * sy))
    assert scatter.nearest(near) == 2 and scatter.nearest(far) is None


def test_clicking_a_point_says_which_pair_and_rings_it(scatter, qtbot) -> None:
    from PySide6.QtCore import Qt

    box = scatter.plot.getViewBox()
    view_pos = scatter.plot_widget.mapFromScene(box.mapViewToScene(pg_point(0.7, 2.0)))
    with qtbot.waitSignal(scatter.picked, timeout=2000) as picked:
        qtbot.mouseClick(scatter.plot_widget.viewport(), Qt.MouseButton.LeftButton, pos=view_pos)
    assert picked.args == [1]
    assert scatter.rings.data["x"].tolist() == [0.7]
    scatter.show_picked([0, 3, 99])  # chosen elsewhere; out of range ignored
    assert sorted(scatter.rings.data["x"].tolist()) == [0.5, 0.95]


def test_guides_and_quadrant_labels(scatter) -> None:
    scatter.set_guides(0.8, 1.0, ["TL", "TR", "BL", "BR"])
    assert len(scatter._guides) == 2
    texts = {label.textItem.toPlainText(): label.pos() for label, _sx, _sy in scatter._labels}
    assert texts["TR"].x() > 0.8 and texts["TR"].y() > 1.0
    assert texts["BL"].x() < 0.8 and texts["BL"].y() < 1.0
    scatter.set_guides(None, None)
    assert scatter._guides == [] and scatter._labels == []


def test_the_labels_do_not_stretch_the_automatic_range(qtbot) -> None:
    widget = PairScatter()
    qtbot.addWidget(widget)
    widget.resize(500, 400)
    widget.show()
    qtbot.waitExposed(widget)
    widget.set_axes("Similarity", "|Δ|")
    widget.set_pairs(np.array([0.5, 0.9]), np.array([0.2, 2.0]), np.array([1.0, 2.0]))
    widget.set_guides(0.7, 1.0, ["TL", "TR", "BL", "BR"])
    for _ in range(5):  # each placement would widen the range again
        qtbot.wait(50)
        widget.plot.getViewBox().updateAutoRange()
    assert "0.001" not in widget.plot.getAxis("bottom").labelString()  # ticks of 0.5, not 500
    (x0, x1), (y0, y1) = widget.plot.getViewBox().viewRange()
    assert 0.3 < x0 < 0.5 < 0.9 < x1 < 1.1 and -0.5 < y0 < 0.2 < 2.0 < y1 < 2.5


def test_two_hundred_thousand_pairs_draw_quickly(scatter) -> None:
    rng = np.random.default_rng(0)
    n = 200_000
    start = time.perf_counter()
    scatter.set_pairs(rng.random(n), rng.random(n) * 3, rng.random(n))
    assert time.perf_counter() - start < 5.0
    assert len(scatter.points.data) == n


def test_box_and_lasso_choose_the_pairs_inside(scatter, qtbot) -> None:
    from PySide6.QtCore import Qt

    none = Qt.KeyboardModifier.NoModifier
    with qtbot.waitSignal(scatter.chosen, timeout=1000) as boxed:
        scatter.view_box.boxSelected.emit(0.6, 0.0, 1.0, 2.5, none)
    assert boxed.args[0].tolist() == [1, 2] and boxed.args[1] == none
    assert sorted(scatter.rings.data["x"].tolist()) == [0.7, 0.9]
    loop = np.array([(0.8, 0.0), (1.0, 0.0), (1.0, 3.2), (0.9, 3.2)])
    with qtbot.waitSignal(scatter.chosen, timeout=1000) as lassoed:
        scatter.view_box.lassoSelected.emit(loop, none)
    assert lassoed.args[0].tolist() == [2, 3]


def test_modes_colors_and_export(scatter, tmp_path) -> None:
    scatter.set_mode("lasso")
    assert scatter.mode == "lasso" and scatter.view_box.mode == "lasso"
    scatter.set_color_map("plasma")
    assert scatter.cmap == "plasma" and len(scatter.points.data) == 4
    scatter.set_color_map("no such map")
    assert scatter.cmap == "viridis"
    for name in ("map.png", "map.svg"):
        scatter.export(tmp_path / name)
        assert (tmp_path / name).stat().st_size > 0


def test_hovering_a_point_shows_its_two_drawings_on_a_card(scatter) -> None:
    from PySide6.QtGui import QImage

    from chemsuite.apps.table.plots.pair_scatter import PICTURE_GAP

    def picture(width: int) -> QImage:
        image = QImage(width * 2, 40, QImage.Format.Format_ARGB32_Premultiplied)
        image.setDevicePixelRatio(2.0)
        return image

    asked = []

    def source(i, options, size):
        asked.append(size)
        return f"pair {i}", ["line"], [picture(60), None, picture(80)]

    scatter.card_source = source
    box = scatter.plot.getViewBox()
    scatter._moved(box.mapViewToScene(pg_point(0.9, 0.1)))
    assert scatter.card.isVisible() and scatter.hovered == 2
    assert scatter.card.text.text() == "pair 2\nline" and asked[-1].width() == 140  # medium
    image = scatter.card.image.pixmap()
    assert image.deviceIndependentSize().width() == 60 + PICTURE_GAP + 80  # None left out
    scatter._moved(box.mapViewToScene(pg_point(0.6, 3.0)))  # nowhere near a point
    assert not scatter.card.isVisible() and scatter.hovered is None
    # pinned beside the ringed pairs ("selected"), none when there are too many
    scatter.set_card_state({"when": "selected"})
    scatter.show_picked([1, 2])
    assert sorted(scatter.pinned.cards) == [1, 2]
    scatter._moved(box.mapViewToScene(pg_point(0.9, 0.1)))
    assert not scatter.card.isVisible()  # no hover card
    scatter.show_picked(range(4))
    scatter.set_card_state({"when": "both", "structure": False})
    assert asked[-1] is None and len(scatter.pinned.cards) == 4
    scatter.set_card_state({"when": "off"})
    assert scatter.pinned.cards == {} and scatter.card_state()["when"] == "off"


def pg_point(x: float, y: float):
    from PySide6.QtCore import QPointF

    return QPointF(x, y)
