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
"""Several plots on one page: what a split plot (:mod:`.trellis`) and a scatter matrix
(:mod:`.matrix`) share.

Each pane is a pyqtgraph plot with a renderer of its own. The panes are placed by the page, not by a
layout, and their ranges are copied from one to the others rather than linked: pyqtgraph's links
line plots up by where they are on screen, which in a grid makes the ranges differ.
"""

from __future__ import annotations

from collections.abc import Callable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass, replace

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QEvent, QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFontMetricsF, QPainter

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER
from chemsuite.apps.table.plotdata.data import numbers
from chemsuite.apps.table.plotdata.facets import Facet
from chemsuite.apps.table.plotdata.ink import Ink, ink

from .legend import ColorScale, PlotLegend, Section
from .live_resize import LiveView
from .log_axis import PlotAxis
from .point_labels import PointLabels
from .references import ReferenceLines
from .renderers import DensityRenderer, HistogramRenderer
from .right_axis import RightAxis
from .scatter import ScatterRenderer
from .spec import DOSE, Hover, PlotSpec
from .view_box import ZOOM, SelectViewBox
from .waterfall import WaterfallRenderer

#: the renderers that say what their colors mean, so a split plot can gather one legend
LEGENDED = (ScatterRenderer, HistogramRenderer, WaterfallRenderer)

MARGIN = 6.0  # round the whole grid
GAP = 8.0  # between panes
TITLE = 26.0  # the plot's title
CAPTION = 20.0  # an axis title
LEFT_AXIS = 50.0  # the outer panes' tick labels
BOTTOM_AXIS = 22.0
INNER_AXIS = 1.0  # the others' bare line
LEAST = 10.0  # a pane's smallest side, however small the plot
TITLE_POINTS = 12

NOTHING = Facet("", np.empty(0, dtype=np.int64))


class Caption(pg.GraphicsWidget):
    """One line of centered text, shortened to fit: a pane's header or a title."""

    clicked = Signal(object)  # the modifiers held

    def __init__(self, parent: pg.GraphicsWidget, *, vertical: bool = False) -> None:
        super().__init__()
        self.setParentItem(parent)
        self.vertical = vertical
        self.text = ""
        self._ink = ink()
        self.band = False  # a tint behind the text, for a header

    def show_text(self, text: str, points: int | None = None) -> None:
        self.text, self._ink = text, ink()
        font = self.font()
        if points is not None:
            font.setPointSize(points)
        self.setFont(font)
        self.setVisible(bool(text))
        self.update()

    def paint(self, painter: QPainter, *_args) -> None:
        width, height = self.size().width(), self.size().height()
        if self.band:
            painter.fillRect(QRectF(0, 0, width, height), QColor(*self._ink.faint, 45))
        painter.setFont(self.font())
        painter.setPen(QColor(*self._ink.text))
        if self.vertical:
            painter.translate(0, height)
            painter.rotate(-90)
            width, height = height, width
        text = QFontMetricsF(self.font()).elidedText(
            self.text, Qt.TextElideMode.ElideRight, max(width - 4, 0)
        )
        painter.drawText(QRectF(0, 0, width, height), Qt.AlignmentFlag.AlignCenter, text)

    def mouseClickEvent(self, ev) -> None:
        if self.band and ev.button() == Qt.MouseButton.LeftButton:
            ev.accept()
            self.clicked.emit(ev.modifiers())


class Canvas(pg.GraphicsWidget):
    """What the panes stand on: as large as the view, and says when that changes."""

    resized = Signal()

    def resizeEvent(self, ev) -> None:
        super().resizeEvent(ev)
        self.resized.emit()


@dataclass
class Pane:
    plot: pg.PlotItem
    box: SelectViewBox
    header: Caption
    references: ReferenceLines
    labels: PointLabels
    renderer: object | None = None
    facet: Facet = NOTHING


class PaneGrid(LiveView):
    """Panes on a canvas; :class:`~.panel.PlotPanel` treats a page of them as a renderer."""

    #: rows clicked, boxed, lassoed or picked by a pane's header, and the modifiers held
    chosen = Signal(object, object)
    #: what is under the mouse (a :class:`Hover`, or None)
    hovered = Signal(object)
    #: the panes moved, or show another part of the data
    moved = Signal()

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.canvas = Canvas()
        self.panes: list[Pane] = []  # those drawn
        self._made: list[Pane] = []  # and those kept for later
        self.spec = PlotSpec()
        self.table: Table | None = None
        self.legend: PlotLegend | None = None
        self.mode = ZOOM
        self._following = True  # the view fits the data until the user pans or zooms
        self._syncing = False
        self.title = Caption(self.canvas)
        self.setCentralItem(self.canvas)
        self.canvas.resized.connect(self._resized)
        self.scene().sigMouseMoved.connect(self._mouse_moved)

    # -- what each page does its own way --------------------------------------------------------
    @property
    def oids(self) -> np.ndarray:
        """The rows of every pane."""
        raise NotImplementedError

    def clear(self) -> None:
        raise NotImplementedError

    def build(
        self, table: Table, spec: PlotSpec, oids: np.ndarray, renderer: Callable, colors: Ink
    ) -> str:
        """Draw *spec*; returns the status."""
        raise NotImplementedError

    def _arrange(self) -> None:
        """Place the panes, the titles and the legend."""
        raise NotImplementedError

    def fit(self) -> None:
        """Fit every pane to the data."""
        raise NotImplementedError

    def _range_changed(self, moved: Pane) -> None:
        """The user panned or zoomed *moved*: the others follow."""
        raise NotImplementedError

    # -- the panes ------------------------------------------------------------------------------
    def _resized(self) -> None:
        self._arrange()

    def _new_pane(self) -> Pane:
        box = SelectViewBox()
        axes = {"bottom": PlotAxis("bottom"), "left": PlotAxis("left"), "right": RightAxis()}
        plot = pg.PlotItem(viewBox=box, axisItems=axes)
        plot.setParentItem(self.canvas)
        plot.setMenuEnabled(False)
        plot.hideButtons()
        plot.hideAxis("right")
        plot.showGrid(x=True, y=True, alpha=0.15)
        plot.layout.setContentsMargins(0, 0, 0, 0)
        header = Caption(self.canvas)
        header.band = True
        header.setCursor(Qt.CursorShape.PointingHandCursor)
        box.disableAutoRange()  # the panes are fitted together
        box.set_mode(self.mode)
        pane = Pane(plot, box, header, ReferenceLines(plot), PointLabels(plot, self))
        self._connect(pane)
        return pane

    def _connect(self, pane: Pane) -> None:
        box = pane.box
        box.clicked.connect(lambda x, y, mods: self._clicked(pane, x, y, mods))
        box.boxSelected.connect(
            lambda x0, y0, x1, y1, mods: self.chosen.emit(
                pane.renderer.hit_box(x0, y0, x1, y1), mods
            )
        )
        box.lassoSelected.connect(
            lambda polygon, mods: self.chosen.emit(pane.renderer.hit_lasso(polygon), mods)
        )
        box.sigRangeChanged.connect(lambda *_: self._range_changed(pane))
        box.sigRangeChangedManually.connect(lambda *_: self._stop_following())
        pane.header.clicked.connect(lambda mods: self.chosen.emit(pane.facet.oids, mods))

    @staticmethod
    def _shared_spec(table: Table, spec: PlotSpec, whole: np.ndarray) -> PlotSpec:
        """*spec* for a pane: the color and size ranges of all rows, and no legend."""

        def ends(column: str | None, given: tuple) -> tuple:
            if not column or column not in table or table.kind(column) != NUMBER:
                return given
            values = numbers(table, column, whole)
            values = values[np.isfinite(values)]
            if not len(values):
                return given
            lo, hi = given
            return (
                float(values.min()) if lo is None else lo,
                float(values.max()) if hi is None else hi,
            )

        return replace(
            spec,
            color_range=ends(spec.color, spec.color_range),
            size_range=ends(spec.size, spec.size_range),
            legend=spec.legend and spec.kind == DOSE,  # a pane's own compounds
        )

    # -- the legend -----------------------------------------------------------------------------
    def _drop_legend(self) -> None:
        if self.legend is not None:
            self.legend.detach()
            self.legend = None

    def _sections(self) -> list[Section]:
        """The panes' legends as one: they agree but for a pane without some value."""
        found: dict[tuple[type, str], Section] = {}
        for pane in self.panes:
            if not isinstance(pane.renderer, LEGENDED):
                continue
            for section in pane.renderer.sections:
                key = (type(section), section.title)
                if key not in found or (isinstance(section, ColorScale) and section.blank):
                    found[key] = section
        return list(found.values())

    def _show_legend(self, spec: PlotSpec) -> None:
        self._drop_legend()
        sections = self._sections() if spec.legend else []
        if sections:
            self.legend = PlotLegend(sections)
            self.legend.setParentItem(self.canvas)

    # -- the view -------------------------------------------------------------------------------
    @contextmanager
    def _quietly(self) -> Iterator[None]:
        """Set the panes' ranges without each one's change being copied to the others."""
        before, self._syncing = self._syncing, True
        try:
            yield
        finally:
            self._syncing = before

    def reset_view(self) -> None:
        """Fit all panes to the data, and keep them fitted until the user pans or zooms."""
        self._following = True
        self.fit()

    def _stop_following(self) -> None:
        self._following = False

    def set_mode(self, mode: str) -> None:
        self.mode = mode
        for pane in self._made:
            pane.box.set_mode(mode)

    # -- the selection and the mouse ------------------------------------------------------------
    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        for pane in self.panes:
            pane.renderer.show_selection(selected)
            pane.labels.select(selected)

    def _clicked(self, pane: Pane, x: float, y: float, modifiers: object) -> None:
        sx, sy = pane.box.viewPixelSize()
        self.chosen.emit(pane.renderer.hit_point(x, y, sx, sy), modifiers)

    def hover_at(self, pos: QPointF) -> Hover | None:
        """What is at *pos*, a point of the scene."""
        for pane in self.panes:
            if self.table is not None and pane.box.sceneBoundingRect().contains(pos):
                at = pane.box.mapSceneToView(pos)
                sx, sy = pane.box.viewPixelSize()
                return pane.renderer.hover(self.table, at.x(), at.y(), sx, sy)
        return None

    def _mouse_moved(self, pos: QPointF) -> None:
        self.hovered.emit(self.hover_at(pos))

    def leaveEvent(self, event: QEvent) -> None:
        self.hovered.emit(None)
        super().leaveEvent(event)

    def points_of(self, selected: np.ndarray) -> list[tuple[int, float, float]]:
        """``(row, x, y)`` in this widget's pixels of the *selected* points in view."""
        found: list[tuple[int, float, float]] = []
        for pane in self.panes:
            drawn = pane.renderer
            if not isinstance(drawn, ScatterRenderer | DensityRenderer):
                continue  # bars, spokes and curves have no point for a row
            (x0, x1), (y0, y1) = pane.box.viewRange()
            mask = np.isin(drawn.oids, selected)
            mask &= (drawn.x >= x0) & (drawn.x <= x1) & (drawn.y >= y0) & (drawn.y <= y1)
            for i in np.flatnonzero(mask):
                at = pane.box.mapViewToScene(QPointF(float(drawn.x[i]), float(drawn.y[i])))
                pixel = self.mapFromScene(at)
                found.append((int(drawn.oids[i]), float(pixel.x()), float(pixel.y())))
        return found
