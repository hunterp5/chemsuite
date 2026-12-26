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
"""Small multiples: a plot split into a pane per value of a column, on the same axes.

Each pane is a pyqtgraph plot with a renderer of its own; what must mean the same in all of
them (colors, sizes, bins, groups, shades) comes from the rows of every pane. The panes are
placed here, not by a layout, so that they are all one size with axes round the outside only.

The panes' ranges are copied from one to the others rather than linked: pyqtgraph's links line
plots up by where they are on screen, which in a grid makes the ranges differ.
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
from chemsuite.apps.table.plotdata.facets import Facet, Span, facets, grid_shape, shared_range
from chemsuite.apps.table.plotdata.ink import Ink, ink

from .axis_look import dress_axes, typed_spans
from .box import BoxRenderer
from .dose import points_column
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

MARGIN = 6.0  # round the whole grid
GAP = 8.0  # between panes
HEADER = 18.0  # a pane's value, above it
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


def _span(bounds: list[float] | None) -> Span | None:
    return None if bounds is None else (float(bounds[0]), float(bounds[1]))


class Trellis(LiveView):
    """The panes of a split plot; :class:`~.panel.PlotPanel` treats it as a renderer."""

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
        self.columns = 0
        self.mode = ZOOM
        self._following = True  # the view fits the data until the user pans or zooms
        self._syncing = False
        self.title = Caption(self.canvas)
        self.x_title = Caption(self.canvas)
        self.y_title = Caption(self.canvas, vertical=True)
        self.right_title = Caption(self.canvas, vertical=True)
        self.setCentralItem(self.canvas)
        self.canvas.resized.connect(self._resized)
        self.scene().sigMouseMoved.connect(self._mouse_moved)

    # -- drawing --------------------------------------------------------------------------------
    @property
    def oids(self) -> np.ndarray:
        """The rows of every pane."""
        if not self.panes:
            return np.empty(0, dtype=np.int64)
        return np.concatenate([p.facet.oids for p in self.panes])

    def clear(self) -> None:
        self._make_panes([], None)
        self._drop_legend()

    def build(
        self, table: Table, spec: PlotSpec, oids: np.ndarray, renderer: Callable, colors: Ink
    ) -> str:
        """Draw *spec*, a pane of *renderer* for each value of its split column; returns the
        status, a line per pane."""
        self.table, self.spec = table, spec
        self.setBackground(colors.ground)
        rows = self._drawable(table, spec, oids)
        found = facets(table, spec.split, rows, spec.split_panes, rest=spec.kind != DOSE)
        self._make_panes(found, renderer)
        whole = self.oids
        shared = self._shared_spec(table, spec, whole)
        lines = [f"{len(found)} panes by {spec.split}"]
        if left := len(oids) - len(whole):
            lines[0] += f" · {left:,} rows left out"
        for pane in self.panes:
            pane.renderer.whole = whole
            if isinstance(pane.renderer, BoxRenderer):
                pane.renderer.moved = self.moved.emit
            status = pane.renderer.build(table, shared, pane.facet.oids)
            lines.append(f"{pane.facet.label}: {status}")
            pane.header.show_text(f"{pane.facet.label} ({len(pane.facet.oids):,})")
            pane.header.setToolTip(f"{pane.facet.label}: click to select its rows")
            for side, log in (("bottom", spec.log_x), ("left", spec.log_y), ("right", spec.log_y)):
                axis = pane.plot.getAxis(side)
                axis.setLogMode(log)
                axis.setPen(pg.mkPen(colors.text))
                axis.setTextPen(pg.mkPen(colors.text))
            dress_axes(pane.plot, spec)
            pane.references.draw(spec, pane.renderer)
            pane.labels.follow(table, spec, pane.renderer)
        self._shade()
        self._show_titles(spec)
        self._show_legend(spec)
        self._arrange()
        return "\n".join(lines)

    @staticmethod
    def _drawable(table: Table, spec: PlotSpec, oids: np.ndarray) -> np.ndarray:
        """The rows worth a pane: a Dose-Response pane needs points to draw."""
        column = points_column(table.column_names) if spec.kind == DOSE else None
        if column is None or not len(oids):
            return oids
        texts = table.column(column).displays(table.slots_of(oids))
        return oids[np.array([bool(t) for t in texts], dtype=np.bool_)]

    def _make_panes(self, found: list[Facet], renderer: Callable | None) -> None:
        """A pane for each of *found*. Panes are kept and used again, those not needed hidden:
        pyqtgraph's plots do not survive being taken out of a scene that goes on."""
        while len(self._made) < len(found):
            self._made.append(self._new_pane())
        for i, pane in enumerate(self._made):
            used = i < len(found)
            if type(pane.renderer) is not renderer or not used:
                if pane.renderer is not None:
                    pane.renderer.clear()
                pane.renderer = renderer(pane.plot) if used else None
            pane.facet = found[i] if used else NOTHING
            if not used:
                pane.labels.clear()
            pane.plot.setVisible(used)
            pane.header.setVisible(used)
        self.panes = self._made[: len(found)]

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

    def _shade(self) -> None:
        """The same shade for the same count in every Density pane."""
        grids = [p.renderer for p in self.panes if isinstance(p.renderer, DensityRenderer)]
        densest = max((r.grid.counts.max() for r in grids if r.grid is not None), default=0)
        for renderer in grids:
            renderer.shade_to(float(densest))

    def _show_titles(self, spec: PlotSpec) -> None:
        x = y = right = ""
        if self.panes:
            axes = self.panes[0].plot
            if axes.getAxis("bottom").isVisible():
                x = spec.x_label or axes.getAxis("bottom").labelText
                y = spec.y_label or axes.getAxis("left").labelText
            if spec.right_y:
                right = spec.right_label or axes.getAxis("right").labelText
        self.title.show_text(spec.plot_title, TITLE_POINTS)
        self.x_title.show_text(x)
        self.y_title.show_text(y)
        self.right_title.show_text(right)

    # -- the legend -----------------------------------------------------------------------------
    def _drop_legend(self) -> None:
        if self.legend is not None:
            self.legend.detach()
            self.legend = None

    def _sections(self) -> list[Section]:
        """The panes' legends as one: they agree but for a pane without some value."""
        found: dict[tuple[type, str], Section] = {}
        for pane in self.panes:
            if not isinstance(pane.renderer, ScatterRenderer):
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

    # -- where the panes stand ------------------------------------------------------------------
    def _resized(self) -> None:
        self._arrange()

    def _arrange(self) -> None:
        """Place the panes, all one size, with the titles and the legend round them."""
        size = self.canvas.size()
        left, top = MARGIN, MARGIN
        right, bottom = size.width() - MARGIN, size.height() - MARGIN
        if self.legend is not None:
            right -= self.legend.width()
            self.legend.setPos(right, top + (TITLE if self.title.text else 0))
            right -= GAP
        if self.title.text:
            self.title.setGeometry(QRectF(left, top, max(right - left, LEAST), TITLE))
            top += TITLE
        left += CAPTION if self.y_title.text else 0
        bottom -= CAPTION if self.x_title.text else 0
        edge = right  # the right axis's title stands against it
        right -= CAPTION if self.right_title.text else 0
        if not self.panes:
            return
        rows, self.columns = grid_shape(len(self.panes), right - left, bottom - top)
        columns = self.columns
        axes = self.panes[0].plot.getAxis("bottom").isVisible()  # a radar has none
        axis_w, axis_h = (LEFT_AXIS, BOTTOM_AXIS) if axes else (0.0, 0.0)
        free = self.spec.free_y
        right_w = LEFT_AXIS if self.spec.right_y else 0.0
        labels_w = axis_w + right_w
        across = right - left - GAP * (columns - 1) - labels_w * (columns if free else 1)
        down = bottom - top - GAP * (rows - 1) - HEADER * rows - axis_h
        width, height = max(across / columns, LEAST), max(down / rows, LEAST)
        grid_w = width * columns + GAP * (columns - 1) + axis_w
        grid_w += labels_w * (columns - 1) if free else 0
        for i, pane in enumerate(self.panes):
            row, column = divmod(i, columns)
            labeled_y = free or column == 0
            labeled_x = i + columns >= len(self.panes)  # nothing beneath it
            labeled_right = right_w > 0 and (
                free or column == columns - 1 or i == len(self.panes) - 1
            )
            x = left + axis_w + column * (width + GAP + (labels_w if free else 0))
            y = top + row * (HEADER + height + GAP)
            pane.header.setGeometry(QRectF(x, y, width, HEADER))
            y += HEADER
            inner = INNER_AXIS if axes else 0.0
            beside = axis_w if labeled_y else inner
            beneath = axis_h if labeled_x else inner
            for side, shown, room in (
                ("left", labeled_y, beside),
                ("bottom", labeled_x, beneath),
            ):
                axis = pane.plot.getAxis(side)
                axis.showLabel(False)  # titled once, round the grid
                axis.setStyle(showValues=shown)
                (axis.setWidth if side == "left" else axis.setHeight)(room)
            pane.plot.showAxis("right", labeled_right)
            after = right_w if labeled_right else 0.0
            if labeled_right:
                axis = pane.plot.getAxis("right")
                axis.showLabel(False)
                axis.setWidth(after)
            pane.plot.setGeometry(QRectF(x - beside, y, width + beside + after, height + beneath))
            pane.plot.layout.activate()
        if self.y_title.text:
            self.y_title.setGeometry(QRectF(MARGIN, top, CAPTION, max(bottom - top, LEAST)))
        if self.right_title.text:
            self.right_title.setGeometry(
                QRectF(edge - CAPTION, top, CAPTION, max(bottom - top, LEAST))
            )
        if self.x_title.text:
            self.x_title.setGeometry(QRectF(left + axis_w, bottom, grid_w - axis_w, CAPTION))
        if self._following:
            self.fit()
        else:
            self._after_move()

    # -- the shared view ------------------------------------------------------------------------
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

    def fit(self) -> None:
        bounds = [p.box.childrenBounds() for p in self.panes]
        x = shared_range(_span(b[0]) for b in bounds)
        y = shared_range(_span(b[1]) for b in bounds)
        with self._quietly():
            for pane, (_x, own) in zip(self.panes, bounds, strict=True):
                up = shared_range([_span(own)]) if self.spec.free_y else y
                typed = typed_spans(self.spec, pane.renderer, (x, up))
                across = typed[0] or x
                up = typed[1] or up
                if across is not None or up is not None:  # nothing is drawn, or not yet
                    pane.box.setRange(xRange=across, yRange=up, padding=0)
        self._after_move()

    def _stop_following(self) -> None:
        self._following = False

    def _range_changed(self, moved: Pane) -> None:
        if self._syncing:
            return
        x, y = moved.box.viewRange()
        with self._quietly():
            for pane in self.panes:
                if pane is not moved:
                    up = None if self.spec.free_y else y
                    pane.box.setRange(xRange=x, yRange=up, padding=0)
        self._after_move()

    def _after_move(self) -> None:
        self._name_groups()
        self.moved.emit()

    def _name_groups(self) -> None:
        """The groups' names under each pane, shortened to the room each has."""
        metrics = QFontMetricsF(self.canvas.font())
        for pane in self.panes:
            drawn = pane.renderer
            if not isinstance(drawn, HistogramRenderer | BoxRenderer) or not drawn.labels:
                continue
            (x0, x1), _y = pane.box.viewRange()
            room = pane.box.width() / max(x1 - x0, 1e-9) - 4
            names = [
                (i, metrics.elidedText(label, Qt.TextElideMode.ElideRight, room))
                for i, label in enumerate(drawn.labels)
            ]
            pane.plot.getAxis("bottom").setTicks([names])

    def set_mode(self, mode: str) -> None:
        self.mode = mode
        for pane in self._made:
            pane.box.set_mode(mode)

    # -- the selection and the mouse ------------------------------------------------------------
    def show_selection(self, selected: frozenset[int] | np.ndarray) -> None:
        for pane in self.panes:
            pane.renderer.show_selection(selected)
            pane.labels.select(selected)
        if self.spec.kind == DOSE and self._following:
            self.fit()  # its curves are drawn only now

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
