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

"""A scatter plot whose points are pairs of compounds, not rows.

The Plot panel's points are table rows (selecting one selects its row). Some views plot
something about a *pair* instead: a SAS map (similarity against activity difference, one point
per similar pair). :class:`PairScatter` draws such points, colored by a value, with optional
guide lines that split the plot into labeled quadrants, and says which pairs were clicked,
boxed or lassoed; what a pair *is* stays with the panel using it.

Pairs have point cards as the Plot panel's rows do, with the same options
(:meth:`PairScatter.add_card_controls`): on hover, beside the ringed pairs ("selected"), both or
neither, holding the pair's two drawings side by side over its lines. *card_source* (pair,
options, drawing size) gives a card's title, lines and the two drawings.

It looks and handles like the Plot panel: a light plot area in every theme, pan and zoom, box
and lasso selection (:meth:`set_mode`), Reset View and Export to PNG or SVG.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QEvent, QPoint, QPointF, QSize, Qt, Signal
from PySide6.QtGui import QColor, QCursor, QImage, QPainter
from PySide6.QtWidgets import QFormLayout, QFrame, QVBoxLayout, QWidget

from chemsuite.apps.table.plotting.geometry import box_mask, lasso_mask, nearest
from chemsuite.apps.table.plotting.style import COLOR_MAPS, DEFAULT_MAP, scale_bins, scale_colors

from .cards import (
    MAX_PINNED,
    SIZES,
    CardContent,
    CardControls,
    CardOptions,
    HoverCard,
    PinnedCards,
    pinned_size,
)
from .export import export_plot
from .theme_ink import follow_theme, paint_axes, saved_on_paper
from .view_box import BOX, LASSO, ZOOM, SelectViewBox

__all__ = ["BOX", "LASSO", "ZOOM", "PairScatter"]

#: color steps along the map (points share one brush per step: fast for 10⁵ points)
STEPS = 64
#: a click or hover finds the nearest point within this many pixels
PICK_RADIUS = 8
POINT_SIZE = 6
OPACITY = 0.82  # the points' opacity at first (a pair without a value: a little fainter)
RING = (230, 60, 30)
GUIDE = (120, 120, 120)
NO_VALUE = (170, 170, 170)
TITLE_SIZE = "12pt"  # the title drawn above the plot, as the Plot panel's
#: room between a pair's two drawings on its card
PICTURE_GAP = 8
#: a card's title, its lines and the pair's two drawings
CardParts = tuple[str, Sequence[str], Sequence[QImage | None]]
#: left, top, right, bottom space round the plot, so the axis titles do not touch the edges
MARGINS = (6, 6, 10, 6)


def _color_map(key: str) -> pg.ColorMap:
    anchors = COLOR_MAPS.get(key, COLOR_MAPS[DEFAULT_MAP])[1]
    return pg.ColorMap(np.linspace(0.0, 1.0, len(anchors)), [(*c, 255) for c in anchors])


class PairScatter(QWidget):
    """Points ``(x[i], y[i])``, one per pair *i*, colored by ``values[i]``.

    :attr:`picked` carries the index of the pair clicked; :attr:`chosen` the indices of the
    pairs boxed or lassoed, with the keyboard modifiers held. :meth:`show_picked` rings pairs
    chosen elsewhere (a list beside it). Cards come from *card_source* (see the module).
    """

    picked = Signal(int)
    #: (pair indices, keyboard modifiers): pairs boxed or lassoed
    chosen = Signal(object, object)
    _ready = False  # Qt can report a palette while the widget is still being made

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.view_box = SelectViewBox()
        self.plot_widget = pg.PlotWidget(viewBox=self.view_box)
        self.plot_widget.setFrameShape(QFrame.Shape.NoFrame)
        self.plot = self.plot_widget.getPlotItem()
        self.plot.showGrid(x=True, y=True, alpha=0.15)
        self.plot.setMenuEnabled(False)
        self.plot.hideButtons()
        self.plot.layout.setContentsMargins(*MARGINS)
        for side in ("bottom", "left"):  # similarity 0.5–0.8, not "500–800 (×0.001)"
            axis = self.plot.getAxis(side)
            axis.enableAutoSIPrefix(False)
        self.points = pg.ScatterPlotItem(pxMode=True, size=POINT_SIZE, pen=None)
        self.rings = pg.ScatterPlotItem(
            pxMode=True, size=POINT_SIZE + 8, pen=pg.mkPen(RING, width=2), brush=None
        )
        self.rings.setZValue(10)
        self.plot.addItem(self.points)
        self.plot.addItem(self.rings)
        self.x = np.empty(0)
        self.y = np.empty(0)
        self.values = np.empty(0)
        self.cmap = DEFAULT_MAP
        self.point_size = POINT_SIZE
        self.opacity = OPACITY
        self._bar_title = ""
        self.card_source: Callable[[int, CardOptions, QSize | None], CardParts] | None = None
        self.card_options = CardOptions()
        self.card_controls: CardControls | None = None
        self.card = HoverCard(self)
        self.hovered: int | None = None  # the pair whose hover card shows
        self.ringed = np.empty(0, dtype=np.int64)  # the pairs ringed (pinned cards go here)
        self.pinned = PinnedCards(self.plot_widget, self._data_to_widget)
        self.plot_widget.installEventFilter(self)
        self._guides: list[pg.InfiniteLine] = []
        self._labels: list[tuple[pg.TextItem, int, int]] = []  # (label, side of x, side of y)
        self.bar: pg.ColorBarItem | None = None
        self._names = ("", "")
        self._title = ""
        self._ink = follow_theme(self)
        self._paint()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.plot_widget)
        self.plot_widget.scene().sigMouseClicked.connect(self._clicked)
        self.view_box.boxSelected.connect(
            lambda x0, y0, x1, y1, mods: self._chosen(
                box_mask(self.x, self.y, x0, x1, y0, y1), mods
            )
        )
        self.view_box.lassoSelected.connect(
            lambda polygon, mods: self._chosen(lasso_mask(self.x, self.y, polygon), mods)
        )
        self.plot_widget.scene().sigMouseMoved.connect(self._moved)
        self.view_box.sigRangeChanged.connect(lambda *_: self._place_labels())
        self.view_box.sigRangeChanged.connect(lambda *_: self.pinned.place())
        self._ready = True

    # -- data ------------------------------------------------------------------------------------
    def set_axes(self, x: str, y: str) -> None:
        self._names = (x, y)
        for side, name in (("bottom", x), ("left", y)):
            if name:
                self.plot.setLabel(side, name, color=self._text())

    def set_title(self, text: str) -> None:
        """The title drawn above the plot (kept in an exported picture); empty: none."""
        self._title = text.strip()
        self.plot.setTitle(self._title or None, color=self._text(), size=TITLE_SIZE)

    # -- the theme -------------------------------------------------------------------------------
    def _text(self) -> str:
        return QColor(*self._ink.text).name()

    def _paint(self) -> None:
        """The ground and the axes, in the theme's colors or a saved figure's."""
        axes = [self.plot.getAxis(side) for side in ("bottom", "left")]
        if self.bar is not None:
            axes.append(self.bar.getAxis("right"))
        paint_axes(self.plot_widget, axes, self._ink)

    def restyle(self) -> None:
        """Draw again in the colors to draw with now; the view, rings and cards stay."""
        self._ink = follow_theme(self)
        self._paint()
        self.set_axes(*self._names)
        self.set_title(self._title)
        if self.bar is not None:
            self.set_color_map(self.cmap)

    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange and self._ready:
            self.restyle()

    def set_point_style(self, size: float, opacity: float) -> None:
        """The points' size in pixels and their opacity (0–1)."""
        self.point_size = float(size)
        self.opacity = min(max(float(opacity), 0.05), 1.0)
        self.points.setSize(self.point_size)
        self.rings.setSize(self.point_size + 8)
        self.set_color_map(self.cmap)

    def set_pairs(
        self,
        x: np.ndarray,
        y: np.ndarray,
        values: np.ndarray,
        *,
        cmap: str = DEFAULT_MAP,
        title: str = "",
    ) -> None:
        """Draw the pairs, colored along *cmap* by *values* (NaN: gray), with a color bar
        titled *title*."""
        self.x = np.asarray(x, dtype=np.float64)
        self.y = np.asarray(y, dtype=np.float64)
        self.values = np.asarray(values, dtype=np.float64)
        self._bar_title = title
        self.set_color_map(cmap)
        self.show_picked([])
        self.plot.enableAutoRange()
        self._place_labels()

    def set_values(self, values: np.ndarray, title: str = "") -> None:
        """Recolor the pairs by *values* (NaN: gray), the color bar titled *title*; the view,
        the rings and the cards stay."""
        self.values = np.asarray(values, dtype=np.float64)
        self._bar_title = title
        self.set_color_map(self.cmap)

    def set_color_map(self, cmap: str) -> None:
        """Recolor the points along *cmap* (a key of :data:`COLOR_MAPS`)."""
        self.cmap = cmap if cmap in COLOR_MAPS else DEFAULT_MAP
        bins, lo, hi = scale_bins(self.values, STEPS)
        alpha = round(255 * self.opacity)
        brushes = [pg.mkBrush(*rgb, alpha) for rgb in scale_colors(STEPS, self.cmap)]
        gray = pg.mkBrush(*NO_VALUE, round(alpha * 0.75))
        self.points.setData(
            self.x,
            self.y,
            brush=[brushes[b] if b >= 0 else gray for b in bins.tolist()],
            size=self.point_size,
            pen=self._ink.outline,
        )
        self._color_bar(lo, hi, self.cmap, self._bar_title)

    def _color_bar(self, lo: float, hi: float, cmap: str, title: str) -> None:
        if self.bar is None:
            self.bar = pg.ColorBarItem(
                values=(lo, hi), colorMap=_color_map(cmap), interactive=False, width=12
            )
            self.plot.layout.addItem(self.bar, 2, 5)
            self._paint()
        else:
            self.bar.setColorMap(_color_map(cmap))
            self.bar.setLevels((lo, hi))
        self.bar.getAxis("right").setLabel(title, color=self._text())

    def show_picked(self, indices: Sequence[int] | np.ndarray) -> None:
        """Ring these pairs (chosen here or elsewhere); indices out of range are ignored."""
        chosen = np.asarray(indices, dtype=np.int64).reshape(-1)
        chosen = chosen[(chosen >= 0) & (chosen < len(self.x))]
        self.rings.setData(self.x[chosen], self.y[chosen])
        self.ringed = chosen
        self.update_pinned()

    # -- the view --------------------------------------------------------------------------------
    @property
    def mode(self) -> str:
        return self.view_box.mode

    def set_mode(self, mode: str) -> None:
        """:data:`ZOOM` (drag pans), :data:`BOX` or :data:`LASSO` (drag selects)."""
        self.view_box.set_mode(mode)

    def reset_view(self) -> None:
        """Fit the view to the pairs."""
        self.plot.enableAutoRange()

    def export(self, path: Path) -> None:
        """Save the plot as PNG or SVG (by *path*'s suffix), on white in every theme."""
        cards = [(w, w.pos()) for w in self.pinned.shown()]
        saved_on_paper(
            self, self.restyle, lambda: export_plot(self.plot, self.plot_widget, path, cards)
        )

    # -- guides ----------------------------------------------------------------------------------
    def set_guides(self, x: float | None, y: float | None, labels: Sequence[str] = ()) -> None:
        """Dashed lines at *x* and *y* (None: none). With both, *labels* name the quadrants:
        top left, top right, bottom left, bottom right."""
        for line in self._guides:
            self.plot.removeItem(line)
        for label, _sx, _sy in self._labels:
            self.plot.removeItem(label)
        self._guides, self._labels = [], []
        pen = pg.mkPen(GUIDE, width=1, style=Qt.PenStyle.DashLine)
        for value, angle in ((x, 90), (y, 0)):
            if value is not None:
                line = pg.InfiniteLine(pos=value, angle=angle, pen=pen, movable=False)
                self.plot.addItem(line, ignoreBounds=True)
                self._guides.append(line)
        if x is not None and y is not None:
            sides = ((-1, 1), (1, 1), (-1, -1), (1, -1))
            for text, (sx, sy) in zip(labels, sides, strict=False):
                label = pg.TextItem(text, color=GUIDE)
                self.plot.addItem(label, ignoreBounds=True)  # placed by the range, not in it
                self._labels.append((label, sx, sy))
        self._place_labels()

    def _place_labels(self) -> None:
        """Each quadrant's label in its outer corner of the visible range."""
        if not self._labels:
            return
        (x0, x1), (y0, y1) = self.view_box.viewRange()
        for label, sx, sy in self._labels:
            label.setPos(x1 if sx > 0 else x0, y1 if sy > 0 else y0)
            label.setAnchor((1.0 if sx > 0 else 0.0, 0.0 if sy > 0 else 1.0))

    # -- the mouse -------------------------------------------------------------------------------
    def nearest(self, scene_pos: QPointF) -> int | None:
        """The pair under *scene_pos* (within :data:`PICK_RADIUS` pixels), if any."""
        if not self.view_box.sceneBoundingRect().contains(scene_pos):
            return None
        point = self.view_box.mapSceneToView(scene_pos)
        return self._nearest(point.x(), point.y())

    def _nearest(self, x: float, y: float) -> int | None:
        if not len(self.x):
            return None
        sx, sy = self.view_box.viewPixelSize()
        return nearest(self.x, self.y, x, y, sx, sy, PICK_RADIUS)

    def _clicked(self, event) -> None:
        if event.button() != Qt.MouseButton.LeftButton:
            return
        i = self.nearest(event.scenePos())
        if i is not None:
            self.show_picked([i])
            self.picked.emit(i)

    def _chosen(self, mask: np.ndarray, modifiers) -> None:
        indices = np.flatnonzero(mask)
        self.show_picked(indices)
        self.chosen.emit(indices, modifiers)

    def _moved(self, scene_pos: QPointF) -> None:
        i = self.nearest(scene_pos)
        if i is None or self.card_source is None or not self.card_options.hovering:
            self.hide_card()
            return
        if i != self.hovered or not self.card.isVisible():
            self.hovered = i
            content = self.card_content(i)
            if content.empty():
                self.hide_card()
                return
            self.card.fill(content)
        self.card.move(QCursor.pos() + QPoint(16, 16))
        self.card.show()

    # -- cards -----------------------------------------------------------------------------------
    def add_card_controls(self, form: QFormLayout, columns: Callable[[], Sequence[str]]) -> None:
        """The point-card rows of the Plot panel's options, in *form*, for these pairs;
        *columns* lists the table's columns (for More columns)."""
        controls = self.card_controls = CardControls(form, columns, self)
        controls.card_when.setToolTip(
            "When pair cards show. Selected: each ringed pair (clicked, boxed, chosen in the "
            f"table or with both compounds selected) keeps a card beside it (up to {MAX_PINNED})."
        )
        controls.card_structure.setToolTip("The two compounds, drawn alike")
        controls.card_label.setToolTip("The two compounds' names")
        controls.card_values.setToolTip("Similarity, the two activities and SALI")
        controls.card_columns_button.setToolTip("More columns to show, for both compounds")
        controls.show(self.card_options)
        controls.changed.connect(self.set_card_options)

    def set_card_options(self, options: CardOptions) -> None:
        self.card_options = options
        if self.card_controls is not None:
            self.card_controls.show(options)
        if not options.hovering:
            self.hide_card()
        elif self.hovered is not None:
            self.card.fill(self.card_content(self.hovered))
        self.update_pinned(redraw=True)

    def card_state(self) -> dict:
        return self.card_options.state()

    def set_card_state(self, state: object) -> None:
        """Saved card options (damaged values fall back to the defaults)."""
        self.set_card_options(CardOptions.from_state(state))

    def card_content(self, i: int, size: QSize | None | bool = True) -> CardContent:
        """Pair *i*'s card as the options say: its two drawings (each at most *size*; True:
        the options' size, None: none) side by side over its lines."""
        if self.card_source is None:
            return CardContent()
        options = self.card_options
        if size is True:
            size = SIZES[options.size][1]
        if not options.structure:
            size = None
        title, lines, images = self.card_source(i, options, size)
        return CardContent(title=title, lines=list(lines), image=side_by_side(images))

    def update_pinned(self, redraw: bool = False) -> None:
        """Cards beside the ringed pairs (when the options ask for them; more than
        :data:`MAX_PINNED` pairs show none)."""
        if not self.card_options.pinning or self.card_source is None or not len(self.ringed):
            self.pinned.clear()
            return
        if redraw:
            self.pinned.clear()
        points = [(int(i), float(self.x[i]), float(self.y[i])) for i in self.ringed.tolist()]
        chosen = SIZES[self.card_options.size][1]
        # each card holds two drawings: budget the room as for twice the cards
        size = pinned_size(chosen, 2 * len(points), self.plot_widget.size())
        self.pinned.show(points, lambda i: self.card_content(i, size))

    def refresh_card(self, i: int) -> None:
        """Pair *i*'s drawings changed (laid out alike): redraw its cards where they show."""
        if i == self.hovered and self.card.isVisible():
            self.card.fill(self.card_content(i))
        if i in self.pinned.cards:
            self.update_pinned()

    def _data_to_widget(self, x: float, y: float) -> QPointF:
        scene = self.view_box.mapViewToScene(QPointF(x, y))
        return QPointF(self.plot_widget.mapFromScene(scene))

    def eventFilter(self, watched, event) -> bool:
        if watched is self.plot_widget and event.type() == QEvent.Type.Resize:
            self.update_pinned()  # a smaller plot may need smaller cards
        return super().eventFilter(watched, event)

    def hide_card(self) -> None:
        self.hovered = None
        self.card.hide()

    def leaveEvent(self, event) -> None:
        self.hide_card()
        super().leaveEvent(event)

    def hideEvent(self, event) -> None:
        self.hide_card()
        super().hideEvent(event)


def side_by_side(images: Sequence[QImage | None]) -> QImage | None:
    """*images* in a row, :data:`PICTURE_GAP` apart and centered on one line (None when there
    is nothing to draw)."""
    shown = [image for image in images if image is not None and not image.isNull()]
    if not shown:
        return None
    ratio = max(image.devicePixelRatio() for image in shown)
    sizes = [image.deviceIndependentSize() for image in shown]
    width = sum(size.width() for size in sizes) + PICTURE_GAP * (len(shown) - 1)
    height = max(size.height() for size in sizes)
    row = QImage(
        round(width * ratio), round(height * ratio), QImage.Format.Format_ARGB32_Premultiplied
    )
    row.setDevicePixelRatio(ratio)
    row.fill(Qt.GlobalColor.transparent)
    painter = QPainter(row)
    x = 0.0
    for image, size in zip(shown, sizes, strict=True):
        painter.drawImage(QPointF(x, (height - size.height()) / 2), image)
        x += size.width() + PICTURE_GAP
    painter.end()
    return row
