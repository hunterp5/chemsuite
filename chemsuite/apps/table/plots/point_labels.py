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
"""Names a plot's points from a column, where there is room (:mod:`..plotdata.label_places`)."""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QObject, QTimer
from PySide6.QtGui import QColor, QFont, QFontMetricsF

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.label_places import Box, place_labels

from .scatter import ScatterRenderer
from .spec import PlotSpec

QUIET_MS = 120  # after the last pan, zoom, resize or selection, the labels are placed again
LONGEST = 40  # characters
POINTS = 9  # the font's size
MARGIN = 1.0  # round the text
FAINT = 90  # the alpha of the others' labels while something is selected
ABOVE = 9  # over the points and the fits, under the selection


class PointLabels(QObject):
    """The labels of one 2D plot, or of a pane. They move with their points at once, and are
    placed again after a moment of quiet."""

    def __init__(self, plot: pg.PlotItem, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.plot = plot
        self.box = plot.getViewBox()
        self.items: list[pg.TextItem] = []
        self._renderer: ScatterRenderer | None = None
        self._texts: list[str] = []  # of each labeled spot
        self._x = self._y = self._radius = np.empty(0)  # the spots, then what else to keep clear
        self._rows: list[np.ndarray] | np.ndarray = np.empty(0, dtype=np.int64)
        self._group: np.ndarray | None = None  # the spot of each drawn point (error bars)
        self._selected_only = False
        self._chosen = np.empty(0, dtype=np.int64)
        self._font = QFont()
        self._font.setPointSize(POINTS)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(QUIET_MS)
        self._timer.timeout.connect(self.place)
        self.box.sigRangeChanged.connect(self._moved)
        self.box.sigResized.connect(self._moved)

    def clear(self) -> None:
        self._timer.stop()
        self._drop()
        self._renderer = None

    def _drop(self) -> None:
        for item in self.items:
            self.plot.removeItem(item)
        self.items = []

    def follow(self, table: Table, spec: PlotSpec, renderer: object) -> None:
        """Label what *renderer* drew, once the view is still."""
        self.clear()
        column = spec.label_column
        if not column or column not in table or not isinstance(renderer, ScatterRenderer):
            return
        if not len(renderer.oids):
            return
        self._renderer, self._selected_only = renderer, spec.labels_selected
        texts = np.array(
            [_short(t) for t in table.column(column).displays(table.slots_of(renderer.oids))],
            dtype=object,
        )
        x, y, radius = renderer.x, renderer.y, renderer.sizes / 2
        means = renderer.errors.means
        self._group = None
        if means is not None:  # the means stand for their rows
            alike = means.alike(texts)
            texts = np.where(alike, texts[means.first], "")
            self._group = means.group
            x, y = np.concatenate([means.x, x]), np.concatenate([means.y, y])
            radius = np.concatenate([renderer.errors.sizes / 2, radius])
        self._texts = texts.tolist()
        self._x, self._y, self._radius = x, y, radius
        self._timer.start()

    def select(self, chosen: frozenset[int] | np.ndarray) -> None:
        """The rows selected, whose labels go first (or are the only ones)."""
        rows = np.fromiter(chosen, dtype=np.int64, count=len(chosen))
        if self._renderer is not None and not np.array_equal(rows, self._chosen):
            self._timer.start()
        self._chosen = rows

    def _moved(self, *_args) -> None:
        if self._renderer is not None:
            self._timer.start()

    def place(self) -> None:
        """Place the labels now."""
        if self._renderer is not None and self.plot.scene() is not None:
            self.plot.scene().prepareForPaint()  # the view fits its data only now
        self._timer.stop()
        self._drop()
        if self._renderer is None:
            return
        chosen = np.isin(self._renderer.oids, self._chosen)
        if self._group is not None:
            chosen = np.bincount(self._group, weights=chosen, minlength=len(self._texts)) > 0
        named = np.array([bool(text) for text in self._texts], dtype=np.bool_)
        order = np.flatnonzero(chosen & named)
        if not self._selected_only:
            order = np.concatenate([order, np.flatnonzero(~chosen & named)])
        if not len(order):
            return
        metrics = QFontMetricsF(self._font)
        height = metrics.height() + 2 * MARGIN

        def measure(i: int) -> tuple[float, float]:
            return metrics.horizontalAdvance(self._texts[i]) + 2 * MARGIN, height

        x, y = self._pixels()
        rect = self.box.rect()
        places = place_labels(
            x,
            y,
            self._radius,
            order,
            measure,
            rect.width(),
            rect.height(),
            self._blocked(),
            (metrics.horizontalAdvance("1"), height),
        )
        strong = QColor(*ink().text)
        faint = QColor(*ink().text, FAINT)
        some = bool(chosen.any())
        for place in places:
            i = place.index
            item = pg.TextItem(self._texts[i], color=strong if chosen[i] or not some else faint)
            item.textItem.document().setDocumentMargin(MARGIN)
            item.setFont(self._font)
            size = item.textItem.boundingRect()
            # an anchor outside the text holds it a fixed way from its point as the view moves
            item.setAnchor(((x[i] - place.left) / size.width(), (y[i] - place.top) / size.height()))
            item.setPos(float(self._x[i]), float(self._y[i]))
            item.setZValue(ABOVE)
            self.plot.addItem(item, ignoreBounds=True)
            self.items.append(item)

    def _pixels(self) -> tuple[np.ndarray, np.ndarray]:
        """Where the points are in the view box, in pixels from its top left corner."""
        (x0, x1), (y0, y1) = self.box.viewRange()
        rect = self.box.rect()
        across = (self._x - x0) / (x1 - x0)
        down = (y1 - self._y) / (y1 - y0)
        if self.box.xInverted():
            across = 1 - across
        if self.box.yInverted():
            down = 1 - down
        return across * rect.width(), down * rect.height()

    def _blocked(self) -> list[Box]:
        """The legend's place, when it is in the plot's corner."""
        legend = self._renderer.legend if self._renderer is not None else None
        if legend is None:
            return []
        area = self.box.mapRectFromItem(legend, legend.boundingRect())
        return [(area.left(), area.top(), area.right(), area.bottom())]


def _short(text: str) -> str:
    text = " ".join(text.split())
    return text if len(text) <= LONGEST else text[: LONGEST - 1] + "…"
