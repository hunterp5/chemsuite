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
"""The legend in a 2D plot's corner: what the colors and the point sizes mean.

A number column's colors are drawn as a spectrum with its low, middle and high values, a text
column's as one swatch per category, and the point sizes as circles for the low, middle and
high values; each section is headed by its column's name. The legend is painted in the plot's
scene, so it is saved with an exported PNG or SVG.

Shapes are drawn as paths, in plain colors: pyqtgraph's SVG export moves paths into place but
leaves rectangles where they were, and Qt's SVG gradients do not survive the move.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pyqtgraph as pg
from pyqtgraph.graphicsItems.ScatterPlotItem import Symbols
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QPainter, QPainterPath, QPen

from chemsuite.apps.table.plotdata.ink import ink
from chemsuite.apps.table.plotdata.style import GRAY

RGB = tuple[int, int, int]
PAD = 8.0  # inside the frame
GAP = 10.0  # between sections
BAR = (12.0, 96.0)  # the spectrum's width and height
SWATCH = 10.0  # a category's or "No value"'s dot
TICK = 4.0
SIZE_FILL = QColor(150, 150, 150, 150)
NO_VALUE = "No value"


@dataclass(frozen=True)
class ColorScale:
    """A number column's colors: *colors* run from *lo* (first) to *hi* (last)."""

    title: str
    colors: tuple[RGB, ...]
    lo: float
    hi: float
    blank: bool = False  # some points have no value (drawn gray)


@dataclass(frozen=True)
class Categories:
    title: str
    items: tuple[tuple[RGB, str], ...]


@dataclass(frozen=True)
class SizeScale:
    """Point sizes: ``(value, diameter in pixels)``, smallest first."""

    title: str
    items: tuple[tuple[float, float], ...]


@dataclass(frozen=True)
class Shapes:
    """Marker shapes: ``(pyqtgraph's name of the shape, label)``."""

    title: str
    items: tuple[tuple[str, str], ...]
    colors: tuple[RGB, ...] = ()  # one each, when the same column colors the points


Section = ColorScale | Categories | SizeScale | Shapes


def size_scale(
    title: str,
    values: np.ndarray,
    small: float,
    large: float,
    lo: float | None = None,
    hi: float | None = None,
) -> SizeScale | None:
    """The sizes :func:`~chemsuite.apps.table.plotdata.style.marker_sizes` gives the low, middle and
    high values (the values' own range where *lo* or *hi* is not given); None without values."""
    finite = values[np.isfinite(values)]
    if not len(finite):
        return None
    lo = float(finite.min()) if lo is None else lo
    hi = float(finite.max()) if hi is None else hi
    if hi <= lo:
        return SizeScale(title, ((lo, small),))
    steps = ((lo, small), ((lo + hi) / 2, (small + large) / 2), (hi, large))
    return SizeScale(title, steps)


def number(value: float) -> str:
    return f"{value:.3g}"


class PlotLegend(pg.GraphicsWidgetAnchor, pg.GraphicsWidget):
    """Sections stacked in a framed box, kept in a corner of the plot's view box."""

    def __init__(self, sections: list[Section]) -> None:
        pg.GraphicsWidget.__init__(self)
        pg.GraphicsWidgetAnchor.__init__(self)
        self.setFlag(self.GraphicsItemFlag.ItemIgnoresTransformations)
        self.setZValue(20)
        self.sections = sections
        self._ink = ink()  # as the plot was drawn, whenever it is painted
        self._bold = QFont(self.font())
        self._bold.setBold(True)
        width, height = self._walk(None)
        self.setGeometry(QRectF(0, 0, width, height))

    def attach(self, plot: pg.PlotItem) -> None:
        """Show in *plot*'s top right corner."""
        self.setParentItem(plot.getViewBox())
        self.anchor(itemPos=(1, 0), parentPos=(1, 0), offset=(-10, 10))

    def detach(self) -> None:
        scene = self.scene()
        self.setParentItem(None)
        if scene is not None:
            scene.removeItem(self)

    def boundingRect(self) -> QRectF:
        return QRectF(0, 0, self.width(), self.height())

    def paint(self, painter: QPainter, *_args) -> None:
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(QPen(QColor(*self._ink.frame), 1))
        painter.setBrush(QColor(*self._ink.card))
        painter.drawRoundedRect(self.boundingRect().adjusted(0.5, 0.5, -0.5, -0.5), 4, 4)
        self._walk(painter)

    # -- layout and painting in one pass (no painter: only measure) -----------------------------
    def _walk(self, painter: QPainter | None) -> tuple[float, float]:
        plain, bold = QFontMetricsF(self.font()), QFontMetricsF(self._bold)
        y, width = PAD, 0.0
        for n, section in enumerate(self.sections):
            if n:
                y += GAP
            if painter is not None:
                painter.setFont(self._bold)
                painter.setPen(QColor(*self._ink.text))
                painter.drawText(QPointF(PAD, y + bold.ascent()), section.title)
            width = max(width, bold.horizontalAdvance(section.title))
            y += bold.height() + 4
            if painter is not None:
                painter.setFont(self.font())
            if isinstance(section, ColorScale):
                w, h = self._spectrum(painter, section, plain, y)
            elif isinstance(section, Categories):
                w, h = self._swatches(painter, section.items, plain, y)
            elif isinstance(section, Shapes):
                w, h = self._shapes(painter, section, plain, y)
            else:
                w, h = self._sizes(painter, section, plain, y)
            width, y = max(width, w), y + h
        return width + 2 * PAD, y + PAD

    def _spectrum(
        self, painter: QPainter | None, scale: ColorScale, metrics: QFontMetricsF, top: float
    ) -> tuple[float, float]:
        bar_w, bar_h = BAR
        start = top
        top += metrics.height() / 2  # room for the top label's upper half
        ticks = ((scale.hi, 0.0), ((scale.lo + scale.hi) / 2, 0.5), (scale.lo, 1.0))
        texts = [number(v) for v, _ in ticks]
        width = bar_w + TICK + 4 + max(metrics.horizontalAdvance(t) for t in texts)
        if painter is not None:
            band = bar_h / max(len(scale.colors), 1)
            painter.setPen(Qt.PenStyle.NoPen)
            for i, rgb in enumerate(scale.colors):  # the lowest value's color at the bottom
                painter.setBrush(QColor(*rgb))
                painter.drawPath(_rect(QRectF(PAD, top + bar_h - (i + 1) * band, bar_w, band)))
            painter.setPen(QPen(QColor(*self._ink.faint), 0.8))
            painter.setBrush(Qt.BrushStyle.NoBrush)
            painter.drawPath(_rect(QRectF(PAD, top, bar_w, bar_h)))
            for text, (_v, at) in zip(texts, ticks, strict=True):
                y = top + at * bar_h
                painter.drawLine(QPointF(PAD + bar_w, y), QPointF(PAD + bar_w + TICK, y))
                baseline = y + metrics.ascent() - metrics.height() / 2
                painter.setPen(QColor(*self._ink.text))
                painter.drawText(QPointF(PAD + bar_w + TICK + 4, baseline), text)
                painter.setPen(QPen(QColor(*self._ink.faint), 0.8))
        height = bar_h + metrics.height()
        if scale.blank:
            w, h = self._swatches(painter, ((GRAY, NO_VALUE),), metrics, start + height + 4)
            width, height = max(width, w), height + 4 + h
        return width, height

    def _swatches(
        self,
        painter: QPainter | None,
        items: tuple[tuple[RGB, str], ...],
        metrics: QFontMetricsF,
        top: float,
    ) -> tuple[float, float]:
        row = max(metrics.height(), SWATCH) + 2
        width = 0.0
        for i, (rgb, label) in enumerate(items):
            y = top + i * row
            if painter is not None:
                painter.setPen(Qt.PenStyle.NoPen)
                painter.setBrush(QColor(*rgb))
                center = QPointF(PAD + SWATCH / 2, y + row / 2)
                painter.drawPath(_circle(center, SWATCH / 2))
                painter.setPen(QColor(*self._ink.text))
                baseline = y + (row - metrics.height()) / 2 + metrics.ascent()
                painter.drawText(QPointF(PAD + SWATCH + 6, baseline), label)
            width = max(width, SWATCH + 6 + metrics.horizontalAdvance(label))
        return width, row * len(items)

    def _shapes(
        self, painter: QPainter | None, section: Shapes, metrics: QFontMetricsF, top: float
    ) -> tuple[float, float]:
        row = max(metrics.height(), SWATCH) + 2
        width = 0.0
        for i, (shape, label) in enumerate(section.items):
            y = top + i * row
            if painter is not None:
                painter.save()
                painter.translate(PAD + SWATCH / 2, y + row / 2)
                painter.scale(SWATCH, SWATCH)
                painter.setPen(Qt.PenStyle.NoPen)
                rgb = section.colors[i] if section.colors else self._ink.text
                painter.setBrush(QColor(*rgb))
                painter.drawPath(Symbols[shape])
                painter.restore()
                painter.setPen(QColor(*self._ink.text))
                baseline = y + (row - metrics.height()) / 2 + metrics.ascent()
                painter.drawText(QPointF(PAD + SWATCH + 6, baseline), label)
            width = max(width, SWATCH + 6 + metrics.horizontalAdvance(label))
        return width, row * len(section.items)

    def _sizes(
        self, painter: QPainter | None, scale: SizeScale, metrics: QFontMetricsF, top: float
    ) -> tuple[float, float]:
        column = max(d for _v, d in scale.items)
        width, y = 0.0, top
        for value, diameter in reversed(scale.items):  # largest on top, as on the spectrum
            row = max(diameter, metrics.height()) + 4
            text = number(value)
            if painter is not None:
                painter.setPen(QPen(QColor(*self._ink.faint), 0.8))
                painter.setBrush(SIZE_FILL)
                center = QPointF(PAD + column / 2, y + row / 2)
                painter.drawPath(_circle(center, diameter / 2))
                painter.setPen(QColor(*self._ink.text))
                baseline = y + (row - metrics.height()) / 2 + metrics.ascent()
                painter.drawText(QPointF(PAD + column + 6, baseline), text)
            width = max(width, column + 6 + metrics.horizontalAdvance(text))
            y += row
        return width, y - top


def _rect(rect: QRectF) -> QPainterPath:
    path = QPainterPath()
    path.addRect(rect)
    return path


def _circle(center: QPointF, radius: float) -> QPainterPath:
    path = QPainterPath()
    path.addEllipse(center, radius, radius)
    return path
