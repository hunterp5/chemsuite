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
"""Lines across parallel axes, painted as a picture of the size they are shown at.

Qt takes about 9 ms to draw one smooth line wider than a pixel across a plot, and 0.1 ms for one a
pixel wide. So a few lines are drawn a pixel wide, more than once for a thicker line; many are
counted per pixel (:func:`~chemsuite.apps.table.plotdata.parallel.picture`). The picture is
kept until another size is asked for, as by an exported file. A PDF or SVG gets the lines
themselves.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QRectF
from PySide6.QtGui import QImage, QPaintEngine, QPainter

from chemsuite.apps.table.plotdata.parallel import joined, picture

FEW = 200  # drawn smoothly
MAX_VECTOR = 5_000  # more are a picture in a PDF or SVG too
WIDTH = 1.2  # of a line there, in pixels


class LinePicture(pg.GraphicsObject):
    """The lines of *scaled* (rows × axes), axis *k* at x = *k*, heights from 0 to 1."""

    def __init__(
        self,
        scaled: np.ndarray,
        codes: np.ndarray,
        colors: Sequence[tuple[int, int, int]],
        alpha: int,
        *,
        bold: bool = False,
        quick: bool = False,
    ) -> None:
        """Each line has the color its row's code picks. *quick* spares a sharp screen's pixels,
        for a picture that is soon replaced."""
        super().__init__()
        self.scaled, self.codes, self.colors, self.alpha = scaled, codes, colors, alpha
        self.across = scaled.shape[1] - 1
        self.bold, self.quick = bold, quick
        self.image: QImage | None = None

    def boundingRect(self) -> QRectF:
        return QRectF(0, 0, self.across, 1)

    def paint(self, painter: QPainter, *_args) -> None:
        raster = painter.paintEngine().type() == QPaintEngine.Type.Raster
        if not raster and len(self.scaled) <= MAX_VECTOR:
            self._draw_paths(painter)
            return
        to = painter.combinedTransform()
        unit = 1.0 if raster else 2.0
        width, height = self.across * abs(to.m11()) * unit, abs(to.m22()) * unit
        ratio = painter.device().devicePixelRatioF() if raster else 1.0
        if self.quick:
            width, height, ratio = width / ratio, height / ratio, 1.0
        size = (max(round(width), 2), max(round(height), 2))
        if self.image is None or (self.image.width(), self.image.height()) != size:
            self.image = self._draw(size, max(round(ratio), 1) + self.bold)
        painter.save()
        painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
        painter.translate(0, 1)  # the picture's top is at 1
        painter.scale(self.across / size[0], -1 / size[1])
        painter.drawImage(0, 0, self.image)
        painter.restore()

    def _draw(self, size: tuple[int, int], thick: int) -> QImage:
        width, height = size
        if len(self.scaled) > FEW:
            pixels = picture(self.scaled, self.codes, self.colors, size, self.alpha / 255, thick)
            rgba = QImage.Format.Format_RGBA8888
            return QImage(pixels.tobytes(), width, height, 4 * width, rgba).copy()
        image = QImage(width, height, QImage.Format.Format_ARGB32_Premultiplied)
        image.fill(0)
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        for code, rgb in enumerate(self.colors):
            x, y, connect = joined(self.scaled[self.codes == code])
            path = pg.arrayToQPath(
                x * (width - 1) / self.across, (1 - y) * (height - 1), connect=connect
            )
            painter.setPen(pg.mkPen(*rgb, self.alpha, width=1))
            for i in range(thick):
                painter.drawPath(path.translated(0, i))
        painter.end()
        return image

    def _draw_paths(self, painter: QPainter) -> None:
        width = WIDTH * (2 if self.bold else 1)
        svg = painter.paintEngine().type() == QPaintEngine.Type.SVG
        alpha = round(self.alpha * (self.opacity() if svg else 1))  # an SVG drops an item's
        for code, rgb in enumerate(self.colors):
            painter.setPen(pg.mkPen(*rgb, alpha, width=width))
            for line in self.scaled[self.codes == code]:  # apart, so that crossings show
                x, y, connect = joined(line[None])
                painter.drawPath(pg.arrayToQPath(x, y, connect=connect))
