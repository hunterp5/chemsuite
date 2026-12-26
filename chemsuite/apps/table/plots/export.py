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
"""Drawing a 2D plot as a picture (PNG, TIFF, the clipboard), an SVG or a PDF, at any size and with
the cards shown on it (pinned and hover cards).

The cards are widgets over the plot, not part of its scene, so they are drawn on top; in an SVG they
are embedded as pictures.

A picture larger than the plot on screen must have wider lines, but pyqtgraph's pens are as wide as
they say in pixels whatever the scale, so they are widened while it is drawn (:class:`WidePainter`,
:func:`_widened`). In a PDF, a pixel of the plot is made the page's unit instead.

pyqtgraph 0.14's SVG exporter rewrites each path's coordinates expecting only ``x,y`` pairs,
but Qt 6.10 and later close a path with a bare ``Z``, so every SVG export failed; the ``Z``
tokens are set aside while it rewrites them (:func:`_closed_paths_kept`).
"""

from __future__ import annotations

import base64
import importlib
import logging
import re
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import pyqtgraph as pg
from PySide6.QtCore import (
    QBuffer,
    QByteArray,
    QIODevice,
    QMarginsF,
    QPoint,
    QPointF,
    QRectF,
    QSizeF,
    Qt,
)
from PySide6.QtGui import QColor, QImage, QPageSize, QPaintDevice, QPainter, QPdfWriter, QPen
from PySide6.QtGui import QPicture as Recording
from PySide6.QtWidgets import QAbstractGraphicsShapeItem, QGraphicsView, QWidget

from chemsuite.ui.widgets.export_image import CM_PER_INCH, save_image

log = logging.getLogger(__name__)
#: an overlay to draw, with its top-left corner in the plot widget's pixels
Overlay = tuple[QWidget, QPoint]
SVG_CARD_SCALE = 2  # card pictures in an SVG are drawn at twice their size, to stay sharp
SCREEN_DPI = 96
POINTS_PER_INCH = 72


@dataclass(frozen=True)
class Output:
    """How large to draw a plot. A picture is *width* × *height* pixels; a drawing (SVG, PDF)
    is those pixels at *dpi*. Zero: the plot's size on screen."""

    width: int = 0
    height: int = 0
    dpi: int = SCREEN_DPI
    transparent: bool = False

    def inches(self) -> tuple[float, float]:
        return self.width / self.dpi, self.height / self.dpi


def export_plot(
    plot, view: QGraphicsView, path: Path, overlays: Sequence[Overlay], output: Output | None = None
) -> bool:
    """Save the pyqtgraph *plot* item (shown in *view*) to *path*, as its suffix says, with
    *overlays* on top; False when it cannot be written."""
    output = output or Output()
    kind = path.suffix.lower()
    if kind == ".svg":
        return _save_svg(plot, view, path, overlays, output)
    if kind == ".pdf":
        return _save_pdf(plot, view, path, overlays, output)
    return save_image(picture(plot, view, overlays, output), str(path), output.dpi)


# -- pictures --------------------------------------------------------------------------------------
class WidePainter(QPainter):
    """Draws pens that keep their width in pixels *wider* times as wide."""

    wider = 1.0

    def setPen(self, pen) -> None:  # Qt names it
        if not isinstance(pen, Qt.PenStyle):
            pen = _wide(pg.mkPen(pen), self.wider)
        super().setPen(pen)


def _wide(pen: QPen, wider: float) -> QPen:
    if pen.isCosmetic() and pen.style() != Qt.PenStyle.NoPen:
        pen = QPen(pen)
        pen.setWidthF(max(pen.widthF(), 1.0) * wider)
    return pen


def picture(
    plot, view: QGraphicsView, overlays: Sequence[Overlay], output: Output | None = None
) -> QImage:
    """*plot* with *overlays*, at the size *output* gives in pixels."""
    output = output or Output()
    plot.scene().prepareForPaint()
    source = plot.sceneBoundingRect()
    width = output.width or round(source.width())
    height = output.height or round(source.height())
    image = QImage(width, height, QImage.Format.Format_ARGB32_Premultiplied)
    if image.isNull():
        return image
    image.fill(Qt.GlobalColor.transparent if output.transparent else _ground(view))
    scale = width / source.width()
    image.setDevicePixelRatio(scale)  # the plot is drawn in its own pixels, each *scale* wide
    painter = WidePainter(image)
    painter.wider = scale
    with _widened(plot, scale):
        _render(plot, painter, QRectF(0, 0, source.width(), height / scale))
    _draw_overlays(painter, view, source, overlays)
    painter.end()
    image.setDevicePixelRatio(1.0)
    return image


def _ground(view: QGraphicsView) -> QColor:
    return view.backgroundBrush().color()


def _items(plot) -> list:
    """*plot*'s items, itself included."""
    found, waiting = [], [plot]
    while waiting:
        item = waiting.pop()
        found.append(item)
        waiting.extend(item.childItems())
    return found


@contextmanager
def _widened(plot, wider: float) -> Iterator[None]:
    """While drawing, widen what does not go through the painter's ``setPen``: Qt's own shapes,
    and the axes, which are drawn from a recording."""
    shapes = []
    axes = []
    for item in _items(plot):
        if isinstance(item, QAbstractGraphicsShapeItem):
            shapes.append((item, item.pen()))
            item.setPen(_wide(item.pen(), wider))
        elif isinstance(item, pg.AxisItem):
            axes.append(item)
            _record(item, wider)
    try:
        yield
    finally:
        for item, pen in shapes:
            item.setPen(pen)
        for item in axes:
            item.picture = None
            item.update()


def _record(axis: pg.AxisItem, wider: float) -> None:
    """Draw *axis* as its ``paint`` would, with wider pens."""
    recording = Recording()
    painter = WidePainter(recording)
    painter.wider = wider
    if axis.style["tickFont"]:
        painter.setFont(axis.style["tickFont"])
    specs = axis.generateDrawSpecs(painter)
    if specs is not None:
        axis.drawPicture(painter, *specs)
    painter.end()
    axis.picture = recording


def _render(plot, painter: QPainter, target: QRectF) -> None:
    """Draw the scene's part under *plot* over *target*, its markers as shapes, not pixels."""
    items = [i for i in _items(plot) if isinstance(i, pg.GraphicsItem)]
    options = {"antialias": True, "background": None, "painter": painter, "resolutionScale": 1.0}
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
    try:
        for item in items:
            item.setExportMode(True, options)
        plot.scene().render(
            painter, target, plot.sceneBoundingRect(), Qt.AspectRatioMode.IgnoreAspectRatio
        )
    finally:
        for item in items:
            item.setExportMode(False)


def _draw_overlays(
    painter: QPainter, view: QGraphicsView, source: QRectF, overlays: Sequence[Overlay]
) -> None:
    for widget, at in overlays:
        painter.save()
        painter.translate(view.mapToScene(at) - source.topLeft())
        widget.render(painter, QPoint())
        painter.restore()


# -- PDF -------------------------------------------------------------------------------------------
class _Page(QPdfWriter):
    """A page whose unit is a pixel of the plot. It says it has the resolution that text is laid
    out and axes are recorded at, or Qt would scale both to the page's own."""

    def metric(self, what) -> int:  # Qt names it
        kinds = QPaintDevice.PaintDeviceMetric
        if what in (kinds.PdmDpiX, kinds.PdmDpiY):
            return Recording().logicalDpiX()
        return super().metric(what)


def _save_pdf(
    plot, view: QGraphicsView, path: Path, overlays: Sequence[Overlay], output: Output
) -> bool:
    plot.scene().prepareForPaint()
    source = plot.sceneBoundingRect()
    if output.width:
        wide, high = output.inches()
    else:
        wide, high = source.width() / SCREEN_DPI, source.height() / SCREEN_DPI
    page = _Page(str(path))
    page.setCreator("chemsuite")
    exact = QPageSize.SizeMatchPolicy.ExactMatch
    size = QSizeF(wide * POINTS_PER_INCH, high * POINTS_PER_INCH)
    page.setPageSize(QPageSize(size, QPageSize.Unit.Point, "Plot", exact))
    page.setPageMargins(QMarginsF(0, 0, 0, 0))
    page.setResolution(max(round(source.width() / wide), 1))
    painter = QPainter()
    if not painter.begin(page):
        return False
    whole = QRectF(0, 0, page.width(), page.height())
    if not output.transparent:
        painter.fillRect(whole, _ground(view))
    _render(plot, painter, whole)
    _draw_overlays(painter, view, source, overlays)
    return painter.end()


# -- SVG -------------------------------------------------------------------------------------------
def _save_svg(
    plot, view: QGraphicsView, path: Path, overlays: Sequence[Overlay], output: Output
) -> bool:
    from pyqtgraph.exporters import SVGExporter

    source = plot.sceneBoundingRect()
    # Bring the views up to date as a paint would: until then the points remember an old visible
    # area and are culled as out of view.
    plot.scene().prepareForPaint()
    exporter = SVGExporter(plot)
    if output.transparent:
        exporter.params["background"] = QColor(0, 0, 0, 0)
    with _closed_paths_kept():
        svg = exporter.export(toBytes=True).decode("utf-8")
    scale = exporter.params["width"] / source.width()
    svg = _with_pictures(svg, view, source, scale, overlays)
    if output.width:
        wide, high = (side * CM_PER_INCH for side in output.inches())
        svg = re.sub(r"<svg\b", f'<svg width="{wide:.3f}cm" height="{high:.3f}cm"', svg, count=1)
    try:
        path.write_text(svg, encoding="utf-8")
    except OSError as err:
        log.warning("could not write %s: %s", path.name, err)
        return False
    return True


CLOSE = frozenset({"Z", "z"})


def _without_closes(node) -> list[tuple[object, list[int]]]:
    """Take the ``Z`` tokens out of every path's ``d`` under *node*; returns where they were."""
    taken = []
    for path in node.getElementsByTagName("path"):
        tokens = path.getAttribute("d").split()
        at = [i for i, token in enumerate(tokens) if token in CLOSE]
        if at:
            path.setAttribute("d", " ".join(t for t in tokens if t not in CLOSE))
            taken.append((path, at))
    return taken


def _with_closes(taken: list[tuple[object, list[int]]]) -> None:
    """Put the ``Z`` tokens back where :func:`_without_closes` found them (the exporter keeps
    one token per coordinate pair, so the positions still hold)."""
    for path, at in taken:
        tokens = path.getAttribute("d").split()
        for i in at:
            tokens.insert(i, "Z")
        path.setAttribute("d", " ".join(tokens))


@contextmanager
def _closed_paths_kept() -> Iterator[None]:
    """While exporting, let pyqtgraph's path rewriting skip the ``Z`` tokens it cannot read."""
    module = importlib.import_module("pyqtgraph.exporters.SVGExporter")
    original = module.correctCoordinates

    def correct(node, defs, item, options):
        taken = _without_closes(node)
        try:
            original(node, defs, item, options)
        finally:
            _with_closes(taken)

    module.correctCoordinates = correct
    try:
        yield
    finally:
        module.correctCoordinates = original


def _with_pictures(
    svg: str, view: QGraphicsView, source: QRectF, scale: float, overlays: Sequence[Overlay]
) -> str:
    images = []
    for widget, at in overlays:
        corner = (QPointF(view.mapToScene(at)) - source.topLeft()) * scale
        width, height = widget.width() * scale, widget.height() * scale
        images.append(
            f'<image x="{corner.x():.2f}" y="{corner.y():.2f}" width="{width:.2f}" '
            f'height="{height:.2f}" xlink:href="data:image/png;base64,{_png(widget)}" />\n'
        )
    if not images:
        return svg
    end = svg.rindex("</svg>")
    return svg[:end] + "".join(images) + svg[end:]


def _png(widget: QWidget) -> str:
    image = QImage(widget.size() * SVG_CARD_SCALE, QImage.Format.Format_ARGB32_Premultiplied)
    image.fill(Qt.GlobalColor.transparent)
    image.setDevicePixelRatio(SVG_CARD_SCALE)
    painter = QPainter(image)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    widget.render(painter, QPoint())
    painter.end()
    data = QByteArray()
    buffer = QBuffer(data)
    buffer.open(QIODevice.OpenModeFlag.WriteOnly)
    image.save(buffer, "PNG")
    return base64.b64encode(bytes(data)).decode("ascii")
