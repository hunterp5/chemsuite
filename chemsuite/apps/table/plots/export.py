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
"""Saving a 2D plot as PNG or SVG with the cards shown on it (pinned and hover cards).

The cards are widgets over the plot, not part of its scene, so pyqtgraph's exporters leave
them out: they are drawn onto the PNG, and embedded in the SVG as pictures.

pyqtgraph 0.14's SVG exporter rewrites each path's coordinates expecting only ``x,y`` pairs,
but Qt 6.10 and later close a path with a bare ``Z``, so every SVG export failed; the ``Z``
tokens are set aside while it rewrites them (:func:`_closed_paths_kept`).
"""

from __future__ import annotations

import base64
import importlib
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from pathlib import Path

from PySide6.QtCore import QBuffer, QByteArray, QIODevice, QPoint, QPointF, QRectF, Qt
from PySide6.QtGui import QImage, QPainter
from PySide6.QtWidgets import QGraphicsView, QWidget

#: an overlay to draw, with its top-left corner in the plot widget's pixels
Overlay = tuple[QWidget, QPoint]
SVG_CARD_SCALE = 2  # card pictures in an SVG are drawn at twice their size, to stay sharp


def export_plot(plot, view: QGraphicsView, path: Path, overlays: Sequence[Overlay]) -> None:
    """Save the pyqtgraph *plot* item (shown in *view*) to *path*, PNG or SVG by its suffix,
    with *overlays* on top."""
    from pyqtgraph.exporters import ImageExporter, SVGExporter

    source = plot.sceneBoundingRect()
    if path.suffix.lower() == ".svg":
        # Bring the views up to date as a paint would (a PNG's render does it): until then the
        # points remember an old visible area and are culled as out of view.
        plot.scene().prepareForPaint()
        exporter = SVGExporter(plot)
        with _closed_paths_kept():
            svg = exporter.export(toBytes=True).decode("utf-8")
        scale = exporter.params["width"] / source.width()
        path.write_text(_with_pictures(svg, view, source, scale, overlays), encoding="utf-8")
        return
    image = ImageExporter(plot).export(toBytes=True)
    if overlays:
        scale = image.width() / source.width()
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        for widget, at in overlays:
            painter.save()
            painter.scale(scale, scale)
            painter.translate(view.mapToScene(at) - source.topLeft())
            widget.render(painter, QPoint())
            painter.restore()
        painter.end()
    image.save(str(path))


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
