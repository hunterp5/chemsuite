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

"""The drawing as a picture at its printed size: SVG, PDF or PNG, in a journal's style.

A page is laid out in points, 72 to the inch, and every format is written from the same page, so
a 14.4-point bond is 14.4 points long in each. Letters are written as outlines: a picture
needs no fonts where it is opened."""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import asdict, dataclass, field, fields, replace
from typing import TYPE_CHECKING

from PySide6.QtCore import QBuffer, QIODevice, QMarginsF, QPointF, QRect, QSize, QSizeF, Qt
from PySide6.QtGui import QColor, QFont, QImage, QPageSize, QPainter, QPdfWriter
from PySide6.QtSvg import QSvgGenerator

from chemsuite.chem.sketch import render, stereo, valence
from chemsuite.chem.sketch.model import ATOM_LIST, QUERY_ATOMS, RGROUP, Sketch
from chemsuite.chem.sketch.style import ACS, STYLES, Style
from chemsuite.ui.sketcher import drawing, painting

if TYPE_CHECKING:
    from chemsuite.ui.sketcher.canvas import SketchCanvas

FONTS = ["Arial", "Helvetica", "Liberation Sans"]
EDGE = 2.0  # points of space round the drawing
UNITS = 1200 / 72  # SVG and PDF positions per point: they are written for 1200 dpi
MAX_PIXELS = 100_000_000
FORMATS = {"svg": "SVG", "pdf": "PDF", "png": "PNG"}
CUSTOM = "Custom"
_MEMORY = "sketcher-image"  # in the user's remembered dialog values


@dataclass(frozen=True)
class Options:
    """What the Export Image dialog last used; Copy as Image follows it too."""

    style: str = "ACS 1996"
    #: the user's own sizes, kept while a journal's style is in use
    custom: Style = field(default_factory=lambda: ACS)
    by_element: bool = False  # atoms in their elements' colors rather than black
    format: str = "svg"
    dpi: int = 600
    transparent: bool = False

    @property
    def sizes(self) -> Style:
        """What the picture is drawn with."""
        return STYLES.get(self.style, self.custom)

    @classmethod
    def load(cls) -> Options:
        """The remembered options; the usual ones for anything missing or damaged."""
        from chemsuite.ui.shell.settings_hub import settings_hub

        kept = settings_hub().user.tool_options.get(_MEMORY, {})
        sizes = {f.name: kept[f.name] for f in fields(Style)
                 if isinstance(kept.get(f.name), (int, float))}  # fmt: skip
        plain = cls()
        name, custom = kept.get("style"), Style(**sizes)
        damaged = bool(custom.problem())
        if damaged:
            custom = plain.custom
        if name not in STYLES and (name != CUSTOM or damaged):
            name = plain.style
        kind, dpi = kept.get("format"), kept.get("dpi")
        return cls(
            style=name,
            custom=custom,
            by_element=kept.get("by_element") is True,
            format=kind if kind in FORMATS else plain.format,
            dpi=dpi if isinstance(dpi, int) and 72 <= dpi <= 2400 else plain.dpi,
            transparent=kept.get("transparent") is True,
        )

    def save(self) -> None:
        from chemsuite.ui.shell.settings_hub import settings_hub

        values = {**asdict(self), **self.custom.sizes()}
        del values["custom"]
        settings_hub().update_quietly(lambda s: s.tool_options.update({_MEMORY: values}))


@dataclass
class Picture:
    """A laid-out page and its size in points."""

    page: drawing.Page
    width: float
    height: float


def lay_out(canvas: SketchCanvas, part: Sketch, options: Options) -> Picture:
    """*part* of the canvas's drawing at its printed size, with the stereo labels it shows."""
    from chemsuite.ui.sketcher.canvas import STEREO_ATOM_LIMIT

    style = options.sizes
    font = QFont(FONTS[0])
    font.setFamilies(FONTS)
    letters = drawing.Lettering(font, outlines=True)
    small = 0.72 * style.label

    def boxes(label: render.Label) -> list[render.Rect]:
        return drawing.letter_boxes(letters, label, style.label, small, style.bond)

    report = valence.check(part)
    scene = render.build(
        part,
        replace(report, problems={}),
        render.Proportions.of(style),
        boxes,
    )
    labels = []
    if canvas.show_stereo and report.valid and len(part.atoms) <= STEREO_ATOM_LIMIT:
        reach = max(1.0, 1.8 * style.label / style.bond)
        labels = drawing.set_apart(
            drawing.stereo_spots(
                part, stereo.labels(part), canvas.hidden_stereo, reach=min(reach, 1.6)
            ),
            lambda text: (letters.width(text, small, True) / style.bond, small / style.bond),
            [box for label in scene.labels.values() for box in boxes(label)],
            [(line.a, line.b) for line in scene.lines]
            + [(w.tip, w.base[k]) for w in scene.wedges for k in (0, 1)],
        )
    ink = QColor(Qt.GlobalColor.black)
    page = drawing.Page(
        scene,
        letters,
        style.bond,
        QPointF(0, 0),
        line=style.line,
        bold=style.bold,
        label=style.label,
        small=small,
        stereo_size=small,
        tag=0.62 * style.label,
        map=0.67 * style.label,
        ink=ink,
        accent=ink,
        element=_colors(ink) if options.by_element else lambda _symbol: ink,
        problem=ink,
        dash=style.hash / 2,
        stereo=labels,
    )
    scrap = QImage(1, 1, QImage.Format.Format_ARGB32_Premultiplied)
    p = QPainter(scrap)  # drawn once off the page, to learn how large it is
    drawing.draw(p, page)
    p.end()
    box = page.extent
    page.origin = QPointF(EDGE - box.left(), EDGE - box.top())
    return Picture(page, box.width() + 2 * EDGE, box.height() + 2 * EDGE)


def _colors(ink: QColor) -> Callable[[str], QColor]:
    plain = {"C", "H", RGROUP, ATOM_LIST, *QUERY_ATOMS}
    return lambda symbol: ink if symbol in plain else painting.element_color(symbol)


def image(picture: Picture, dpi: int, transparent: bool = False) -> QImage:
    """The picture in pixels, marked with its resolution so that it prints at its true size.
    Raises ``ValueError`` when it would be too large."""
    by = dpi / 72
    size = QSize(math.ceil(picture.width * by), math.ceil(picture.height * by))
    if size.width() * size.height() > MAX_PIXELS:
        raise ValueError("The image would be too large. Choose a lower resolution.")
    kind = QImage.Format.Format_ARGB32_Premultiplied if transparent else QImage.Format.Format_RGB32
    out = QImage(size, kind)
    out.fill(Qt.GlobalColor.transparent if transparent else Qt.GlobalColor.white)
    out.setDotsPerMeterX(round(dpi / 0.0254))
    out.setDotsPerMeterY(round(dpi / 0.0254))
    p = QPainter(out)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.scale(by, by)
    drawing.draw(p, picture.page)
    p.end()
    return out


def file_bytes(picture: Picture, kind: str, dpi: int = 600, transparent: bool = False) -> bytes:
    """The picture as an ``svg``, ``pdf`` or ``png`` file."""
    buffer = QBuffer()
    buffer.open(QIODevice.OpenModeFlag.WriteOnly)
    if kind == "png":
        image(picture, dpi, transparent).save(buffer, "PNG")
        return bytes(buffer.data())
    if kind == "svg":
        size = QSize(math.ceil(picture.width * UNITS), math.ceil(picture.height * UNITS))
        device = QSvgGenerator()
        device.setOutputDevice(buffer)
        device.setResolution(1200)
        device.setSize(size)
        device.setViewBox(QRect(0, 0, size.width(), size.height()))
        device.setTitle("Chemical structure")
        device.setDescription("Drawn with chemsuite")
    else:  # a PDF page is a whole number of points; the drawing on it is not scaled to fit
        device = QPdfWriter(buffer)
        device.setResolution(1200)
        page = QSizeF(math.ceil(picture.width), math.ceil(picture.height))
        exact = QPageSize.SizeMatchPolicy.ExactMatch
        device.setPageSize(QPageSize(page, QPageSize.Unit.Point, "Drawing", exact))
        device.setPageMargins(QMarginsF(0, 0, 0, 0))
        device.setTitle("Chemical structure")
        device.setCreator("chemsuite")
    p = QPainter(device)
    p.scale(UNITS, UNITS)
    drawing.draw(p, picture.page)
    p.end()
    return bytes(buffer.data())
