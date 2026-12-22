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

"""Painting the sketcher's canvas: the scene from ``chemsuite.chem.sketch.render`` in the
theme's colors, with the selection, stereo labels and warnings over it."""

from __future__ import annotations

import math
from functools import lru_cache
from typing import TYPE_CHECKING

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontMetricsF,
    QPainter,
    QPainterPath,
    QPen,
    QPolygonF,
)
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from chemsuite.chem.sketch import render
from chemsuite.chem.sketch.model import ATOM_LIST, QUERY_ATOMS, RGROUP, enhanced_text
from chemsuite.ui.shell.look import error_color, warning_color
from chemsuite.ui.shell.theme import is_dark

if TYPE_CHECKING:
    from chemsuite.apps.table.sketcher.canvas import SketchCanvas


def _away(here, spots, distance: float):
    """A point *distance* from *here* in the middle of the widest gap between its bonds to
    *spots* (below-right when it has none)."""
    if not spots:
        return (here[0] + distance * 0.7, here[1] - distance * 0.7)
    angles = sorted(math.atan2(y - here[1], x - here[0]) for x, y in spots)
    if len(angles) == 1:
        best = angles[0] + math.pi
    else:
        gaps = [
            ((angles[(k + 1) % len(angles)] - a) % (2 * math.pi) or 2 * math.pi, a)
            for k, a in enumerate(angles)
        ]
        width, start = max(gaps)
        best = start + width / 2
    return (here[0] + math.cos(best) * distance, here[1] + math.sin(best) * distance)


@lru_cache(maxsize=256)
def _element_rgb(symbol: str, dark: bool) -> tuple[float, float, float]:
    options = rdMolDraw2D.MolDrawOptions()
    if dark:
        rdMolDraw2D.SetDarkMode(options)
    palette = options.getAtomPalette()
    try:
        number = Chem.GetPeriodicTable().GetAtomicNumber(symbol)
    except (RuntimeError, ValueError):
        number = 0
    r, g, b, _a = palette.get(number, palette.get(-1, (0.0, 0.0, 0.0, 1.0)))
    return r, g, b


def paint(canvas: SketchCanvas) -> None:
    p = QPainter(canvas)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    pal = canvas.palette()
    dark = is_dark(pal)
    p.fillRect(canvas.rect(), pal.base())
    ink = pal.text().color()
    highlight = QColor(pal.highlight().color())
    s = canvas.scale

    _paint_highlights(canvas, p, highlight)

    pen = QPen(ink, max(1.2, 0.04 * s))
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    for line in canvas.scene.lines:
        pen.setStyle(Qt.PenStyle.DashLine if line.dashed else Qt.PenStyle.SolidLine)
        p.setPen(pen)
        p.drawLine(canvas.to_screen(line.a), canvas.to_screen(line.b))
    pen.setStyle(Qt.PenStyle.SolidLine)
    p.setPen(pen)
    p.setBrush(ink)
    for wedge in canvas.scene.wedges:
        p.drawPolygon(QPolygonF([canvas.to_screen(wedge.tip), *map(canvas.to_screen, wedge.base)]))
    p.setBrush(Qt.BrushStyle.NoBrush)
    for _oid, a, b in canvas.scene.strokes:
        p.drawLine(canvas.to_screen(a), canvas.to_screen(b))
    for a, b in canvas.scene.brackets:
        p.drawLine(canvas.to_screen(a), canvas.to_screen(b))
    for wavy in [*canvas.scene.wavy, *canvas.scene.stubs]:
        path = QPainterPath(canvas.to_screen(wavy.points[0]))
        for point in wavy.points[1:]:
            path.lineTo(canvas.to_screen(point))
        p.drawPath(path)
    _paint_tags(canvas, p, pal.link().color(), pal.base().color())
    _paint_maps(canvas, p, pal.link().color())

    font = QFont(canvas.font())
    font.setPixelSize(max(6, round(0.42 * s)))
    small = QFont(font)
    small.setPixelSize(max(5, round(0.3 * s)))
    problem = error_color(pal)
    for label in canvas.scene.labels.values():
        colour = problem if label.problem else _atom_colour(canvas, label.symbol, dark)
        _paint_label(canvas, p, label, font, small, colour, pal.base().color())
    _paint_stereo(canvas, p, font, ink, pal.base().color())
    for aid in canvas.scene.problems:
        if aid in canvas.sketch.atoms:
            centre = canvas.to_screen(canvas.sketch.atoms[aid].pos)
            p.setPen(QPen(problem, max(1.0, 0.03 * s), Qt.PenStyle.DotLine))
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawEllipse(centre, 0.36 * s, 0.36 * s)
    warn = warning_color(pal)
    for bid in canvas.wedge_problems:
        bond = canvas.sketch.bonds.get(bid)
        if bond is None:
            continue
        a, b = canvas.sketch.atoms[bond.begin].pos, canvas.sketch.atoms[bond.end].pos
        mid = canvas.to_screen(((a[0] + b[0]) / 2, (a[1] + b[1]) / 2))
        p.setPen(QPen(warn, max(1.0, 0.03 * s), Qt.PenStyle.DotLine))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawEllipse(mid, 0.42 * s, 0.42 * s)
    canvas.tool.paint(canvas, p)
    p.end()


def _atom_colour(canvas: SketchCanvas, symbol: str, dark: bool) -> QColor:
    """RDKit's element colour (its dark-mode palette on dark themes); C and H use the text
    colour so they read on any background, R-groups and query atoms the link colour."""
    if symbol in ("C", "H"):
        return canvas.palette().text().color()
    if symbol in QUERY_ATOMS or symbol in (RGROUP, ATOM_LIST):
        return canvas.palette().link().color()
    r, g, b = _element_rgb(symbol, dark)
    return QColor.fromRgbF(r, g, b)


def _paint_tags(canvas: SketchCanvas, p: QPainter, colour: QColor, base: QColor) -> None:
    """Query-bond tags (S/D, Rng …) and attachment-point numbers, small, in the link
    colour that query atoms use."""
    if not canvas.scene.tags:
        return
    font = QFont(canvas.font())
    font.setPixelSize(max(5, round(0.26 * canvas.scale)))
    metrics = QFontMetricsF(font)
    p.setFont(font)
    for at, text in canvas.scene.tags:
        centre = canvas.to_screen(at)
        width = metrics.horizontalAdvance(text)
        p.fillRect(QRectF(centre.x() - width / 2 - 1, centre.y() - metrics.ascent() / 2 - 1,
                          width + 2, metrics.height()), base)  # fmt: skip
        p.setPen(colour)
        p.drawText(QPointF(centre.x() - width / 2, centre.y() + metrics.capHeight() / 2), text)


def _paint_maps(canvas: SketchCanvas, p: QPainter, colour: QColor) -> None:
    """Atom-atom map numbers, small, beside their atoms."""
    if not canvas.scene.maps:
        return
    font = QFont(canvas.font())
    font.setPixelSize(max(5, round(0.28 * canvas.scale)))
    metrics = QFontMetricsF(font)
    p.setFont(font)
    p.setPen(colour)
    for _aid, at, text in canvas.scene.maps:
        centre = canvas.to_screen(at)
        width = metrics.horizontalAdvance(text)
        p.drawText(QPointF(centre.x() - width / 2, centre.y() + metrics.capHeight() / 2), text)


def stereo_label_positions(canvas: SketchCanvas) -> list[tuple[str, QPointF]]:
    """(text, screen position) of each R/S and E/Z label shown."""
    sketch, out = canvas.sketch, []
    shown = {aid: f"({code})" for aid, code in canvas.stereo.atoms.items()}
    for aid, atom in sketch.atoms.items():
        group = enhanced_text(atom.enhanced)
        if group and canvas.show_stereo:
            shown[aid] = f"{shown[aid]} {group}" if aid in shown else group
    for aid, text in sorted(shown.items()):
        if ("atom", aid) in canvas.hidden_stereo or aid not in sketch.atoms:
            continue
        here = sketch.atoms[aid].pos
        spots = [sketch.atoms[n].pos for n in sketch.neighbours(aid)]
        out.append((text, canvas.to_screen(_away(here, spots, 0.62))))
    for bid, code in sorted(canvas.stereo.bonds.items()):
        if ("bond", bid) in canvas.hidden_stereo or bid not in sketch.bonds:
            continue
        bond = sketch.bonds[bid]
        a, b = sketch.atoms[bond.begin].pos, sketch.atoms[bond.end].pos
        mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        dx, dy = b[0] - a[0], b[1] - a[1]
        length = math.hypot(dx, dy) or 1.0
        normal = (-dy / length, dx / length)
        others = [
            sketch.atoms[n].pos
            for end in (bond.begin, bond.end)
            for n in sketch.neighbours(end)
            if n not in (bond.begin, bond.end)
        ]
        side = sum((o[0] - mid[0]) * normal[0] + (o[1] - mid[1]) * normal[1] for o in others)
        sign = -1.0 if side > 0 else 1.0  # the side with fewer substituents
        spot = (mid[0] + sign * normal[0] * 0.42, mid[1] + sign * normal[1] * 0.42)
        out.append((f"({code})", canvas.to_screen(spot)))
    return out


def _paint_stereo(
    canvas: SketchCanvas, p: QPainter, font: QFont, ink: QColor, base: QColor
) -> None:
    labels = stereo_label_positions(canvas)
    if not labels:
        return
    italic = QFont(font)
    italic.setItalic(True)
    italic.setPixelSize(max(5, round(font.pixelSize() * 0.72)))
    metrics = QFontMetricsF(italic)
    colour = QColor(ink)
    colour.setAlphaF(0.75)
    p.setFont(italic)
    for text, at in labels:
        width = metrics.horizontalAdvance(text)
        box = QRectF(at.x() - width / 2 - 1, at.y() - metrics.ascent() / 2 - 2,
                     width + 2, metrics.height())  # fmt: skip
        p.fillRect(box, base)
        p.setPen(colour)
        p.drawText(QPointF(at.x() - width / 2, at.y() + metrics.capHeight() / 2), text)


def _paint_highlights(canvas: SketchCanvas, p: QPainter, highlight: QColor) -> None:
    s = canvas.scale
    selected = QColor(highlight)
    selected.setAlpha(110)
    hovered = QColor(highlight)
    hovered.setAlpha(70)
    hover_object = {canvas.hover.id} if canvas.hover.kind in ("arrow", "plus") else set()
    for colour, atoms, bonds, objects in (
        (selected, canvas.selected_atoms, canvas.selected_bonds, canvas.selected_objects),
        (
            hovered,
            {canvas.hover.id} if canvas.hover.kind == "atom" else set(),
            {canvas.hover.id} if canvas.hover.kind == "bond" else set(),
            hover_object,
        ),
    ):
        pen = QPen(colour, 0.3 * s)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        p.setPen(pen)
        for bid in bonds:
            bond = canvas.sketch.bonds.get(bid)
            if bond is not None:
                p.drawLine(
                    canvas.to_screen(canvas.sketch.atoms[bond.begin].pos),
                    canvas.to_screen(canvas.sketch.atoms[bond.end].pos),
                )
        for _oid, a, b in canvas.scene.strokes:
            if _oid in objects:
                p.drawLine(canvas.to_screen(a), canvas.to_screen(b))
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(colour)
        for aid in atoms:
            atom = canvas.sketch.atoms.get(aid)
            if atom is not None:
                p.drawEllipse(canvas.to_screen(atom.pos), 0.28 * s, 0.28 * s)
        p.setBrush(Qt.BrushStyle.NoBrush)


def _paint_label(
    canvas: SketchCanvas, p: QPainter, label: render.Label, font: QFont, small: QFont, colour, base
) -> None:
    big, little = QFontMetricsF(font), QFontMetricsF(small)
    widths = [
        (little if kind != "normal" else big).horizontalAdvance(text) for text, kind in label.runs
    ]
    centre = canvas.to_screen(label.pos)
    left = centre.x() - widths[label.centre] / 2 - sum(widths[: label.centre])
    baseline = centre.y() + big.capHeight() / 2
    box = QRectF(left - 1, baseline - big.ascent(), sum(widths) + 2, big.height())
    hovered = canvas.hover.kind == "atom" and canvas.hover.id == label.atom
    if not hovered and label.atom not in canvas.selected_atoms:
        p.fillRect(box, base)  # keep bond ends from showing through the label
    p.setPen(colour)
    x = left
    for (text, kind), width in zip(label.runs, widths, strict=True):
        if kind == "normal":
            p.setFont(font)
            p.drawText(QPointF(x, baseline), text)
        else:
            p.setFont(small)
            shift = -big.capHeight() * 0.55 if kind == "sup" else big.capHeight() * 0.35
            p.drawText(QPointF(x, baseline + shift), text)
        x += width
