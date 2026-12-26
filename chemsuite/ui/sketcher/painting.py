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

from functools import lru_cache
from typing import TYPE_CHECKING

from PySide6.QtCore import QRectF, Qt
from PySide6.QtGui import (
    QColor,
    QPainter,
    QPen,
)
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from chemsuite.chem.sketch import render
from chemsuite.chem.sketch.model import ATOM_LIST, QUERY_ATOMS, RGROUP
from chemsuite.ui.shell.look import error_color, warning_color
from chemsuite.ui.shell.theme import is_dark
from chemsuite.ui.sketcher import drawing, handles
from chemsuite.ui.sketcher.tools import OBJECT_KINDS

if TYPE_CHECKING:
    from chemsuite.ui.sketcher.canvas import SketchCanvas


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

    problem = error_color(pal)
    page = drawing.Page(
        canvas.scene,
        drawing.Lettering(canvas.font()),
        s,
        canvas.origin,
        line=max(1.2, 0.04 * s),
        bold=max(2.4, render.BOLD_WIDTH * s),
        label=canvas.label_px(),
        small=0.3 * s,
        stereo_size=0.72 * canvas.label_px(),
        tag=0.26 * s,
        map=0.28 * s,
        ink=ink,
        accent=pal.link().color(),
        element=lambda symbol: _atom_color(canvas, symbol, dark),
        problem=problem,
        paper=pal.base().color(),
        bare=frozenset(canvas.selected_atoms)
        | ({canvas.hover.id} if canvas.hover.kind == "atom" else frozenset()),
        stereo=stereo_labels(canvas),
    )
    drawing.draw(p, page)
    for aid in canvas.scene.problems:
        if aid in canvas.sketch.atoms:
            center = canvas.to_screen(canvas.sketch.atoms[aid].pos)
            p.setPen(QPen(problem, max(1.0, 0.03 * s), Qt.PenStyle.DotLine))
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawEllipse(center, 0.36 * s, 0.36 * s)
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
    handles.paint(canvas, p)
    canvas.tool.paint(canvas, p)
    p.end()


def element_color(symbol: str, dark: bool = False) -> QColor:
    """RDKit's color for an element."""
    return QColor.fromRgbF(*_element_rgb(symbol, dark))


def _atom_color(canvas: SketchCanvas, symbol: str, dark: bool) -> QColor:
    """RDKit's element color (its dark-mode palette on dark themes); C and H use the text
    color so they read on any background, R-groups and query atoms the link color."""
    if symbol in ("C", "H"):
        return canvas.palette().text().color()
    if symbol in QUERY_ATOMS or symbol in (RGROUP, ATOM_LIST):
        return canvas.palette().link().color()
    return element_color(symbol, dark)


def stereo_labels(canvas: SketchCanvas) -> list[tuple[str, tuple[float, float]]]:
    """(text, position in the drawing) of each R/S and E/Z label shown."""
    spots = drawing.stereo_spots(
        canvas.sketch, canvas.stereo, canvas.hidden_stereo, canvas.show_stereo
    )
    return [(text, at) for text, at, _owner in spots]


def _paint_highlights(canvas: SketchCanvas, p: QPainter, highlight: QColor) -> None:
    s = canvas.scale
    selected = QColor(highlight)
    selected.setAlpha(110)
    hovered = QColor(highlight)
    hovered.setAlpha(70)
    hover_object = {canvas.hover.id} if canvas.hover.kind in OBJECT_KINDS else set()
    for color, atoms, bonds, objects in (
        (selected, canvas.selected_atoms, canvas.selected_bonds, canvas.selected_objects),
        (
            hovered,
            {canvas.hover.id} if canvas.hover.kind == "atom" else set(),
            {canvas.hover.id} if canvas.hover.kind == "bond" else set(),
            hover_object,
        ),
    ):
        pen = QPen(color, 0.3 * s)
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
        p.setBrush(color)
        for nid, _color, line in canvas.scene.outlines:
            if nid in objects:
                p.strokePath(drawing.outline_path(canvas.to_screen, line), QPen(color, 0.2 * s))
        for nid in {nid for nid, _note in canvas.scene.texts} & objects:
            x0, y0, x1, y1 = canvas.annotation_box(nid)
            around = QRectF(canvas.to_screen((x0, y1)), canvas.to_screen((x1, y0)))
            p.drawRoundedRect(around.adjusted(-3, -1, 3, 1), 4, 4)
        for aid in atoms:
            atom = canvas.sketch.atoms.get(aid)
            if atom is not None:
                p.drawEllipse(canvas.to_screen(atom.pos), 0.28 * s, 0.28 * s)
        p.setBrush(Qt.BrushStyle.NoBrush)
