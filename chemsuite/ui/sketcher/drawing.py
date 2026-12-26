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

"""Drawing a scene (``chemsuite.chem.sketch.render``) with a painter: the same code draws the
canvas and the pictures that are exported, so a picture is what was drawn, in other sizes."""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, field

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

from chemsuite.chem.sketch import render
from chemsuite.chem.sketch.annotations import (
    BOLD,
    CENTER,
    ITALIC,
    LABEL,
    LINE,
    SMALL,
    SUB,
    SUPER,
    Text,
)
from chemsuite.chem.sketch.model import Sketch, enhanced_text
from chemsuite.chem.sketch.outline import Outline, sampled
from chemsuite.chem.sketch.stereo import StereoLabels

Point = tuple[float, float]


class Lettering:
    """Measures and writes text. On the canvas (``outlines=False``) the font is hinted at a
    whole number of pixels; in a picture the letters are outlines at the exact size, so they look
    the same wherever it is opened."""

    MASTER = 200  # pixels the outlines are taken at

    def __init__(self, font: QFont, outlines: bool = False):
        self.font = font
        self.outlines = outlines

    def _at(self, size: float, italic: bool, bold: bool = False) -> tuple[QFont, float]:
        """The font to use, and what its lengths are multiplied by."""
        font = QFont(self.font)
        font.setItalic(italic)
        if bold:
            font.setBold(True)
        pixels = self.MASTER if self.outlines else max(5, round(size))
        font.setPixelSize(pixels)
        return font, size / pixels if self.outlines else 1.0

    def width(self, text: str, size: float, italic: bool = False, bold: bool = False) -> float:
        font, by = self._at(size, italic, bold)
        return QFontMetricsF(font).horizontalAdvance(text) * by

    def cap(self, size: float) -> float:
        font, by = self._at(size, False)
        return QFontMetricsF(font).capHeight() * by

    def ascent(self, size: float) -> float:
        font, by = self._at(size, False)
        return QFontMetricsF(font).ascent() * by

    def height(self, size: float) -> float:
        font, by = self._at(size, False)
        return QFontMetricsF(font).height() * by

    def write(
        self,
        p: QPainter,
        at: QPointF,
        text: str,
        size: float,
        color: QColor,
        italic: bool = False,
        bold: bool = False,
    ) -> None:
        """*text* with the left end of its baseline at *at*."""
        font, by = self._at(size, italic, bold)
        if not self.outlines:
            p.setFont(font)
            p.setPen(color)
            p.drawText(at, text)
            return
        path = QPainterPath()
        path.addText(0, 0, font, text)
        p.save()
        p.translate(at)
        p.scale(by, by)
        p.fillPath(path, color)
        p.restore()


@dataclass
class Page:
    """How a scene is drawn: where, how large and in which colors. Lengths are in the painter's
    units: pixels on the canvas, points in a picture."""

    scene: render.Scene
    letters: Lettering
    scale: float  # units per bond length
    origin: QPointF  # where (0, 0) of the drawing is
    line: float
    bold: float
    label: float  # text sizes
    small: float  # sub- and superscripts
    stereo_size: float
    tag: float
    map: float
    ink: QColor
    accent: QColor  # query atoms, tags and map numbers
    element: Callable[[str], QColor]
    problem: QColor
    dash: float = 0.0  # length of a dash and of a gap; 0 for the painter's own
    #: painted behind text so that lines do not show through it; None leaves the page alone
    paper: QColor | None = None
    bare: frozenset[int] = frozenset()  # atoms whose label gets no paper (they are highlighted)
    stereo: list[tuple[str, Point]] = field(default_factory=list)
    #: grows to hold everything drawn
    extent: QRectF = field(default_factory=QRectF)

    def at(self, p: Point) -> QPointF:
        return QPointF(self.origin.x() + p[0] * self.scale, self.origin.y() - p[1] * self.scale)

    def cover(self, points, spare: float = 0.0) -> None:
        for q in points:
            box = QRectF(q.x() - spare, q.y() - spare, 2 * spare or 1e-6, 2 * spare or 1e-6)
            self.extent = self.extent.united(box)


def draw(p: QPainter, page: Page) -> None:
    """Draw the scene: bonds, arrows, brackets, then the text over them."""
    scene = page.scene
    for line in scene.lines:
        color = _bond_color(page, line.bond)
        _stroke(p, page, line.a, line.b, color, line.bold, line.dashed, flat=line.hash)
    for wedge in scene.wedges:
        color = _bond_color(page, wedge.bond)
        corners = [page.at(wedge.tip), *map(page.at, wedge.base)]
        p.setPen(QPen(Qt.PenStyle.NoPen) if page.dash else _pen(page, color))
        p.setBrush(color)
        p.drawPolygon(QPolygonF(corners))
        p.setBrush(Qt.BrushStyle.NoBrush)
        page.cover(corners, page.line / 2)
    for _oid, a, b in scene.strokes:
        _stroke(p, page, a, b, page.ink)
    for a, b in scene.brackets:
        _stroke(p, page, a, b, page.ink)
    for _nid, given, line in scene.outlines:
        _outline(p, page, line, QColor(given) if given else page.ink)
    for wavy in [*scene.wavy, *scene.stubs]:
        points = [page.at(q) for q in wavy.points]
        path = QPainterPath(points[0])
        for point in points[1:]:
            path.lineTo(point)
        p.setPen(_pen(page, _bond_color(page, wavy.bond)))
        p.drawPath(path)
        page.cover(points, page.line / 2)
    for at, text in scene.tags:
        _centered(p, page, at, text, page.tag, page.accent, page.paper)
    for _aid, at, text in scene.maps:
        _centered(p, page, at, text, page.map, page.accent, None)
    for label in scene.labels.values():
        _label(p, page, label)
    for _nid, note in scene.texts:
        _text(p, page, note)
    faint = QColor(page.ink)
    if page.paper is not None:
        faint.setAlphaF(0.75)
    for text, at in page.stereo:
        _centered(p, page, at, text, page.stereo_size, faint, page.paper, italic=True)


def _bond_color(page: Page, bond: int) -> QColor:
    given = page.scene.colors.get(bond)
    return QColor(given) if given else page.ink


def _pen(page: Page, color: QColor, width: float = 0.0) -> QPen:
    pen = QPen(color, width or page.line)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    return pen


def _stroke(
    p: QPainter,
    page: Page,
    a: Point,
    b: Point,
    color: QColor,
    bold: bool = False,
    dashed: bool = False,
    flat: bool = False,
) -> None:
    pen = _pen(page, color, page.bold if bold else page.line)
    if bold or flat:
        pen.setCapStyle(Qt.PenCapStyle.FlatCap)
    if dashed and page.dash:
        pen.setCapStyle(Qt.PenCapStyle.FlatCap)
        pen.setDashPattern([page.dash / pen.widthF()] * 2)  # Qt counts in pen widths
    elif dashed:
        pen.setStyle(Qt.PenStyle.DashLine)
    p.setPen(pen)
    ends = page.at(a), page.at(b)
    p.drawLine(*ends)
    page.cover(ends, pen.widthF() / 2)


def outline_path(at: Callable[[Point], QPointF], line: Outline) -> QPainterPath:
    points = [at(q) for q in line.points]
    path = QPainterPath(points[0])
    for i in range(1, len(points) - 2, 3):
        path.cubicTo(*points[i : i + 3])
    if line.closed:
        path.closeSubpath()
    return path


def _outline(p: QPainter, page: Page, line: Outline, color: QColor) -> None:
    path = outline_path(page.at, line)
    if line.filled:
        p.fillPath(path, color)
    else:
        pen = _pen(page, color)
        if line.dashed:
            pen.setCapStyle(Qt.PenCapStyle.FlatCap)
            pen.setDashPattern([(page.dash or 0.1 * page.scale) / pen.widthF()] * 2)
        p.strokePath(path, pen)
    spare = 0.0 if line.filled else page.line / 2
    page.cover([page.at(q) for q in sampled(line.points)], spare)


def _centered(
    p: QPainter,
    page: Page,
    at: Point,
    text: str,
    size: float,
    color: QColor,
    paper: QColor | None,
    italic: bool = False,
) -> None:
    letters, center = page.letters, page.at(at)
    width = letters.width(text, size, italic)
    left, cap = center.x() - width / 2, letters.cap(size)
    if paper is not None:
        top = center.y() - letters.ascent(size) / 2 - 1
        p.fillRect(QRectF(left - 1, top, width + 2, letters.height(size)), paper)
    letters.write(p, QPointF(left, center.y() + cap / 2), text, size, color, italic)
    page.extent = page.extent.united(QRectF(left, center.y() - cap * 0.8, width, cap * 1.6))


def _runs(letters: Lettering, label: render.Label, size: float, small: float):
    """Each run of a label as (text, size, left, baseline, width), from the atom's position,
    with y down; the baseline puts capitals in the middle."""
    sizes = [size if kind == "normal" else small for _text, kind in label.runs]
    widths = [letters.width(t, z) for (t, _kind), z in zip(label.runs, sizes, strict=True)]
    cap = letters.cap(size)
    x = -widths[label.center] / 2 - sum(widths[: label.center])
    for (text, kind), at, width in zip(label.runs, sizes, widths, strict=True):
        shift = {"sup": -0.55, "sub": 0.35}.get(kind, 0.0) * cap
        yield text, at, x, cap / 2 + shift, width
        x += width


def letter_boxes(
    letters: Lettering, label: render.Label, size: float, small: float, scale: float
) -> list[render.Rect]:
    """Where a label's letters are, for ``render.build``: boxes in bond lengths, y up."""
    x0, y0 = label.pos
    return [
        (x0 + x / scale, y0 - base / scale, x0 + (x + width) / scale,
         y0 - (base - letters.cap(at)) / scale)
        for _text, at, x, base, width in _runs(letters, label, size, small)
    ]  # fmt: skip


def _label(p: QPainter, page: Page, label: render.Label) -> None:
    letters, center = page.letters, page.at(label.pos)
    runs = list(_runs(letters, label, page.label, page.small))
    left, width = runs[0][2], sum(run[4] for run in runs)
    if page.paper is not None and label.atom not in page.bare:
        top = letters.cap(page.label) / 2 - letters.ascent(page.label)
        box = QRectF(left - 1, top, width + 2, letters.height(page.label))
        p.fillRect(box.translated(center), page.paper)
    if label.problem:
        color = page.problem
    else:
        color = QColor(label.color) if label.color else page.element(label.symbol)
    for text, size, x, base, wide in runs:
        letters.write(p, center + QPointF(x, base), text, size, color)
        high = letters.cap(size)  # a little below the baseline too: y, Q, brackets
        box = QRectF(center.x() + x, center.y() + base - high * 1.05, wide, high * 1.35)
        page.extent = page.extent.united(box)


def _text_runs(letters: Lettering, note: Text, label: float):
    """Each run of *note* as (text, faces, size, left, baseline, width), from its position with
    y down; *label* is the size atom labels are drawn at."""
    size = label * note.size / LABEL
    lines = note.lines
    high, cap = LINE * size, letters.cap(size)
    for k, line in enumerate(lines):
        sizes = [size * (SMALL if {SUB, SUPER} & set(faces) else 1) for _t, faces in line]
        widths = [
            letters.width(text, at, ITALIC in faces, BOLD in faces)
            for (text, faces), at in zip(line, sizes, strict=True)
        ]
        x = -sum(widths) / 2 if note.align == CENTER else 0.0
        base = (k - (len(lines) - 1) / 2) * high + cap / 2
        for (text, faces), at, width in zip(line, sizes, widths, strict=True):
            shift = (0.35 if SUB in faces else -0.55 if SUPER in faces else 0.0) * cap
            yield text, faces, at, x, base + shift, width
            x += width


def text_rect(letters: Lettering, note: Text, label: float) -> QRectF:
    """The room text takes round its position."""
    runs = list(_text_runs(letters, note, label))
    left = min((run[3] for run in runs), default=0.0)
    right = max((run[3] + run[5] for run in runs), default=0.0)
    high = len(note.lines) * LINE * label * note.size / LABEL
    return QRectF(left, -high / 2, right - left, high)


def _text(p: QPainter, page: Page, note: Text) -> None:
    color, at = QColor(note.color) if note.color else page.ink, page.at((note.x, note.y))
    for text, faces, size, x, base, _width in _text_runs(page.letters, note, page.label):
        spot = at + QPointF(x, base)
        page.letters.write(p, spot, text, size, color, ITALIC in faces, BOLD in faces)
    page.extent = page.extent.united(text_rect(page.letters, note, page.label).translated(at))


# -- R/S and E/Z labels ---------------------------------------------------------------------------


def _away(here: Point, spots: list[Point], distance: float) -> Point:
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


def stereo_spots(
    sketch: Sketch,
    labels: StereoLabels,
    hidden: set[tuple[str, int]],
    enhanced: bool = True,
    reach: float = 1.0,
) -> list[tuple[str, Point, Point]]:
    """(text, position, the atom or bond's middle it belongs to) of each R/S and E/Z label shown;
    *reach* sets them further off, for larger text."""
    out = []
    shown = {aid: f"({code})" for aid, code in labels.atoms.items()}
    for aid, atom in sketch.atoms.items():
        group = enhanced_text(atom.enhanced)
        if group and enhanced:
            shown[aid] = f"{shown[aid]} {group}" if aid in shown else group
    for aid, text in sorted(shown.items()):
        if ("atom", aid) in hidden or aid not in sketch.atoms:
            continue
        spots = [sketch.atoms[n].pos for n in sketch.neighbors(aid)]
        here = sketch.atoms[aid].pos
        out.append((text, _away(here, spots, 0.62 * reach), here))
    for bid, code in sorted(labels.bonds.items()):
        if ("bond", bid) in hidden or bid not in sketch.bonds:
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
            for n in sketch.neighbors(end)
            if n not in (bond.begin, bond.end)
        ]
        side = sum((o[0] - mid[0]) * normal[0] + (o[1] - mid[1]) * normal[1] for o in others)
        off = (-0.42 if side > 0 else 0.42) * reach  # the side with fewer substituents
        out.append((f"({code})", (mid[0] + normal[0] * off, mid[1] + normal[1] * off), mid))
    return out


def set_apart(
    spots: list[tuple[str, Point, Point]],
    size: Callable[[str], tuple[float, float]],
    letters: list[render.Rect],
    lines: list[tuple[Point, Point]],
) -> list[tuple[str, Point]]:
    """Move labels that would lie on each other, on atom labels or on bonds to the clearest spot
    round what they belong to. *size* gives a text's width and height; lengths in bond lengths."""
    out: list[tuple[str, Point]] = []
    placed: list[render.Rect] = []
    for text, first, owner in spots:
        w, h = size(text)

        def box(at: Point, w=w, h=h) -> render.Rect:
            return (at[0] - w / 2, at[1] - h / 2, at[0] + w / 2, at[1] + h / 2)

        def cost(at: Point, first=first, box=box) -> float:
            here = box(at)
            on_text = sum(_overlap(here, other) for other in (*placed, *letters))
            on_lines = sum(render.crosses(a, b, here) for a, b in lines)
            return 10 * (on_text > 0) + 20 * on_text + on_lines + 0.1 * math.dist(at, first)

        reach = math.dist(first, owner)
        around = [
            (owner[0] + reach * far * math.cos(k * math.pi / 12),
             owner[1] + reach * far * math.sin(k * math.pi / 12))
            for far in (1.0, 1.3)
            for k in range(24)
        ]  # fmt: skip
        best = min((first, *around), key=cost)
        placed.append(box(best))
        out.append((text, best))
    return out


def _overlap(a: render.Rect, b: render.Rect) -> float:
    """The area two boxes share."""
    w, h = min(a[2], b[2]) - max(a[0], b[0]), min(a[3], b[3]) - max(a[1], b[1])
    return w * h if w > 0 and h > 0 else 0.0
