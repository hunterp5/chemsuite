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
"""Annotations as ChemDraw keeps them, both ways: captions, curves, lone pairs and shapes.

Checked against files ChemDraw 19 to 26 wrote, for what the format's pages leave open: a curve
has three points for each node (the control point before it, the node, the one after it), a lone
pair's box runs from one side of its two dots to the other, and mechanism arrows are arcs as often
as curves; a line is an arrow without heads; and each bracket is a line, up on the left and down on
the right.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import replace
from xml.etree import ElementTree as ET

from chemsuite.chem.sketch import cdx, outline
from chemsuite.chem.sketch.annotations import (
    BOLD,
    CENTER,
    ITALIC,
    LEFT,
    LINE,
    SIZE_LIMITS,
    SUB,
    SUPER,
    Annotation,
    Text,
    as_formula,
    joined,
)
from chemsuite.chem.sketch.mechanisms import CurvedArrow, LonePair
from chemsuite.chem.sketch.outline import Point
from chemsuite.chem.sketch.shapes import BRACKETS, Kind, Shape

ChemDrawError = cdx.CdxError

BOND = 14.4  # points, in the ACS Document 1996 style
#: ChemDraw's text faces for those of a run
FACE_BITS = {BOLD: 1, ITALIC: 2, SUB: 32, SUPER: 64}
_FORMULA_FACE = 96  # sub- and superscript together: ChemDraw's Formula style
_OTHER_FACES = 4 | 8 | 16  # underline, outline, shadow
#: From the top of a :class:`Text`'s box to its first baseline, in text sizes: the middle of a
#: line is the middle of its capitals, which are 0.716 high in Arial.
_BASELINE = (LINE + 0.716) / 2
_ASCENT, _DESCENT = 0.845, 0.21  # of ChemDraw's own boxes round text

LONE_PAIRS = ("LonePair", "LonePairBar")
_PAIR_LENGTH = 3.75 / BOND  # what ChemDraw 20 and 22 write
BRACKET_NAMES = {Kind.SQUARE: "Square", Kind.ROUND: "Round", Kind.CURLY: "Curly"}
_CLOSED, _DASHED, _BOLD, _AT_END, _AT_START, _HALF_END, _HALF_START = 1, 2, 4, 8, 16, 32, 64
_HEAD = {"ArrowheadType": "Solid", "HeadSize": "1000", "ArrowheadCenterSize": "875",
         "ArrowheadWidth": "250"}  # fmt: skip

Lose = Callable[[str], None]


def numbers(text: str | None) -> list[float]:
    try:
        values = [float(v) for v in (text or "").split()]
    except ValueError as err:
        raise ChemDrawError("This ChemDraw file has a position that is not a number.") from err
    if not all(math.isfinite(v) for v in values):
        raise ChemDrawError("This ChemDraw file has a position that is not a number.")
    return values


def decimal(value: float) -> str:
    text = f"{value:.2f}".rstrip("0").rstrip(".")
    return "0" if text in ("-0", "") else text


def _integer(element: ET.Element, name: str) -> int:
    return int(next(iter(numbers(element.get(name))), 0.0))


# -- writing --------------------------------------------------------------------------------------


def write(
    page: ET.Element,
    nid: int,
    note: Annotation,
    at: Callable[[float, float], str],
    colors: dict[str, str],
) -> None:
    """Add *note* to the page; *at* gives a position in points."""
    if isinstance(note, Text):
        _write_text(page, nid, note, at, colors)
        return
    if isinstance(note, CurvedArrow):
        path = note.shaft()
        nodes = [path[0], *path, path[-1]]  # nothing leads to the first node, or on from the last
        head = ("HalfLeft" if note.bulge > 0 else "HalfRight") if note.half else "Full"
        element = ET.SubElement(
            page, "curve", id=str(nid), CurveType=str(_HALF_END if note.half else _AT_END),
            ArrowheadHead=head, CurvePoints=" ".join(at(*p) for p in nodes), **_HEAD,
        )  # fmt: skip
    elif isinstance(note, Shape):
        _write_shape(page, nid, note, at, colors)
        return
    else:
        (x0, y0), (x1, y1) = _pair_ends(note)
        element = ET.SubElement(page, "graphic", id=str(nid), GraphicType="Symbol",
                                BoundingBox=f"{at(x0, y0)} {at(x1, y1)}",
                                SymbolType="LonePair")  # fmt: skip
        ET.SubElement(element, "represent", attribute="Radical", object=str(note.atom))
    if note.color:
        element.set("color", colors[note.color])


def _pair_ends(note: LonePair) -> tuple[Point, Point]:
    a, b = note.dots
    wide = _PAIR_LENGTH / (math.dist(a, b) or 1.0)
    middle = note.center
    return outline.mix(middle, a, wide), outline.mix(middle, b, wide)


def _write_shape(
    page: ET.Element,
    nid: int,
    note: Shape,
    at: Callable[[float, float], str],
    colors: dict[str, str],
) -> None:
    painted = {"color": colors[note.color]} if note.color else {}
    w, h = note.width / 2, note.height / 2
    middle, one, other = at(note.x, note.y), at(*note.at(w, 0)), at(*note.at(0, -h))
    axes = {"Center3D": f"{middle} 0", "MajorAxisEnd3D": f"{one} 0",
            "MinorAxisEnd3D": f"{other} 0"}  # fmt: skip
    if note.kind is Kind.LINE:
        ET.SubElement(
            page, "arrow", id=str(nid), LineType="Dashed" if note.dashed else "Solid",
            FillType="None", Head3D=f"{one} 0", Tail3D=f"{at(*note.at(-w, 0))} 0",
            **_HEAD, **painted,
        )  # fmt: skip
    elif note.kind in BRACKETS:
        name = BRACKET_NAMES[note.kind]
        for side, new in ((-1, str(nid)), (1, "")):
            foot, top = at(*note.at(side * w, -h)), at(*note.at(side * w, h))
            ET.SubElement(
                page, "graphic", id=new, GraphicType="Bracket", BracketType=name, LipSize="60",
                BoundingBox=f"{foot} {top}" if side < 0 else f"{top} {foot}", **painted,
            )  # fmt: skip
    elif note.kind is Kind.ELLIPSE:
        ET.SubElement(
            page, "graphic", id=str(nid), GraphicType="Oval", BoundingBox=f"{one} {middle}",
            OvalType="Dashed" if note.dashed else "", **axes, **painted,
        )  # fmt: skip
    else:
        kinds = ["RoundEdge"] * (note.kind is Kind.ROUNDED) + ["Dashed"] * note.dashed
        x0, y0, x1, y1 = note.box()
        rounded = {"CornerRadius": "1000"} if note.kind is Kind.ROUNDED else {}
        ET.SubElement(
            page, "graphic", id=str(nid), GraphicType="Rectangle",
            BoundingBox=f"{at(x1, y0)} {at(x0, y1)}", RectangleType=" ".join(kinds) or "Plain",
            **rounded, **axes, **painted,
        )  # fmt: skip


def _write_text(
    page: ET.Element,
    nid: int,
    note: Text,
    at: Callable[[float, float], str],
    colors: dict[str, str],
) -> None:
    x0, y0, x1, y1 = note.box()
    (left, top), (right, _foot) = numbers(at(x0, y1)), numbers(at(x1, y0))
    centered = note.align == CENTER
    first = top + _BASELINE * note.size
    last = first + (len(note.lines) - 1) * LINE * note.size
    box = left, first - _ASCENT * note.size, right, last + _DESCENT * note.size
    side = "Center" if centered else "Left"
    caption = ET.SubElement(
        page, "t", id=str(nid), BoundingBox=" ".join(map(decimal, box)),
        p=f"{decimal((left + right) / 2 if centered else left)} {decimal(first)}",
        CaptionJustification=side, Justification=side,
    )  # fmt: skip
    for text, faces in note.runs:
        face = sum(bit for letter, bit in FACE_BITS.items() if letter in faces)
        ET.SubElement(caption, "s", font="3", size=decimal(note.size), face=str(face),
                      color=colors.get(note.color, "0")).text = text  # fmt: skip


# -- reading: positions in points, y up -----------------------------------------------------------


def caption(element: ET.Element, color: Callable[..., str], lose: Lose) -> Text | None:
    runs = []
    parts = element.findall("s")
    for part in parts:
        face = _integer(part, "face")
        faces = "".join(letter for letter, bit in FACE_BITS.items() if face & bit)
        if face & _FORMULA_FACE == _FORMULA_FACE:  # counts below the line, by themselves
            runs += as_formula([(part.text or "", faces.strip(SUB + SUPER))])
        else:
            runs.append((part.text or "", faces))
        if face & _OTHER_FACES:
            lose("underlined, outlined and shadowed text")
    sizes = [max(numbers(s.get("size")), default=10.0) for s in parts]
    side = element.get("CaptionJustification") or element.get("Justification") or "Left"
    if len(set(sizes)) > 1:
        lose("text of several sizes in one place")
    if len({color(s, element) for s in parts}) > 1:
        lose("text of several colors in one place")
    if any(numbers(element.get("RotationAngle"))):
        lose("the turn of some text")
    if any(numbers(element.get("WordWrapWidth"))):
        lose("the line breaks of wrapped text")
    if side in ("Right", "Full") and any("\n" in text for text, _faces in runs):
        lose("the alignment of some text")
    low, high = SIZE_LIMITS
    note = Text(0.0, 0.0, joined(runs), min(high, max(low, sizes[0])),
                CENTER if side == "Center" else LEFT, color(parts[0], element))  # fmt: skip
    x0, y0, x1, y1 = (v * BOND for v in note.box())  # as large as it prints there
    box, at = numbers(element.get("BoundingBox")), numbers(element.get("p"))
    placed = len(box) >= 4 and box[2] > box[0] and box[3] > box[1]
    if placed:
        x = (box[0] + box[2]) / 2 if note.align == CENTER else box[0]
        y = (box[1] + box[3]) / 2
    elif len(at) >= 2:
        x = at[0] - (x1 - x0 if side == "Right" else 0.0)
        y = 0.0
    else:
        lose("text")
        return None
    if len(at) >= 2:  # the baseline says more than the box, which changes with the letters
        y = at[1] - _BASELINE * note.size + (y1 - y0) / 2
    return replace(note, x=x, y=-y)


def curve(element: ET.Element, color: str, lose: Lose) -> CurvedArrow | None:
    """A curve with an arrowhead at one end; other curves are named."""
    kind = _integer(element, "CurveType")
    flat = numbers(element.get("CurvePoints"))
    points = [(x, -y) for x, y in zip(flat[::2], flat[1::2], strict=False)]
    at_end = bool(kind & (_AT_END | _HALF_END)) or _has_head(element, "ArrowheadHead")
    at_start = bool(kind & (_AT_START | _HALF_START)) or _has_head(element, "ArrowheadTail")
    if kind & _CLOSED or not (at_end or at_start) or len(points) < 6 or len(points) % 3:
        lose("curves without an arrowhead")
        return None
    path = tuple(points[1:-1] if at_end else points[1:-1][::-1])
    half = bool(kind & (_HALF_END if at_end else _HALF_START)) or "Half" in (
        element.get("ArrowheadHead" if at_end else "ArrowheadTail") or ""
    )
    if kind & (_DASHED | _BOLD) or (at_end and at_start):
        lose("the style of some curved arrows")
    return CurvedArrow.along(path, half, color)


def _has_head(element: ET.Element, end: str) -> bool:
    return element.get(end) not in (None, "None", "Unspecified")


def arc_arrow(element: ET.Element, color: str, lose: Lose) -> CurvedArrow | None:
    """An arrow drawn as an arc: part of the ellipse whose center and half axes it names, turning
    counterclockwise by its angle from tail to head."""
    names = ("Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D", "Tail3D")
    spots = [numbers(element.get(name))[:2] for name in names]
    sweep = math.radians(numbers(element.get("AngularSize"))[0])
    head, tail = _has_head(element, "ArrowheadHead"), _has_head(element, "ArrowheadTail")
    if not (head or tail) or any(len(p) < 2 for p in spots) or abs(sweep) > 2 * math.pi:
        lose("curves without an arrowhead")
        return None
    center, one, other, first = ((p[0], -p[1]) for p in spots)
    ux, uy, vx, vy = (one[0] - center[0], one[1] - center[1],
                      other[0] - center[0], other[1] - center[1])  # fmt: skip
    turn = ux * vy - uy * vx
    if abs(turn) < 1e-9:
        lose("curves without an arrowhead")
        return None
    x, y = first[0] - center[0], first[1] - center[1]
    start = math.atan2((ux * y - uy * x) / turn, (x * vy - y * vx) / turn)
    path = outline.arc(center, one, other, start, math.copysign(sweep, sweep * turn))
    at = element.get("ArrowheadHead" if head else "ArrowheadTail") or ""
    styled = element.get("LineType", "Solid") != "Solid" or element.get("NoGo") in ("Cross", "Hash")
    if styled or (head and tail) or element.get("ArrowheadType", "Solid") != "Solid":
        lose("the style of some curved arrows")
    return CurvedArrow.along(path if head else path[::-1], "Half" in at, color)


def line(element: ET.Element, color: str, lose: Lose) -> Shape | None:
    """An arrow without heads, or the line of a file from before ChemDraw 8."""
    box = numbers(element.get("BoundingBox"))
    head, tail = (numbers(element.get(end)) or None for end in ("Head3D", "Tail3D"))
    if head is None and tail is None and len(box) >= 4:  # it runs from its head to its tail
        head, tail = box[:2], box[2:4]
    kinds = element.get("LineType", "Solid").split()
    if head is None or tail is None or len(head) < 2 or len(tail) < 2 or head[:2] == tail[:2]:
        lose("lines and shapes")
        return None
    if {"Bold", "Wavy"} & set(kinds):
        lose("bold and wavy lines")
    made = Shape.between((tail[0], -tail[1]), (head[0], -head[1]), dashed="Dashed" in kinds)
    return replace(made, color=color)


def frame(element: ET.Element, color: str, lose: Lose) -> Shape | None:
    """A rectangle or an oval, by its center and half axes, or by its box in older files."""
    oval = element.get("GraphicType") == "Oval"
    kinds = set((element.get("OvalType" if oval else "RectangleType") or "").split())
    kind = Kind.ELLIPSE if oval else Kind.ROUNDED if "RoundEdge" in kinds else Kind.RECTANGLE
    names = ("Center3D", "MajorAxisEnd3D", "MinorAxisEnd3D")
    spots = [numbers(element.get(name))[:2] for name in names]
    box = numbers(element.get("BoundingBox"))
    if all(len(p) == 2 for p in spots):
        center, one, other = ((p[0], -p[1]) for p in spots)
        made = Shape(*center, 2 * math.dist(center, one), 2 * math.dist(center, other), kind,
                     math.atan2(one[1] - center[1], one[0] - center[0]))  # fmt: skip
    elif len(box) >= 4 and not oval:
        made = Shape.between((box[0], -box[1]), (box[2], -box[3]), kind)
    elif len(box) >= 4 and "Circle" in kinds:  # from its edge to its center
        across = 2 * math.dist(box[:2], box[2:4])
        made = Shape(box[2], -box[3], across, across, kind)
    else:
        lose("lines and shapes")
        return None
    if min(made.width, made.height) <= 0:
        lose("lines and shapes")
        return None
    if kinds & {"Shadow", "Shadowed", "Shaded", "Filled", "Bold"}:
        lose("fills, shadows and bold lines of shapes")
    return replace(made, dashed="Dashed" in kinds, color=color)


def bracket_pairs(graphics: list[ET.Element], color: Callable[..., str], lose: Lose) -> list[Shape]:
    """Brackets drawn round something: a left one, which runs up, with the nearest right one
    like it across from it."""
    kinds = {name: kind for kind, name in BRACKET_NAMES.items()}
    out, lefts, rights = [], [], []
    for element in graphics:
        name = element.get("BracketType") or "RoundPair"  # what the format takes it for
        box = numbers(element.get("BoundingBox"))
        kind = kinds.get(name.removesuffix("Pair"))
        if len(box) < 4 or kind is None:
            lose("brackets")
        elif name.endswith("Pair"):
            pair = Shape.between((box[0], -box[1]), (box[2], -box[3]), kind)
            if pair.holds():
                out.append(replace(pair, color=color(element)))
        elif abs(box[0] - box[2]) > 0.5 or box[1] == box[3]:
            lose("turned brackets")
        else:
            (lefts if box[1] > box[3] else rights).append((box, kind, element))
    for (x, foot, _x, top), kind, element in sorted(lefts, key=lambda left: -left[0][0]):
        across = [
            r for r in rights
            if r[1] is kind and r[0][0] > x and abs(r[0][1] - top) + abs(r[0][3] - foot) < 2
        ]  # fmt: skip
        if not across:
            lose("single brackets")
            continue
        right = min(across, key=lambda r: r[0][0])
        rights.remove(right)
        made = Shape.between((x, -foot), (right[0][0], -top), kind)
        out.append(replace(made, color=color(element)))
    if rights:
        lose("single brackets")
    return out
