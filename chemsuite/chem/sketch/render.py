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

"""What to draw for a sketch, in model units, so the canvas only paints.

Conventions follow common structure-drawing practice (ACS style, as RDKit's
``SetACS1996Mode`` also draws): carbon is unlabeled unless it is alone or carries a charge,
isotope or radical; a heteroatom shows its hydrogens; a ring double bond has its second line
inside the ring; a chain double bond with substituents on one side has its second line on that
side, and otherwise the two lines are centered.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from chemsuite.chem.sketch import geometry, sgroups
from chemsuite.chem.sketch.annotations import Text
from chemsuite.chem.sketch.model import Arrow, ArrowKind, Group, Look, Order, Sketch, Stereo
from chemsuite.chem.sketch.outline import Outline
from chemsuite.chem.sketch.valence import Report

if TYPE_CHECKING:
    from chemsuite.chem.sketch.style import Style

Point = tuple[float, float]

#: Second line of a double bond: offset and how far it is pulled in at each end (bond lengths).
DOUBLE_OFFSET = 0.18
INNER_TRIM = 0.14
TRIPLE_OFFSET = 0.15
WEDGE_WIDTH = 0.2
HASH_STEP = 0.11
DATIVE_HEAD = 0.24  # length of a dative bond's arrowhead
#: Radius around a labeled atom that bonds stop short of.
LABEL_GAP = 0.24
BOLD_WIDTH = 0.14


@dataclass(frozen=True)
class Proportions:
    """Sizes in bond lengths. The defaults are the canvas's own, made for reading on a screen;
    :meth:`of` gives a printed style's."""

    double: float = DOUBLE_OFFSET
    triple: float = TRIPLE_OFFSET
    wedge: float = WEDGE_WIDTH
    hash: float = HASH_STEP
    bold: float = BOLD_WIDTH
    margin: float = 0.0  # between a measured label and the bonds that stop at it

    @classmethod
    def of(cls, style: Style) -> Proportions:
        apart = style.spacing / 100
        return cls(apart, apart, style.wedge / style.bond, style.hash / style.bond,
                   style.bold / style.bond, style.margin / style.bond)  # fmt: skip


SCREEN = Proportions()
Rect = tuple[float, float, float, float]


@dataclass(frozen=True)
class Line:
    a: Point
    b: Point
    bond: int
    dashed: bool = False
    bold: bool = False
    hash: bool = False  # one of the short lines across a hashed bond


@dataclass(frozen=True)
class Wedge:
    """A filled triangle: ``tip`` at the stereocenter, ``base`` the two far corners."""

    tip: Point
    base: tuple[Point, Point]
    bond: int


@dataclass(frozen=True)
class Wavy:
    points: tuple[Point, ...]
    bond: int


@dataclass(frozen=True)
class Label:
    """An atom label as runs of (text, "normal" | "sub" | "sup").

    ``center`` is the index of the run that sits on the atom (the element symbol); other runs
    extend to its left or right as they come.
    """

    atom: int
    pos: Point
    runs: tuple[tuple[str, str], ...]
    center: int
    symbol: str
    problem: str = ""
    color: str = ""


@dataclass
class Scene:
    lines: list[Line] = field(default_factory=list)
    wedges: list[Wedge] = field(default_factory=list)
    wavy: list[Wavy] = field(default_factory=list)
    labels: dict[int, Label] = field(default_factory=dict)
    problems: dict[int, str] = field(default_factory=dict)
    #: small text beside query bonds and attachment points: (position, text)
    tags: list[tuple[Point, str]] = field(default_factory=list)
    #: attachment-point stubs: wavy lines from the atom
    stubs: list[Wavy] = field(default_factory=list)
    #: reaction arrows and plus signs as plain strokes: (object id, from, to)
    strokes: list[tuple[int, Point, Point]] = field(default_factory=list)
    #: atom-atom map numbers: (atom, position, text)
    maps: list[tuple[int, Point, str]] = field(default_factory=list)
    #: polymer brackets as plain strokes
    brackets: list[tuple[Point, Point]] = field(default_factory=list)
    #: text written on the page: (object id, text)
    texts: list[tuple[int, Text]] = field(default_factory=list)
    #: lines and shapes drawn beside the chemistry: (object id, its color or "", the line)
    outlines: list[tuple[int, str, Outline]] = field(default_factory=list)
    #: bonds the user gave a color: bond -> "#rrggbb"
    colors: dict[int, str] = field(default_factory=dict)


#: Tags on query bonds (Ketcher and ChemDraw label these bonds in the same spirit).
QUERY_TAGS = {
    Order.ANY: "Any",  # a dashed line alone may be only a style
    Order.SINGLE_OR_DOUBLE: "S/D",
    Order.SINGLE_OR_AROMATIC: "S/A",
    Order.DOUBLE_OR_AROMATIC: "D/A",
}
TOPOLOGY_TAGS = {1: "Rng", 2: "Chn"}


def shows_label(sketch: Sketch, aid: int) -> bool:
    atom = sketch.atoms[aid]
    if atom.symbol != "C" or atom.is_query:
        return True
    return bool(atom.charge or atom.isotope or atom.radical) or sketch.degree(aid) == 0


def _charge_text(charge: int) -> str:
    if not charge:
        return ""
    sign = "+" if charge > 0 else "−"
    return f"{abs(charge) if abs(charge) > 1 else ''}{sign}"


def label_runs(sketch: Sketch, aid: int, hydrogens: int) -> tuple[list[tuple[str, str]], int]:
    """The runs of an atom's label and the index of its element symbol."""
    atom = sketch.atoms[aid]
    symbol = atom.label
    runs: list[tuple[str, str]] = []
    if atom.is_query:
        pass  # R1, A, [C,N,O]: no isotope; the label is the whole symbol
    elif atom.symbol == "H" and atom.isotope in (2, 3):
        symbol = "D" if atom.isotope == 2 else "T"
    elif atom.isotope:
        runs.append((str(atom.isotope), "sup"))
    center = len(runs)
    runs.append((symbol, "normal"))
    h_runs: list[tuple[str, str]] = []
    if hydrogens:
        h_runs.append(("H", "normal"))
        if hydrogens > 1:
            h_runs.append((str(hydrogens), "sub"))
    tail = []
    if atom.radical:
        tail.append(("•" * atom.radical, "sup"))
    if atom.charge:
        tail.append((_charge_text(atom.charge), "sup"))
    if h_runs and _hydrogens_left(sketch, aid):
        runs = h_runs + runs
        center += len(h_runs)
        runs += tail
    else:
        runs += h_runs + tail
    return runs, center


def _hydrogens_left(sketch: Sketch, aid: int) -> bool:
    """Hydrogens go on the side away from the bonds: left when every bond points right."""
    here = sketch.atoms[aid]
    xs = [sketch.atoms[n].x - here.x for n in sketch.neighbors(aid)]
    return bool(xs) and all(x > 0.1 for x in xs)


def group_runs(sketch: Sketch, group: Group) -> tuple[list[tuple[str, str]], int]:
    """A contracted abbreviation's label, written from its attachment atom outwards.

    The first letter sits on the attachment atom (CO₂Me); when the bond comes in from the
    right the mirrored form is used and its last letter sits there (MeO₂C).
    """
    from chemsuite.chem.sketch.abbrev import display, find

    entry = find(group.label)
    here = sketch.atoms[group.attach]
    outside = [n for n in sketch.neighbors(group.attach) if n not in group.atoms]
    from_right = bool(outside) and all(sketch.atoms[n].x > here.x + 0.1 for n in outside)
    text = entry.left_label if (entry and from_right) else group.label
    runs = display(text)
    if from_right:
        last, kind = runs[-1]
        runs[-1:] = [(last[:-1], kind), (last[-1], kind)] if len(last) > 1 else [(last, kind)]
        runs = [r for r in runs if r[0]]
        return runs, len(runs) - 1
    first, kind = runs[0]
    runs[:1] = [(first[0], kind), (first[1:], kind)] if len(first) > 1 else [(first, kind)]
    return [r for r in runs if r[0]], 0


def build(  # noqa: C901 - one branch per drawn element
    sketch: Sketch,
    report: Report,
    sizes: Proportions = SCREEN,
    measure: Callable[[Label], list[Rect]] | None = None,
) -> Scene:
    """What to draw. With *measure*, which gives the boxes (left, bottom, right, top) a label's
    letters fill, bonds stop ``sizes.margin`` short of the letters themselves; without it, at a
    fixed distance from the atom."""
    scene = Scene(problems=dict(report.problems))
    scene.colors = {bid: b.color for bid, b in sketch.bonds.items() if b.color}
    hidden = sketch.hidden_atoms()
    labeled = {aid for aid in sketch.atoms if shows_label(sketch, aid)}
    labeled |= set(report.problems)
    labeled -= hidden
    contracted = {g.attach: g for g in sketch.groups.values() if not g.expanded}
    for aid, group in contracted.items():
        problem = next((report.problems[a] for a in group.atoms if a in report.problems), "")
        runs, center = group_runs(sketch, group)
        here = sketch.atoms[aid]
        scene.labels[aid] = Label(aid, here.pos, tuple(runs), center, "C", problem, here.color)
        labeled.add(aid)
    for aid in labeled - set(contracted):
        runs, center = label_runs(sketch, aid, report.hydrogens.get(aid, 0))
        scene.labels[aid] = Label(
            aid,
            sketch.atoms[aid].pos,
            tuple(runs),
            center,
            sketch.atoms[aid].symbol,
            report.problems.get(aid, ""),
            sketch.atoms[aid].color,
        )
    boxes = _boxes(scene, measure, sizes.margin) if measure is not None else None
    rings = geometry.ring_centers(sketch)
    for bid, bond in sketch.bonds.items():
        if bond.begin in hidden or bond.end in hidden:
            continue
        a, b = sketch.atoms[bond.begin].pos, sketch.atoms[bond.end].pos
        if math.dist(a, b) < 1e-6:
            continue
        ends = (bond.begin, bond.end)

        def beside(d: float, a=a, b=b, ends=ends) -> tuple[Point, Point]:
            """The bond's line moved *d* to its left, stopping short of the labels."""
            if boxes is None:
                return _offset(*_trim(a, b, ends[0] in labeled, ends[1] in labeled), d)
            return _clear(*_offset(a, b, d), boxes.get(ends[0], ()), boxes.get(ends[1], ()))

        p, q = beside(0.0)
        tag = " ".join(t for t in (QUERY_TAGS.get(bond.order, ""),
                                   TOPOLOGY_TAGS.get(bond.topology, "")) if t)  # fmt: skip
        if tag:
            off = _offset(a, b, -0.3)
            scene.tags.append((((off[0][0] + off[1][0]) / 2, (off[0][1] + off[1][1]) / 2), tag))
        if bond.order.is_query:  # any or either-of: a dashed line, the tag says which
            scene.lines.append(Line(p, q, bid, dashed=True))
            continue
        if bond.order is Order.DATIVE:  # an arrow from the donor to the acceptor
            head = _dative_head(p, q, bid)
            back = head.base
            mid = ((back[0][0] + back[1][0]) / 2, (back[0][1] + back[1][1]) / 2)
            scene.lines.append(Line(p, mid, bid))
            scene.wedges.append(head)
        elif bond.stereo is Stereo.WEDGE and bond.order is Order.SINGLE:
            scene.wedges.append(_wedge(p, q, bid, sizes.wedge))
        elif bond.stereo is Stereo.HASH and bond.order is Order.SINGLE:
            scene.lines.extend(_hashes(p, q, bid, sizes.wedge, sizes.hash))
        elif bond.stereo is Stereo.EITHER and bond.order is Order.SINGLE:
            scene.wavy.append(Wavy(_wave(p, q), bid))
        elif bond.order is Order.SINGLE and bond.look is Look.HASHED:
            scene.lines.extend(_hashes(p, q, bid, sizes.bold, sizes.hash, even=True))
        elif bond.order is Order.SINGLE:
            dashed, bold = bond.look is Look.DASHED, bond.look is Look.BOLD
            scene.lines.append(Line(p, q, bid, dashed=dashed, bold=bold))
        elif bond.order is Order.TRIPLE:
            scene.lines.append(Line(p, q, bid))
            for side in (1, -1):
                scene.lines.append(Line(*beside(side * sizes.triple), bid))
        elif bond.order is Order.DOUBLE and bond.stereo is Stereo.EITHER:
            # unknown E/Z: the two lines cross (CTfile bond stereo 3, as ChemDraw draws it)
            a1, b1 = beside(sizes.double / 2)
            a2, b2 = beside(-sizes.double / 2)
            scene.lines.extend((Line(a1, b2, bid), Line(a2, b1, bid)))
        else:
            side = _double_side(sketch, bid, rings)
            dashed = bond.order is Order.AROMATIC
            bold = bond.look is Look.BOLD and not dashed
            if side == 0:
                for s in (1, -1):
                    line = beside(s * sizes.double / 2)
                    scene.lines.append(Line(*line, bid, bold=bold and s > 0))
            else:
                scene.lines.append(Line(p, q, bid, bold=bold))
                inner = beside(side * sizes.double)
                trim_a = 0.0 if bond.begin in labeled else INNER_TRIM
                trim_b = 0.0 if bond.end in labeled else INNER_TRIM
                scene.lines.append(Line(*_shorten(*inner, trim_a, trim_b), bid, dashed=dashed))
    for aid, atom in sketch.atoms.items():
        if atom.attach and aid not in hidden:
            _attachment(sketch, aid, scene)
        if atom.mapping and aid not in hidden:
            spots = [sketch.atoms[n].pos for n in sketch.neighbors(aid)]
            spots += _label_spots(scene.labels.get(aid))
            scene.maps.append((aid, _beside(atom.pos, spots, MAP_OFFSET), str(atom.mapping)))
    for group in sketch.sgroups.values():
        strokes, tags = sgroups.drawn(sketch, group)
        scene.brackets.extend(strokes)
        scene.tags.extend(tags)
    for rid, arrow in sketch.arrows.items():
        scene.strokes.extend((rid, a, b) for a, b in arrow_strokes(arrow))
    for pid, plus in sketch.pluses.items():
        h = PLUS_HALF
        scene.strokes.append((pid, (plus.x - h, plus.y), (plus.x + h, plus.y)))
        scene.strokes.append((pid, (plus.x, plus.y - h), (plus.x, plus.y + h)))
    for nid, note in sketch.annotations.items():
        if isinstance(note, Text):
            scene.texts.append((nid, note))
        else:
            scene.outlines += [(nid, note.color, line) for line in note.outlines()]
    return scene


#: Reaction drawing sizes, in bond lengths (Ketcher ``rxnArrow`` / ``rxnPlus`` proportions).
HEAD_LENGTH = 0.3
HEAD_ANGLE = math.radians(25)
SHAFT_GAP = 0.09  # half the gap between the two shafts of equilibrium and retro arrows
PLUS_HALF = 0.25
MAP_OFFSET = 0.42


def arrow_strokes(arrow: Arrow) -> list[tuple[Point, Point]]:
    """The straight strokes that draw *arrow*.

    Plain: a shaft and an open head. Failed: the same, crossed at the middle. Equilibrium: two
    shafts, each with a half head (one each way). Retrosynthetic: an open double shaft with a
    wide open head.
    """
    (x0, y0), (x1, y1) = arrow.tail, arrow.head
    length = math.hypot(x1 - x0, y1 - y0)
    if length < 1e-6:
        return []
    ux, uy = (x1 - x0) / length, (y1 - y0) / length
    nx, ny = -uy, ux

    def at(t: float, side: float = 0.0) -> Point:
        return (x0 + ux * t + nx * side, y0 + uy * t + ny * side)

    def barb(tip: Point, back: Point, sign: float, scale: float = 1.0) -> tuple[Point, Point]:
        dx, dy = back[0] - tip[0], back[1] - tip[1]
        d = math.hypot(dx, dy) or 1.0
        c, s = math.cos(HEAD_ANGLE * sign), math.sin(HEAD_ANGLE * sign)
        rx, ry = (dx * c - dy * s) / d, (dx * s + dy * c) / d
        return tip, (tip[0] + rx * HEAD_LENGTH * scale, tip[1] + ry * HEAD_LENGTH * scale)

    tail, head = at(0.0), at(length)
    if arrow.kind is ArrowKind.EQUILIBRIUM:
        g = SHAFT_GAP
        top_tail, top_head = at(0.0, g), at(length, g)
        low_tail, low_head = at(0.0, -g), at(length, -g)
        return [
            (top_tail, top_head),
            barb(top_head, top_tail, -1.0),  # half head on the outer side
            (low_head, low_tail),
            barb(low_tail, low_head, -1.0),
        ]
    if arrow.kind is ArrowKind.RETROSYNTHETIC:
        g = SHAFT_GAP * 1.4
        stop = max(0.0, length - HEAD_LENGTH * 0.9)
        return [
            (at(0.0, g), at(stop, g)),
            (at(0.0, -g), at(stop, -g)),
            barb(head, tail, 1.0, 1.6),
            barb(head, tail, -1.0, 1.6),
        ]
    out = [(tail, head), barb(head, tail, 1.0), barb(head, tail, -1.0)]
    if arrow.kind is ArrowKind.FAILED:
        mid, k = length / 2, 0.16
        out += [(at(mid - k, -k), at(mid + k, k)), (at(mid - k, k), at(mid + k, -k))]
    return out


def _label_spots(label: Label | None) -> list[Point]:
    """Directions (as points round the atom) that a label's hydrogens or charge run into, so a
    map number is not drawn over them: level and just below, on the side the runs extend."""
    if label is None:
        return []
    x, y = label.pos
    out: list[Point] = []
    for side, present in ((1, label.center < len(label.runs) - 1), (-1, label.center > 0)):
        if present:
            out += [(x + side, y), (x + side * math.cos(0.4), y - math.sin(0.4))]
    return out


def _beside(here: Point, spots: list[Point], distance: float) -> Point:
    """A point *distance* from *here*, up and to the right unless bonds are there."""
    if not spots:
        return (here[0] + distance * 0.7, here[1] + distance * 0.7)
    taken = [math.atan2(p[1] - here[1], p[0] - here[0]) for p in spots]
    best, best_gap = math.pi / 4, -1.0
    for k in range(24):
        a = k * math.pi / 12
        gap = min(abs(math.remainder(a - t, 2 * math.pi)) for t in taken)
        if gap > best_gap + 1e-9:
            best, best_gap = a, gap
    return (here[0] + distance * math.cos(best), here[1] + distance * math.sin(best))


def _attachment(sketch: Sketch, aid: int, scene: Scene) -> None:
    """A wavy stub (and its number) for each attachment point of an R-group member."""
    here = sketch.atoms[aid].pos
    taken = [geometry.angle_of(here, sketch.atoms[n].pos) for n in sketch.neighbors(aid)]
    for number in (1, 2):
        if not sketch.atoms[aid].attach & number:
            continue
        angle = _free_direction(taken)
        taken.append(angle)
        start = geometry.along(here, angle, LABEL_GAP)
        end = geometry.along(here, angle, 0.7)
        scene.stubs.append(Wavy(_wave(start, end, waves=2), -aid))
        scene.tags.append((geometry.along(here, angle, 0.9), str(number)))


def _free_direction(taken: list[float]) -> float:
    if not taken:
        return 0.0
    if len(taken) == 1:
        return taken[0] + math.pi
    ordered = sorted(t % (2 * math.pi) for t in taken)
    gaps = [((ordered[(i + 1) % len(ordered)] - a) % (2 * math.pi) or 2 * math.pi, a)
            for i, a in enumerate(ordered)]  # fmt: skip
    width, start = max(gaps)
    return start + width / 2


def _trim(a: Point, b: Point, cut_a: bool, cut_b: bool) -> tuple[Point, Point]:
    length = math.dist(a, b)
    ca = LABEL_GAP if cut_a else 0.0
    cb = LABEL_GAP if cut_b else 0.0
    if ca + cb >= length * 0.9:
        return a, b
    return _shorten(a, b, ca, cb)


def _boxes(scene: Scene, measure, margin: float) -> dict[int, list[Rect]]:
    """Atom -> its label's letter boxes, *margin* wider all round."""
    return {
        aid: [(x0 - margin, y0 - margin, x1 + margin, y1 + margin)
              for x0, y0, x1, y1 in measure(label)]
        for aid, label in scene.labels.items()
    }  # fmt: skip


def _clear(a: Point, b: Point, at_a, at_b) -> tuple[Point, Point]:
    """The part of a-b outside the boxes at each end. Between two labels too close for that, a
    quarter of the bond is still drawn, in the middle of what the labels leave."""
    length = math.dist(a, b)
    start = max((_leaves(a, b, box) for box in at_a), default=0.0)
    stop = max((_leaves(b, a, box) for box in at_b), default=0.0)
    if start + stop > 0.75:
        start, stop = (0.75 * part / (start + stop) for part in (start, stop))
    return _shorten(a, b, start * length, stop * length)


def _leaves(a: Point, b: Point, box: Rect) -> float:
    """How far along a-b (0 to 1) the line leaves *box*; 0 when it never enters it."""
    enters, leaves = 0.0, 1.0
    for k in (0, 1):
        way = b[k] - a[k]
        if abs(way) < 1e-9:
            if not box[k] < a[k] < box[k + 2]:
                return 0.0
            continue
        near, far = sorted(((box[k] - a[k]) / way, (box[k + 2] - a[k]) / way))
        enters, leaves = max(enters, near), min(leaves, far)
    return leaves if leaves > enters else 0.0


def crosses(a: Point, b: Point, box: Rect) -> bool:
    """Whether the line a-b goes through *box*."""
    return _leaves(a, b, box) > 0


def _shorten(a: Point, b: Point, from_a: float, from_b: float) -> tuple[Point, Point]:
    length = math.dist(a, b)
    ux, uy = (b[0] - a[0]) / length, (b[1] - a[1]) / length
    return (a[0] + ux * from_a, a[1] + uy * from_a), (b[0] - ux * from_b, b[1] - uy * from_b)


def _offset(a: Point, b: Point, d: float) -> tuple[Point, Point]:
    """The segment a-b moved ``d`` to its left (positive) or right."""
    length = math.dist(a, b)
    nx, ny = -(b[1] - a[1]) / length, (b[0] - a[0]) / length
    return (a[0] + nx * d, a[1] + ny * d), (b[0] + nx * d, b[1] + ny * d)


def _double_side(sketch: Sketch, bid: int, rings: dict[int, Point]) -> int:
    """+1 to draw the second line on the left of begin→end, -1 on the right, 0 centered."""
    bond = sketch.bonds[bid]
    a, b = sketch.atoms[bond.begin].pos, sketch.atoms[bond.end].pos
    if bid in rings:
        return 1 if geometry.side_of(a, b, rings[bid]) > 0 else -1
    left = right = 0
    for end in (bond.begin, bond.end):
        for n in sketch.neighbors(end):
            if n in (bond.begin, bond.end):
                continue
            s = geometry.side_of(a, b, sketch.atoms[n].pos)
            if s > 1e-6:
                left += 1
            elif s < -1e-6:
                right += 1
    ends = (sketch.degree(bond.begin), sketch.degree(bond.end))
    if left == right or (1 in ends and left and right):
        return 0
    return 1 if left > right else -1


def _dative_head(tail: Point, head: Point, bid: int) -> Wedge:
    """The filled arrowhead of a dative bond, its tip at the acceptor."""
    length = math.dist(tail, head) or 1.0
    ux, uy = (head[0] - tail[0]) / length, (head[1] - tail[1]) / length
    reach, half = min(DATIVE_HEAD, length / 2), DATIVE_HEAD * 0.4
    x, y = head[0] - ux * reach, head[1] - uy * reach
    return Wedge(head, ((x - uy * half, y + ux * half), (x + uy * half, y - ux * half)), bid)


def _wedge(tip: Point, end: Point, bid: int, width: float) -> Wedge:
    base = _offset(tip, end, width / 2)[1], _offset(tip, end, -width / 2)[1]
    return Wedge(tip, base, bid)


def _hashes(
    tip: Point, end: Point, bid: int, width: float, step: float, even: bool = False
) -> list[Line]:
    """Hashes across a bond, exactly *step* apart (closer only where three would not fit).
    They widen from *tip* and the widest is at *end*; *even* ones are centered on the bond."""
    length = math.dist(tip, end)
    step = min(step, length / 3)
    if even:
        gaps = int(length / step + 1e-9)
        first = (length - gaps * step) / 2
    else:  # none so near the tip that it would be a dot
        gaps = int(length / step - 0.5)
        first = length - gaps * step
    lines = []
    for i in range(gaps + 1):
        t = (first + i * step) / length
        center = (tip[0] + (end[0] - tip[0]) * t, tip[1] + (end[1] - tip[1]) * t)
        half = width / 2 * (1 if even else t)
        a, b = _offset(tip, end, half), _offset(tip, end, -half)
        da = (a[0][0] - tip[0], a[0][1] - tip[1])
        db = (b[0][0] - tip[0], b[0][1] - tip[1])
        lines.append(
            Line(
                (center[0] + da[0], center[1] + da[1]),
                (center[0] + db[0], center[1] + db[1]),
                bid,
                hash=True,
            )
        )
    return lines


def _wave(a: Point, b: Point, waves: int = 4) -> tuple[Point, ...]:
    length = math.dist(a, b)
    ux, uy = (b[0] - a[0]) / length, (b[1] - a[1]) / length
    points = []
    steps = waves * 8
    for i in range(steps + 1):
        t = i / steps
        w = 0.06 * math.sin(t * waves * 2 * math.pi)
        points.append((a[0] + ux * length * t - uy * w, a[1] + uy * length * t + ux * w))
    return tuple(points)
