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
"""What a drawing says beside the chemistry: text, such as a reaction's conditions, and the kinds
that ``mechanisms.py`` and ``shapes.py`` hold.

An annotation is an immutable value kept under an id in ``Sketch.annotations``, like an atom. It
never changes the molecule or the reaction: molfiles, RXN files and SMILES leave it out, while
ChemDraw files, pictures and the drawing kept beside a table cell have it.
"""

from __future__ import annotations

import re
from collections.abc import Callable, Iterable
from dataclasses import dataclass, replace

from chemsuite.chem.sketch.mechanisms import CurvedArrow, LonePair
from chemsuite.chem.sketch.outline import Box, Point
from chemsuite.chem.sketch.shapes import Shape

Run = tuple[str, str]  # text and its faces

#: The letters of a run's faces.
BOLD, ITALIC, SUB, SUPER = "b", "i", "d", "u"
FACES = frozenset(BOLD + ITALIC + SUB + SUPER)
LABEL = 10.0  # the text size of an atom label; other sizes are drawn in proportion to it
EM = LABEL / 14.4  # that size in bond lengths, as printed in the ACS style
SMALL = 0.72  # sub- and superscripts, as in atom labels
LINE = 1.15  # from one line to the next
SIZES = (8.0, 10.0, 12.0, 14.0, 18.0, 24.0)
SIZE_LIMITS = (2.0, 100.0)
LEFT, CENTER = "left", "center"

#: Advance widths of Helvetica (and Arial) in thousandths of the size, from Adobe's font metrics,
#: for the characters from space to tilde.
_WIDTHS = (
    278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278,
    *([556] * 10), 278, 278, 584, 584, 584, 556, 1015,
    667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722,
    667, 611, 722, 667, 944, 667, 667, 611, 278, 278, 278, 469, 556, 333,
    556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333,
    500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584,
)  # fmt: skip
_OTHER = 600


def _width(text: str) -> float:
    """About how wide *text* is, in ems."""
    codes = (ord(c) - 32 for c in text)
    return sum(_WIDTHS[i] if 0 <= i < len(_WIDTHS) else _OTHER for i in codes) / 1000


@dataclass(frozen=True)
class Text:
    """Words on the page. ``x`` is their left edge, or their middle when centered, and ``y``
    the middle of the block, so that they stay in place when drawn in another size."""

    x: float
    y: float
    runs: tuple[Run, ...]  # lines are parted by newlines in the text
    size: float = LABEL
    align: str = LEFT
    color: str = ""

    @property
    def plain(self) -> str:
        return "".join(text for text, _faces in self.runs)

    @property
    def lines(self) -> list[list[Run]]:
        out: list[list[Run]] = [[]]
        for text, faces in self.runs:
            first, *rest = text.split("\n")
            out[-1].append((first, faces))
            out += [[(more, faces)] for more in rest]
        return [[run for run in line if run[0]] for line in out]

    def box(self) -> Box:
        """The room it takes when printed, in bond lengths."""
        widths = [
            sum(_width(t) * (SMALL if {SUB, SUPER} & set(faces) else 1) for t, faces in line)
            for line in self.lines
        ]
        em = EM * self.size / LABEL
        wide, high = max(widths) * em, len(widths) * LINE * em
        left = self.x - wide / 2 if self.align == CENTER else self.x
        return left, self.y - high / 2, left + wide, self.y + high / 2

    def moved(self, dx: float, dy: float) -> Text:
        return replace(self, x=self.x + dx, y=self.y + dy)

    def mapped(self, place: Callable[[Point], Point]) -> Text:
        """Turned or mirrored with what is round it: it moves, and still reads upright."""
        x0, y0, x1, y1 = self.box()
        middle = ((x0 + x1) / 2, (y0 + y1) / 2)
        x, y = place(middle)
        return self.moved(x - middle[0], y - middle[1])

    def holds(self) -> bool:
        """Whether its values are ones that can be drawn."""
        low, high = SIZE_LIMITS
        return (
            bool(self.plain.strip())
            and all(set(faces) <= FACES for _text, faces in self.runs)
            and low <= self.size <= high
            and self.align in (LEFT, CENTER)
        )


Annotation = Text | CurvedArrow | LonePair | Shape
#: What a kind is called in a saved drawing.
KINDS: dict[str, type[Annotation]] = {
    "text": Text,
    "arrow": CurvedArrow,
    "pair": LonePair,
    "shape": Shape,
}


# -- runs -----------------------------------------------------------------------------------------


def joined(runs: Iterable[Run]) -> tuple[Run, ...]:
    """The same text with neighbors of one face joined, and no empty runs."""
    out: list[Run] = []
    for text, faces in runs:
        faces = "".join(sorted(set(faces)))
        if out and out[-1][1] == faces:
            out[-1] = (out[-1][0] + text, faces)
        elif text:
            out.append((text, faces))
    return tuple(out)


#: The digits of a formula: after an element, a bracket or another subscript, not a coefficient.
_COUNTS = re.compile(r"(?<=[A-Za-z)\]])\d+")


def as_formula(runs: Iterable[Run]) -> tuple[Run, ...]:
    """The counts in chemical formulas below the line: H2SO4, (NH4)2CO3; 2 H2O keeps its 2."""
    runs = tuple(runs)
    text = "".join(t for t, _faces in runs)
    below = {i for m in _COUNTS.finditer(text) for i in range(*m.span())}
    out, at = [], 0
    for words, faces in runs:
        for c in words:
            low = at in below and SUPER not in faces
            out.append((c, faces + SUB if low else faces))
            at += 1
    return joined(out)
