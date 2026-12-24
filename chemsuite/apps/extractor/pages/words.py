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

"""The text printed on a page, as runs: words with only ordinary spaces between them. A wide gap, as
between two columns of a table, starts another run."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

Box = tuple[int, int, int, int]  # top, left, bottom, right in pixels of the page as rendered

#: a gap wider than this share of the line's height is between columns
GAP = 0.55
#: a character lower than this share of its line, and above its middle, is a superscript
RAISED = 0.8
_SUPERSCRIPTS = str.maketrans("0123456789+-−–=()", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁻⁻⁼⁽⁾")


def raised(text: str) -> str:
    """*text* as superscripts, where there are such characters."""
    return text.translate(_SUPERSCRIPTS)


@dataclass(frozen=True)
class Run:
    text: str
    box: Box
    #: the letters or signs raised after it, which point to a footnote
    note: str = ""
    #: 1 for the document's own text; how sure the reader of a picture was of its worst letter
    sure: float = 1.0

    @property
    def middle(self) -> tuple[float, float]:
        """Down and across."""
        top, left, low, right = self.box
        return (top + low) / 2, (left + right) / 2


@dataclass(frozen=True)
class Letter:
    text: str
    #: the line's height at this letter, not the letter's own
    top: float
    left: float
    low: float
    right: float


class _Line:
    def __init__(self, first: Letter) -> None:
        self.letters = [first]
        self.top, self.low, self.right = first.top, first.low, first.right

    def takes(self, one: Letter) -> bool:
        high = self.low - self.top
        middle = (one.top + one.low) / 2
        level = self.top - 0.3 * high <= middle <= self.low + 0.3 * high
        return level and -high < one.left - self.right <= GAP * high

    def add(self, one: Letter) -> None:
        if one.low - one.top > self.low - self.top:  # the line began with something small
            self.top, self.low = one.top, one.low
        self.letters.append(one)
        self.right = max(self.right, one.right)

    def run(self) -> Run | None:
        high, middle = self.low - self.top, (self.top + self.low) / 2
        parts, ups = [], []
        before = None
        for one in self.letters:
            up = one.low - one.top < RAISED * high and (one.top + one.low) / 2 < middle
            gap = 0.0 if before is None else one.left - before.right
            parts.append((" " if gap > 0.12 * high else "") + one.text)
            ups.append(up)
            before = one
        end = len(parts)
        while end and ups[end - 1] and not parts[end - 1].strip().isdigit():
            end -= 1
        if end == len(parts):  # 0.0035 and a raised 4 is a reference, unlike 10 and a raised 6
            tail = len(parts)
            while tail and ups[tail - 1] and parts[tail - 1].strip().isdigit():
                tail -= 1
            before_it = "".join(parts[:tail])
            if before_it[-1:].isdigit() and not before_it.endswith("10"):
                end = tail
        note = "".join(parts[end:]).strip(" ,")
        if end == 0 or note[:1] in ("-", "−", "–", "+"):  # nothing before it, or a charge
            end, note = len(parts), ""
        text = "".join(raised(p) if up else p
                       for p, up in zip(parts[:end], ups, strict=False)).strip()  # fmt: skip
        if not text:
            return None
        box = (min(o.top for o in self.letters), self.letters[0].left,
               max(o.low for o in self.letters), self.right)  # fmt: skip
        top, left, low, right = (round(v) for v in box)
        return Run(text, (top, left, low, right), note)


def runs_of(letters: Iterable[Letter]) -> list[Run]:
    """The runs that *letters*, in the order they are written, make."""
    lines: list[_Line] = []
    for one in letters:
        if lines and lines[-1].takes(one):
            lines[-1].add(one)
        else:
            lines.append(_Line(one))
    return [run for line in lines if (run := line.run()) is not None]
