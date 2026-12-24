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

"""A table of compounds as it stands in the document: plain values that never change."""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from chemsuite.apps.extractor.pages.words import Box

#: what heads the column that names the compounds
NAMES = re.compile(
    r"((compounds?|cmpds?|cpds?)[a-h]?|compd|comp|cmp|examples?|ex|entry|id|no)\b", re.IGNORECASE
)
#: a compound's name: 12, 5e, 14a-c, VX-150, (S)-7, II.01, MU1066
LABEL = re.compile(
    r"(\(?[±+\-RSEZ,\d]{1,7}\)?-)?"
    r"(\d{1,4}[a-z]{0,2}'?|[A-Za-z]{1,12}[-\u2010-\u2013. ]{0,2}\d[\w.\-]{0,11})\*?"
)
_KIND = re.compile(
    r"(compounds?|compd|cmpd|cpd|examples?|ex)\.?(\s*(no|number)\.?)?(\s+(?=\S)|(?=\d))",
    re.IGNORECASE,
)

#: after a compound's name: its other name, or a footnote's letter
_ASIDE = re.compile(r"\s*\([A-Za-z][^()]{2,20}\)$|,\s*[a-z]$")

#: a drawing: its page and its number among those there, or the patent's drawing and WHOLE
Drawn = tuple[int, int]
WHOLE = -1


@dataclass(frozen=True)
class Cell:
    text: str = ""
    box: Box | None = None  # None: the document gives it no place, as a patent's text
    #: 1 for the document's own text; under 1 it was read from a picture
    sure: float = 1.0
    drawn: tuple[Drawn, ...] = ()


@dataclass(frozen=True)
class Row:
    label: str
    cells: tuple[Cell, ...]


@dataclass(frozen=True)
class Table:
    place: int  # its page, or its number among the patent's tables
    title: str
    columns: tuple[str, ...]
    rows: tuple[Row, ...]
    #: the drawings over it, such as the scaffold its R columns belong to
    over: tuple[Drawn, ...] = ()


def structures_at(drawn: tuple[Drawn, ...], at: Mapping[int, Sequence[int]]) -> list[int]:
    """The structures *drawn* are, given which of them stand on each place, in order."""
    found = []
    for place, number in drawn:
        there = at.get(place, [])
        if number == WHOLE:
            found += list(there) if len(there) == 1 else []
        elif number < len(there):
            found.append(there[number])
    return found


def label_in(text: str) -> str:
    """The compound's name that *text* is, or ""."""
    text = _KIND.sub("", " ".join(text.split()))
    text = _ASIDE.sub("", text).strip(" :.,*")
    text = re.sub(r"(?<=[-\u2010\u2011])\s+", "", text)
    return text if LABEL.fullmatch(text) else ""
