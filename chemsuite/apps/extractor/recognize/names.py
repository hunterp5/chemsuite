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

"""The number or name printed by a drawing: under it in an article, over it in a patent."""

from __future__ import annotations

import re
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from itertools import product
from xml.etree.ElementTree import Element

from chemsuite.apps.extractor.pages.words import Box, Run
from chemsuite.apps.extractor.tables.filed_tables import said
from chemsuite.apps.extractor.tables.table import label_in

#: how far under a drawing (pixels at 300 dpi) its name may be
FAR = 170
HEADING, DRAWING, TEXT = "heading", "drawing", "text"
_KIND = r"(?:(?i:compound|cmpd\.?|cpd\.?)\s*)?"
_NUMBER = r"(?:\([±+\-RSrac,\d]{1,7}\)-)?\d{1,4}(?:[a-z]{1,2}(?:-\d{1,2})?)?'?"
#: a code, unlike the reagents of a scheme: LY379268, BMS-986205
_CODE = r"[A-Z]{2,}(?:[-\u2010-\u2013]\d{2,}| ?\d{3,})|Int-\d{1,3}[a-z]?"
_UNDER = re.compile(rf"{_KIND}({_NUMBER}|{_CODE})(?=$|\s*[,:(])")
_COMPOUND = re.compile(
    r"\b(?:compound|cmpd|cpd)\.?\s+(?:no\.?\s*)?(\(?[\w.+\-]*\d[\w.\-]*)", re.IGNORECASE
)
_EXAMPLE = re.compile(
    r"\s*(?:preparation of\s+)?(intermediate|example)\s+"
    r"((?:[A-Z]+[.\-]?)?\d+(?:\.\d+)?[a-z]{0,2})\b",
    re.IGNORECASE,
)
_MADE = re.compile(r"\b(?:preparation|synthesis) of\s+(\S*\d\S*)$", re.IGNORECASE)


def beneath(drawings: Sequence[Box], runs: Sequence[Run]) -> list[str]:
    """What is printed under each of *drawings*, or beside the molecule within its box; "" for
    nothing. No name is given twice: a name belongs to the drawing it is nearest to."""
    named = [(run, found[1]) for run in runs if (found := _UNDER.match(run.text))]
    near = []
    for (i, box), (j, (run, _)) in product(enumerate(drawings), enumerate(named)):
        gap = run.box[0] - box[2]
        aside = abs(run.middle[1] - (box[1] + box[3]) / 2)
        if aside > (box[3] - box[1]) / 2:
            continue
        if box[0] <= run.middle[0] <= box[2]:  # it stands in a corner the molecule leaves free
            near.append((0.0, i, j))
        elif -15 <= gap <= FAR:
            near.append((gap + 0.5 * aside, i, j))
    names, used = [""] * len(drawings), set()
    for _, i, j in sorted(near):
        if not names[i] and j not in used:
            names[i] = named[j][1]
            used.add(j)
    return names


def in_scheme(printed: str, heading: str) -> str:
    """What a name printed in a patent's scheme is worth. Schemes often number their molecules from
    1 again, so a bare number counts only when the heading over the scheme has it too."""
    return "" if printed.isdigit() and printed != heading else printed


@dataclass(frozen=True)
class Heading:
    name: str
    #: whether the drawing is the first after it; more drawings go on with the same scheme
    first: bool


def headed(text: Element, placed: Mapping[str, int]) -> dict[int, Heading]:
    """The names in a patent's headings, by the index of each drawing that comes right after."""
    names: dict[int, Heading] = {}
    heads: list[str] = []
    name = ""
    for kind, what in _in_order(text):
        if kind == HEADING:
            heads.append(what)
            continue
        first = bool(heads)
        if first or kind == TEXT:
            name = _name_in(heads) if kind == DRAWING else ""
        if name and what in placed:
            names.setdefault(placed[what], Heading(name, first))
        heads = []
    return names


def _in_order(part: Element) -> Iterator[tuple[str, str]]:
    """The headings, the drawings (their ids) and the other text as they follow each other."""
    if part.tag == "heading":
        yield HEADING, said(part)
        return
    if part.tag == "chemistry":
        yield DRAWING, part.get("id", "")
        return
    if (part.text or "").strip() or part.tag == "table":
        yield TEXT, ""
    if part.tag == "table":
        return
    for inner in part:
        yield from _in_order(inner)
        if (inner.tail or "").strip():
            yield TEXT, ""


def _name_in(heads: list[str]) -> str:
    """A compound's own number before that of the example it is made in."""
    for pattern, head in product((_COMPOUND, _MADE), reversed(heads)):
        if found := pattern.findall(head):
            if len(set(found)) == 1 and (name := label_in(found[0].strip("().,;:"))):
                return name
            return ""  # several: which one is drawn is not said
    for head in reversed(heads):
        if found := _EXAMPLE.match(head):
            name = found[2].strip(".-")
            return f"Intermediate {name}" if found[1][:1] in "Ii" else label_in(name)
    return ""
