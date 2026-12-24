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

"""Which compound each structure is, as the document has it, and what its tables say of a compound.

A structure is the compound of the table row it stands in, or else the one whose number is printed
by it. What stands under an R, or has an attachment point, is a part of the row's compound.
"""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass

from chemsuite.apps.extractor.pages.words import Box
from chemsuite.apps.extractor.recognize.found import Findings
from chemsuite.apps.extractor.tables.table import NAMES, Drawn, Row, Table, structures_at

from .figures import tables_from

#: a table's place, its number among the tables there, the row and the column
CellKey = tuple[int, int, int, int]
_PART = re.compile(r"(R|X|Y|Z|W|V|Q|L|A|B|Ar|HetAr)[\d⁰¹²³⁴⁵⁶⁷⁸⁹a-z'′]{0,3}$")
_WHOLE_ONE = re.compile(r"structures?\b|compounds?\b", re.IGNORECASE)


@dataclass(frozen=True)
class Value:
    """What a table says of a compound under one of its heads."""

    head: str
    text: str
    sure: float
    key: CellKey
    title: str
    #: where it is printed; None in a patent's text
    box: Box | None

    @property
    def place(self) -> int:
        return self.key[0]


def same(label: str) -> str:
    """What two ways of writing one compound's name have in common."""
    return re.sub(r"[\s\u2010-\u2013\-]", "", label).casefold()


class Links:
    def __init__(self, findings: Findings) -> None:
        self._structures = findings.structures
        self._at: dict[int, list[int]] = defaultdict(list)
        for i, one in enumerate(findings.structures):
            self._at[one.place].append(i)
        self._names = [one.name for one in findings.structures]
        self._parts: dict[int, str] = {}
        self._rows: dict[str, list[tuple[Table, int, int]]] = defaultdict(list)
        self.labels: list[str] = []  # those in the tables, in their order
        #: the document's tables, and after them the figures that give compounds by their parts.
        #: The figures come last so that every table keeps the number its cells' keys were made
        #: with. They belong to no document and are worked out again whenever the findings change.
        self.tables: tuple[Table, ...] = (*findings.tables, *tables_from(findings, self._at))
        #: how many of ``tables`` the document itself has
        self.own = len(findings.tables)
        count: dict[int, int] = defaultdict(int)
        for which, table in enumerate(self.tables):
            number = count[table.place]
            count[table.place] += 1
            for i in self.found(table.over):
                self._parts[i] = "Scaffold"
                self._names[i] = ""
            for at, row in enumerate(table.rows):
                if same(row.label) not in self._rows:
                    self.labels.append(row.label)
                self._rows[same(row.label)].append((table, number, at))
                self._link(table, row, which >= self.own)

    def name(self, at: int) -> str:
        """The compound that the structure at *at* seems to be, or ""."""
        return self._names[at]

    def part(self, at: int) -> str:
        """What it is instead, such as "R³ of 14", or ""."""
        return self._parts.get(at, "")

    def values(self, label: str) -> list[Value]:
        """Everything the tables say of the compound *label*."""
        found = []
        for table, number, at in self._rows.get(same(label), ()) if label else ():
            for column, (head, cell) in enumerate(
                zip(table.columns, table.rows[at].cells, strict=True)
            ):
                if cell.text and not _names_the_row(head, cell.text, table.rows[at].label):
                    key = (table.place, number, at, column)
                    found.append(Value(head, cell.text, cell.sure, key, table.title, cell.box))
        return found

    def found(self, drawn: tuple[Drawn, ...]) -> list[int]:
        """The structures these are."""
        return structures_at(drawn, self._at)

    def _link(self, table: Table, row: Row, figure: bool = False) -> None:
        """What each drawing of *row* is. In a figure read as a table the drawing is the row's
        fragment and nothing else, however it was read."""
        whole, likely = [], []
        headed = False  # a column is for the compounds' structures: the others hold something else
        for head, cell in zip(table.columns, row.cells, strict=True):
            for i in self.found(cell.drawn):
                self._names[i] = ""
                headed |= bool(_WHOLE_ONE.match(head))
                if figure or self._structures[i].marks or _PART.match(head):
                    self._parts[i] = f"{head or 'Part'} of {row.label}"
                else:
                    whole.append(i)
                    likely += [i] if _WHOLE_ONE.match(head) else []
        meant = likely if headed else whole
        if len(meant) == 1:
            self._names[meant[0]] = row.label


def _names_the_row(head: str, text: str, label: str) -> bool:
    return bool(NAMES.match(head)) or same(text) == same(label)
