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

"""Where each element stands in the periodic table (IUPAC's 18 columns, with lanthanum to
ytterbium and actinium to nobelium in two rows below), and its name and weight from RDKit."""

from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem

NOBLE = (2, 10, 18, 36, 54, 86, 118)  # the element that ends each period
F_BLOCK = {57: 8, 89: 9}  # first of the fourteen -> the row they are drawn in, after a gap


@dataclass(frozen=True)
class Element:
    number: int
    symbol: str
    name: str
    weight: float  # the standard weight, or a mass number where no isotope is stable
    row: int  # from 0
    column: int  # from 0


def place(number: int) -> tuple[int, int]:
    """(row, column) of an element, both from 0."""
    for first, row in F_BLOCK.items():
        if first <= number < first + 14:
            return row, number - first + 3
    row = next(i for i, last in enumerate(NOBLE) if number <= last)
    from_left = number - (NOBLE[row - 1] if row else 0) - 1
    if from_left < 2 and number != 2:
        return row, from_left
    return row, 17 - (NOBLE[row] - number)


def elements() -> list[Element]:
    """All 118, by atomic number."""
    table = Chem.GetPeriodicTable()
    return [
        Element(z, table.GetElementSymbol(z), table.GetElementName(z), table.GetAtomicWeight(z),
                *place(z))
        for z in range(1, NOBLE[-1] + 1)
    ]  # fmt: skip
