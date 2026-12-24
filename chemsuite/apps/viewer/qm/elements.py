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

"""What the GFN methods are parameterized for, and refusing the rest by name.

GFN2-xTB, GFN1-xTB and GFN-FF are all parameterized to radon (Z 86); GFN0-xTB stops there too.
An element above that has no parameters at all, and xtb stops with a message of its own rather
than guessing. chemsuite says so before anything is started, naming the element, because
"the heaviest atom in this ligand has no parameters" is a sentence a chemist can act on and
``xtb`` exiting with code 1 is not.

Nothing here approximates a missing element: a molecule holding one is refused
(``docs/QM_PLAN.md``, gate 3).
"""

from __future__ import annotations

from collections.abc import Iterable

#: the heaviest element the GFN methods are parameterized for: radon
HEAVIEST_Z = 86


def covered(number: int) -> bool:
    """Whether atomic *number* has GFN parameters. Zero is RDKit's dummy atom, which has none."""
    return 1 <= number <= HEAVIEST_Z


def uncovered(numbers: Iterable[int]) -> list[int]:
    """The atomic numbers among *numbers* that no GFN method covers, each once, in order."""
    seen: dict[int, None] = {}
    for number in numbers:
        if not covered(number):
            seen.setdefault(number, None)
    return list(seen)


def symbol(number: int) -> str:
    """*number* as a chemist writes it (``Rn``), or ``element 118`` when RDKit has no symbol."""
    from rdkit import Chem

    if number == 0:
        return "a dummy atom"
    try:
        found = Chem.GetPeriodicTable().GetElementSymbol(number)
    except (RuntimeError, ValueError):
        return f"element {number}"
    return found or f"element {number}"
