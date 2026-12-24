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

"""The compounds a figure gives by their parts: one scaffold, drawn once, and the fragment that
each numbered compound has, drawn under it. Their data is in an ordinary table of the same page.

Such a figure is read as a table of one column, so that the compounds are put together by the rules
a table's are and nothing of the joining is written twice. Nothing here is kept with the document:
it is worked out afresh from the findings, as a joined compound is.

Where the pairing is not certain the page is left alone, since the wrong scaffold does not fail —
it builds a whole wrong molecule. So a figure is read only where one drawing can be the scaffold
and no other: more than one open drawing with no number of its own, or a scaffold with more than
one open position, is let be.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.tables.table import (
    Cell,
    Drawn,
    Row,
    Table,
    label_in,
    structures_at,
)

#: the fewest fragments a figure must give: one alone is as likely to be something else
FEWEST = 2


def tables_from(findings: Findings, at: Mapping[int, Sequence[int]]) -> list[Table]:
    """A table for each figure that gives its compounds by a scaffold and their fragments. *at* is
    the structures standing on each place, in their order there."""
    taken = _taken(findings, at)
    found = []
    for place, there in sorted(at.items()):
        table = _figure(place, [i for i in there if i not in taken], findings.structures, there)
        if table is not None:
            found.append(table)
    return found


def _taken(findings: Findings, at: Mapping[int, Sequence[int]]) -> set[int]:
    """The structures a table of the document already has for itself."""
    drawn: list[Drawn] = []
    for table in findings.tables:
        drawn += table.over
        drawn += [one for row in table.rows for cell in row.cells for one in cell.drawn]
    return set(structures_at(tuple(drawn), at))


def _figure(
    place: int, here: list[int], structures: Sequence[Structure], there: Sequence[int]
) -> Table | None:
    """The table a page's loose drawings make, or None where nothing certain can be read."""
    ends = {i: _ends(structures[i]) for i in here}
    scaffolds = [i for i in here if ends[i] and not structures[i].name]
    if len(scaffolds) != 1 or ends[scaffolds[0]] != 1:
        return None
    scaffold = scaffolds[0]
    parts = [i for i in here if ends[i] == 1 and label_in(structures[i].name)]
    if len(parts) < FEWEST:
        return None
    if any(structures[i].box[0] < structures[scaffold].box[2] for i in parts):
        return None  # the scaffold does not stand over them all
    rows = tuple(
        Row(label_in(structures[i].name), (Cell(drawn=((place, there.index(i)),)),)) for i in parts
    )
    return Table(place, "", ("",), rows, ((place, there.index(scaffold)),))


def _ends(one: Structure) -> int:
    """How many open positions its reading has. They are counted in the SMILES, where every one of
    them is a ``*`` and nothing else is: a position read from an R label is not an atom of its own,
    so counting the reading's labels would miss it."""
    return 0 if one.reading is None else one.reading.smiles.count("*")
