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


"""The compounds put together from scaffolds and tables, as the document stands: what each is, what
to look at, and whether it is accepted.

A joined compound is no drawing of its own: it follows its scaffold, its parts and the table's text.
So a review of one holds only while it is still the structure that was looked at, and it is accepted
only while everything drawn in it is.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass

from chemsuite.apps.extractor.compounds.join import Drawing, Joined, Joiner
from chemsuite.apps.extractor.compounds.links import Links
from chemsuite.apps.extractor.recognize.ink import FAR, off_the_ink
from chemsuite.apps.extractor.recognize.redraw import named_sketch, shape_of
from chemsuite.chem.sketch.model import Sketch

from .review import UNTOUCHED, Contents, Review, State, key_of

#: under this a cell read from a picture is to be compared with it
SURE = 0.7


@dataclass(frozen=True)
class Compound:
    joined: Joined
    state: State
    #: the drawings in it that are not accepted yet
    waiting: tuple[int, ...]
    #: what to look at
    notes: tuple[str, ...]


class Assembly:
    """The joined compounds of one set of findings."""

    def __init__(self, contents: Contents, links: Links) -> None:
        self._findings = contents.findings
        self._joiner = Joiner(links)
        self._drawn: dict[int, tuple[object, Drawing]] = {}
        self._read: dict[int, Drawing] = {}
        self._off: dict[int, bool] = {}

    def compounds(self, contents: Contents) -> list[Compound]:
        """*contents* are the same findings, reviewed further."""

        def review(at: int) -> Review:
            return contents.reviews.get(key_of(self._findings.structures[at]), UNTOUCHED)

        def drawing(at: int) -> Drawing | None:
            one = review(at)
            return None if one.state is State.REJECTED else self._drawing(at, one)

        found = self._joiner.joined(drawing, contents.texts)
        twins = _twins(found)
        made = []
        for one in found:
            waiting = tuple(at for at in one.structures if review(at).state is not State.ACCEPTED)
            settled = contents.settled.get(one.key)
            state = State.UNREVIEWED
            if settled is not None and settled.smiles == one.smiles:
                state = settled.state
            if state is State.ACCEPTED and (waiting or not one.smiles):
                state = State.UNREVIEWED
            doubted = {at for at in waiting if review(at).drawing is None and self._is_off(at)}
            made.append(Compound(one, state, waiting, _notes(one, twins, contents, doubted)))
        return made

    def _is_off(self, at: int) -> bool:
        """Whether an open end of a drawn part was read with a bond the picture does not have."""
        if at not in self._off:
            self._off[at] = off_the_ink(self._findings.structures[at]) > FAR
        return self._off[at]

    def _drawing(self, at: int, review: Review) -> Drawing:
        """Its drawing, the same object as long as it is not changed."""
        if at in self._drawn and self._drawn[at][0] is review.drawing:
            return self._drawn[at][1]
        one = self._findings.structures[at]
        if at not in self._read:
            read = one.reading
            self._read[at] = (
                Drawing(Sketch()) if read is None else Drawing(*named_sketch(read, shape_of(one)))
            )
        made = self._read[at]
        if review.drawing is not None:
            atoms, before = review.drawing.atoms, made.sketch.atoms
            # an atom that was changed, or is of another drawing, is no longer what is printed
            names = {n: name for n, name in made.names.items()
                     if n in atoms and atoms[n] == before[n]}  # fmt: skip
            made = Drawing(review.drawing, names)
        self._drawn[at] = review.drawing, made
        return made


def low_confidence(head: str) -> str:
    return f"{head} was read with low confidence"


def _twins(found: Sequence[Joined]) -> dict[tuple, list[str]]:
    """The names each structure has within one table."""
    twins: dict[tuple, list[str]] = defaultdict(list)
    for one in found:
        if one.smiles and one.label not in (names := twins[one.key[:2], one.smiles]):
            names.append(one.label)
    return twins


def _notes(
    one: Joined, twins: dict[tuple, list[str]], contents: Contents, doubted: set[int]
) -> tuple[str, ...]:
    if one.problem:
        return (one.problem,)
    notes = []
    if one.figure:
        notes.append("Put together from the scaffold and the part drawn by its number")
    if one.taken:
        notes.append(f"The scaffold's {one.taken[0]} was taken for {one.taken[1]}")
    if one.isomer:
        notes.append(f"The table says {one.isomer}")
    if others := [name for name in twins[one.key[:2], one.smiles] if name != one.label]:
        notes.append(f"The same structure as {', '.join(others)}")
    notes += [low_confidence(part.head or "A part") for part in one.parts
              if part.drawn is None and part.cell.sure < SURE
              and part.key not in contents.texts]  # fmt: skip
    notes += [f"{part.head or 'A part'} may have a carbon too many at its open end"
              for part in one.parts if part.drawn in doubted]  # fmt: skip
    return tuple(notes)
