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
"""Curved arrows and lone pairs that belong to atoms: they follow them, and go with them.

An edit moves, merges and deletes atoms without thinking of what is attached. Before it is kept
or shown, :func:`settle` puts everything attached back in its place.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from dataclasses import replace
from typing import TYPE_CHECKING

from chemsuite.chem.sketch.annotations import Annotation
from chemsuite.chem.sketch.mechanisms import CurvedArrow, LonePair, free_side
from chemsuite.chem.sketch.model import Sketch

if TYPE_CHECKING:
    from chemsuite.chem.sketch.edits import Change

Point = tuple[float, float]


def spot(sketch: Sketch, ids: tuple[int, ...]) -> Point | None:
    """Where an atom is, or the middle of the bond between two; None when it is not there."""
    if not ids or not set(ids) <= set(sketch.atoms):
        return None
    if len(ids) == 2 and sketch.bond_between(*ids) is None:
        return None
    spots = [sketch.atoms[a].pos for a in ids]
    return sum(p[0] for p in spots) / len(ids), sum(p[1] for p in spots) / len(ids)


def _settled(sketch: Sketch, note: Annotation) -> Annotation | None:
    if isinstance(note, LonePair):
        atom = sketch.atoms.get(note.atom)
        return None if atom is None else replace(note, x=atom.x, y=atom.y)
    if not isinstance(note, CurvedArrow):
        return note
    start, end = (note.x0, note.y0), (note.x1, note.y1)
    if note.pair:
        pair = sketch.annotations.get(note.pair)
        if not isinstance(pair, LonePair):
            return None
        start = pair.center
    elif note.start:
        start = spot(sketch, note.start)
    if note.end:
        end = spot(sketch, note.end)
    if start is None or end is None:
        return None
    return replace(note, x0=start[0], y0=start[1], x1=end[0], y1=end[1])


def _pairs_first(sketch: Sketch) -> list[int]:
    return sorted(sketch.annotations, key=lambda n: not isinstance(sketch.annotations[n], LonePair))


def settle(change: Change) -> None:
    """Move what is attached to where its atoms are now, and drop what has lost them."""
    for nid in _pairs_first(change.sketch):
        change.set_annotation(nid, _settled(change.sketch, change.sketch.annotations[nid]))


def together(sketch: Sketch) -> bool:
    """Whether everything attached has what it is attached to."""
    return all(_settled(sketch, note) is not None for note in sketch.annotations.values())


def _rests_on(sketch: Sketch, note: Annotation) -> set[int] | None:
    """The atoms that carry *note* whole, or None when part of it is free."""
    if isinstance(note, LonePair):
        return {note.atom}
    if not isinstance(note, CurvedArrow):
        return None
    pair = sketch.annotations.get(note.pair) if note.pair else None
    start = {pair.atom} if isinstance(pair, LonePair) else set(note.start)
    return start | set(note.end) if start and note.end else None


def carried(sketch: Sketch, atoms: Iterable[int]) -> set[int]:
    """What is attached to nothing but *atoms*: it is copied and turned with them."""
    held = set(atoms)
    found = ((nid, _rests_on(sketch, note)) for nid, note in sketch.annotations.items())
    return {nid for nid, on in found if on is not None and on <= held}


def loosen(sketch: Sketch) -> None:
    """In a copy of part of a drawing: free the arrow ends whose atoms were left behind, and
    drop such lone pairs."""
    for nid in _pairs_first(sketch):
        note = sketch.annotations[nid]
        if isinstance(note, LonePair) and note.atom not in sketch.atoms:
            del sketch.annotations[nid]
        elif isinstance(note, CurvedArrow):
            sketch.annotations[nid] = replace(
                note,
                start=note.start if spot(sketch, note.start) else (),
                end=note.end if spot(sketch, note.end) else (),
                pair=note.pair if note.pair in sketch.annotations else 0,
            )


def renumbered(note: Annotation, ids: Mapping[int, int]) -> Annotation:
    """*note* attached to the atoms and lone pairs that *ids* gives for its own."""
    if isinstance(note, LonePair):
        return replace(note, atom=ids.get(note.atom, note.atom))
    if isinstance(note, CurvedArrow):
        start, end = (tuple(ids.get(a, a) for a in old) for old in (note.start, note.end))
        return replace(note, start=start, end=end, pair=ids.get(note.pair, note.pair))
    return note


def copy_into(change: Change, notes: Mapping[int, Annotation], ids: Mapping[int, int]) -> None:
    """Add *notes* of another drawing, whose atoms have the numbers in *ids* here."""
    new = dict(ids)
    for nid in sorted(notes, key=lambda n: not isinstance(notes[n], LonePair)):
        new[nid] = change.add_annotation(renumbered(notes[nid], new))


def rename(change: Change, source: int, target: int) -> None:
    """*target* takes the place of *source*, which is about to go."""
    for nid, note in list(change.sketch.annotations.items()):
        change.set_annotation(nid, renumbered(note, {source: target}))


def dragged(sketch: Sketch, note: Annotation, dx: float, dy: float) -> Annotation:
    """*note* moved by hand, after any atoms that move with it. A lone pair goes round its atom,
    and an arrow held at both ends bends."""
    if isinstance(note, LonePair):
        x, y = note.center
        atom = sketch.atoms.get(note.atom)
        here = note if atom is None else replace(note, x=atom.x, y=atom.y)
        return here.aimed((x + dx, y + dy))
    if not isinstance(note, CurvedArrow):
        return note.moved(dx, dy)
    now = _settled(sketch, note)
    if not isinstance(now, CurvedArrow):
        return note
    if (note.start or note.pair) and note.end:
        x, y = note.handles()[1]
        return note.bent((x + dx, y + dy)) if now == note else now
    if note.start or note.pair:
        return replace(now, x1=note.x1 + dx, y1=note.y1 + dy)
    if note.end:
        return replace(now, x0=note.x0 + dx, y0=note.y0 + dy)
    return note.moved(dx, dy)


# -- lone pairs -----------------------------------------------------------------------------------


def _taken(sketch: Sketch, aid: int, hydrogens: int) -> list[float]:
    """The directions in which an atom has bonds, and the side its hydrogens are written on."""
    here = sketch.atoms[aid]
    out = [
        math.atan2(sketch.atoms[n].y - here.y, sketch.atoms[n].x - here.x)
        for n in sketch.neighbors(aid)
    ]
    if hydrogens:
        left = bool(out) and all(math.cos(a) * 1.0 > 0.1 for a in out)  # as render.label_runs
        out.append(math.pi if left else 0.0)
    return out


def add_pair(change: Change, aid: int, hydrogens: int = 0) -> int:
    """A lone pair where the atom has most room."""
    sketch = change.sketch
    atom, taken = sketch.atoms[aid], _taken(sketch, aid, hydrogens)
    taken += [
        n.angle for n in sketch.annotations.values() if isinstance(n, LonePair) and n.atom == aid
    ]
    return change.add_annotation(LonePair(atom.x, atom.y, aid, free_side(taken)))


def make_room(change: Change, hydrogens: Mapping[int, int]) -> None:
    """After a new layout: turn the lone pairs that now lie on a bond or a label."""
    sketch, placed = change.sketch, {}
    for nid, note in list(sketch.annotations.items()):
        if not isinstance(note, LonePair) or note.atom not in sketch.atoms:
            continue
        taken = _taken(sketch, note.atom, hydrogens.get(note.atom, 0))
        beside = [*taken, *placed.get(note.atom, [])]
        if any(abs(math.remainder(note.angle - a, 2 * math.pi)) < math.radians(35) for a in beside):
            change.set_annotation(nid, replace(note, angle=free_side(beside)))
        placed.setdefault(note.atom, []).append(sketch.annotations[nid].angle)
