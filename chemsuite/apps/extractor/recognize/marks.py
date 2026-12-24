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

"""Attachment points. A fragment's open end is drawn as a wavy, hatched or dashed line, which the
reader takes for carbon. A small network looks for those lines in the picture itself.

It learned from drawings made by ``scripts/review/ocsr_marks.py``; what it finds and misses is in
``docs/extractor/m0-review.md``, and which atom a line belongs to in ``m2-review.md``."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from PIL import Image
from scipy import ndimage

from .graph import SINGLE, smiles_from
from .models import Networks
from .pictures import inked
from .read import MARGIN, Reading
from .symbols import RGROUPS, printed

#: the length of a usual bond in the pictures the network learned from
BOND = 24.0
#: a mark is seen at a quarter of the picture's resolution
STRIDE = 4
SURE = 0.7
ROOM = 16
#: a mark belongs to an atom within this many bond lengths
NEAR = 0.9
#: loose carbons this close to a mark (bond lengths) are pieces of its line
CRUMBS = 2.0
#: a line that was read apart from the molecule is on the atom within this many bond lengths
ACROSS = 1.4
#: a bond with a mark this close to its middle (bond lengths) and this square (degrees) to the way
#: to the molecule is the mark's line; what is this close to the bond (bond lengths) is of it
MIDDLE, SQUARE, ASIDE = 0.25, 65, 0.2


class Marks:
    def __init__(self, networks: Networks) -> None:
        self._network = networks.session("marks")

    def find(self, picture: np.ndarray, reading: Reading) -> list[tuple[float, float]]:
        """Where the marks are, in the reading's own places (0 to 1 across and down)."""
        box = inked(picture)
        if box is None or not reading.labels:
            return []
        top, left, low, right = box
        size = np.array([right - left + 2 * MARGIN, low - top + 2 * MARGIN], float)
        ink, scale = _ink(picture, _usual_bond(reading, size))
        (said,) = self._network.run(None, {"ink": ink[None, None]})
        sure = 1 / (1 + np.exp(-said[0, 0]))
        parts, count = ndimage.label(sure >= SURE)
        spots = ndimage.center_of_mass(sure, parts, range(1, count + 1))
        corner = np.array([left - MARGIN, top - MARGIN])
        found = []
        for row, column in spots:
            seen = (np.array([column, row]) + 0.5) * STRIDE - ROOM
            x, y = (seen / scale - corner) / size
            found.append((float(x), float(y)))
        return found


def _usual_bond(reading: Reading, size: np.ndarray) -> float:
    """A bond's length in pixels."""
    places = np.array(reading.places) * size
    lengths = [float(np.hypot(*(places[a] - places[b]))) for a, b, _ in reading.bonds]
    return max(float(np.median(lengths)) if lengths else max(size) / 3, 4.0)


def _ink(picture: np.ndarray, bond: float) -> tuple[np.ndarray, np.ndarray]:
    """The picture as ink from 0 to 1 with usual bonds, room around it, and its scale (x, y)."""
    gray = picture.mean(axis=2).astype(np.float32)
    scale = BOND / bond
    wide, high = (max(8, round(side * scale)) for side in (gray.shape[1], gray.shape[0]))
    way = Image.Resampling.BOX if scale < 1 else Image.Resampling.BICUBIC
    small = np.asarray(Image.fromarray(gray).resize((wide, high), way), np.float32)
    ink = np.clip(1 - small / 255, 0, 1)
    dark = float(np.percentile(ink[ink > 0.1], 95)) if (ink > 0.1).any() else 1.0
    ink = np.clip(ink / max(dark, 0.2), 0, 1)
    room = [(ROOM, ROOM + (-side) % STRIDE) for side in ink.shape]
    return np.pad(ink, room), np.array([wide / gray.shape[1], high / gray.shape[0]])


def opened(reading: Reading, marks: list[tuple[float, float]], shape: float) -> Reading:
    """The reading with its marked ends as attachment points (``*``). *shape* is the picture's
    width over its height. A mark in the middle of a molecule changes nothing."""
    reading, marks = _without_lines(reading, marks, shape)
    if not marks:
        return reading
    size = np.array([shape, 1.0])
    places = np.array(reading.places) * size
    beside: dict[int, dict[int, int]] = {i: {} for i in range(len(places))}
    for first, second, kind in reading.bonds:
        beside[first][second] = beside[second][first] = kind
    lengths = [np.hypot(*(places[a] - places[b])) for a, b, _ in reading.bonds]
    usual = float(np.median(lengths)) if lengths else np.inf
    from_marks = [np.hypot(*(places - np.array(mark) * size).T) for mark in marks]
    near = np.any([far <= CRUMBS * usual for far in from_marks], axis=0)
    crumbs = _crumbs(near, reading.labels, beside)
    ends, gone = set(), set()
    added: list[tuple[tuple[float, float], int]] = []
    for mark, far in zip(marks, from_marks, strict=True):
        order = [atom for atom in np.argsort(far).tolist() if far[atom] <= ACROSS * usual]
        whole = [atom for atom in order if atom not in crumbs]
        close = [atom for atom in order if far[atom] <= NEAR * usual]
        # an end of the molecule before one of the line's own pieces
        found = _end([a for a in close if a not in crumbs], reading.labels, beside)
        if found is None and len(whole) < len(order) and whole:
            added.append((mark, whole[0]))
            continue
        found = found or _end(close, reading.labels, beside)
        if found is not None:
            ends.add(found[0])
            gone |= found[1]
    if ends or added:
        gone |= crumbs - ends
    return _with_ends(_without(reading, ends - gone, gone, shape), reading, added, gone, shape)


def _without_lines(
    reading: Reading, marks: list[tuple[float, float]], shape: float
) -> tuple[Reading, list[tuple[float, float]]]:
    """The reading with an open end for each mark whose line was read as a bond that lies along it
    and hangs on the molecule, and the marks that are left."""
    left = []
    for mark in marks:
        found = _line(reading, mark, shape)
        if found is None:
            left.append(mark)
            continue
        line, atom = found
        after = _without(reading, set(), line, shape)
        reading = _with_ends(after, reading, [(mark, atom)], line, shape)
    return reading, left


def _line(reading: Reading, mark: tuple[float, float], shape: float) -> tuple[set[int], int] | None:
    """The carbons that are the line of *mark*, and the one atom they hang on."""
    if not reading.bonds:
        return None
    size = np.array([shape, 1.0])
    places = (np.array(reading.places) - mark) * size  # seen from the mark
    far = np.hypot(*places.T)
    usual = float(np.median([np.hypot(*(places[a] - places[b])) for a, b, _ in reading.bonds]))
    for a, b, _ in reading.bonds:
        if np.hypot(*(places[a] + places[b])) / 2 > MIDDLE * usual:
            continue
        along = places[b] - places[a]
        share = np.clip((places - places[a]) @ along / max(float(along @ along), 1e-9), 0, 1)
        aside = np.hypot(*(places - places[a] - share[:, None] * along).T)
        line = set(np.flatnonzero(aside <= ASIDE * usual).tolist())
        on = {n for one, other, _ in reading.bonds
              for m, n in ((one, other), (other, one)) if m in line and n not in line}  # fmt: skip
        if len(on) != 1 or any(reading.labels[i] != "C" for i in line):
            continue
        (atom,) = on
        across = abs(float(along @ places[atom])) / max(float(np.hypot(*along) * far[atom]), 1e-9)
        if far[atom] <= ACROSS * usual and across <= np.cos(np.radians(SQUARE)):
            return line, atom
    return None


def _end(atoms: list[int], labels: tuple[str, ...], beside: dict) -> tuple[int, set[int]] | None:
    """The first of *atoms* that may be the open end, with what is beyond it."""
    for atom in atoms:
        tips = _tips(atom, labels, beside)
        if tips is not None:
            return atom, tips
    return None


def _with_ends(
    reading: Reading, before: Reading, added: list[tuple[tuple[float, float], int]],
    gone: set[int], shape: float,
) -> Reading:  # fmt: skip
    """The reading with an open end more at each mark in *added*, on the atom that had that number
    *before* those *gone* were taken out."""
    kept = [i for i in range(len(before.labels)) if i not in gone]
    added = [(mark, kept.index(atom)) for mark, atom in added if atom not in gone]
    if not added:
        return reading
    count = len(reading.labels)
    labels = (*reading.labels, *["*"] * len(added))
    places = (*reading.places, *(mark for mark, _ in added))
    bonds = (*reading.bonds, *((atom, count + i, SINGLE) for i, (_, atom) in enumerate(added)))
    return replace(reading, labels=labels, places=places, bonds=bonds,
                   smiles=smiles_from(labels, places, bonds, shape))  # fmt: skip


def _crumbs(near: np.ndarray, labels: tuple[str, ...], beside: dict) -> set[int]:
    """The atoms of molecules that are only carbons beside a mark: its line, read as a chain."""
    crumbs: set[int] = set()
    left = set(beside)
    while left:
        part, todo = set(), [left.pop()]
        while todo:
            atom = todo.pop()
            part.add(atom)
            todo += [n for n in beside[atom] if n in left]
            left -= set(beside[atom])
        if len(part) < len(labels) and all(labels[a] == "C" and near[a] for a in part):
            crumbs |= part
    return crumbs


def without_specks(reading: Reading, shape: float) -> Reading:
    """The reading of a picture of one molecule without the loose atoms that punctuation beside it
    was read as. A halogen stays: it is the salt's."""
    joined = {atom for a, b, _ in reading.bonds for atom in (a, b)}
    loose = {i for i, label in enumerate(reading.labels)
             if i not in joined and label not in ("Cl", "Br", "I", "F")}  # fmt: skip
    return _without(reading, set(), loose, shape) if joined else reading


def without_doubles(reading: Reading, shape: float) -> Reading:
    """The reading with an R-group that was written twice at one place as the one it is. Other
    atoms on one place are a misreading that this does not put right."""
    first: dict[tuple, int] = {}
    twins = {}
    for i, one in enumerate(zip(reading.labels, reading.places, strict=True)):
        if printed(one[0]) in RGROUPS and (at := first.setdefault(one, i)) != i:
            twins[i] = at
    if not twins:
        return reading
    joined: dict[frozenset[int], tuple[int, int, int]] = {}
    for a, b, kind in reading.bonds:
        a, b = twins.get(a, a), twins.get(b, b)
        if a != b:
            joined.setdefault(frozenset((a, b)), (a, b, kind))
    return _without(replace(reading, bonds=tuple(joined.values())), set(), set(twins), shape)


def _tips(atom: int, labels: tuple[str, ...], beside: dict) -> set[int] | None:
    """For an atom that may be the open end: the ends of the mark read as carbons beyond it. None
    for an atom that is not at an end."""
    if labels[atom] != "C":
        return None
    loose = {n for n in beside[atom] if labels[n] == "C" and len(beside[n]) == 1}
    kept = set(beside[atom]) - loose
    if len(beside[atom]) == 1:
        loose, kept = set(), set(beside[atom])
    if len(kept) != 1:
        return None
    return loose


def _without(reading: Reading, ends: set[int], gone: set[int], shape: float) -> Reading:
    """The reading with *ends* as open ends and without the atoms *gone*."""
    if not ends and not gone:
        return reading
    kept = [i for i in range(len(reading.labels)) if i not in gone]
    new = {old: i for i, old in enumerate(kept)}
    labels = ["*" if i in ends else reading.labels[i] for i in kept]
    places = [reading.places[i] for i in kept]
    bonds = [(new[a], new[b], SINGLE if ends & {a, b} else kind)
             for a, b, kind in reading.bonds if a in new and b in new]  # fmt: skip
    smiles = smiles_from(labels, places, bonds, shape)
    return replace(reading, labels=tuple(labels), places=tuple(places), bonds=tuple(bonds),
                   smiles=smiles)  # fmt: skip
