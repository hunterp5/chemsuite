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
"""Showing a region's color on a protein, and taking it away again without losing what was
there.

A region's color goes on its carbons only (:func:`painted_atoms`): its N, O and S keep their
own colors, so the chemistry still reads through it.

Showing a region remembers each atom's color by uid, in a dictionary the caller keeps (the
document's, so it is saved), and paints the region's color. Hiding it puts the remembered color
back only where the region's color still shows: a color the user gave an atom since is kept, and
a region inside another (the αC Glu in the αC helix) gives back the outer region's color. An
atom with nothing remembered (a document from before its paint was kept) takes its scheme's
color. Whether a region shows is read from the colors themselves (:func:`showing`), never
stored, so coloring by a scheme over it simply turns it off.

The colors live in the display's own per-atom colors, saved with the rest of its look as custom
colors; nothing here touches how a display is saved.
"""

from __future__ import annotations

from collections.abc import Iterable, MutableMapping

import numpy as np

from ..look import colours
from ..look.display import Display
from .session import WorkbenchSession

#: how near an atom's color must be to a region's to count as showing it (in 0–1 units)
NEAR = 0.6 / 255


def region_atoms(shown: Display, residues: np.ndarray) -> np.ndarray:
    """The atoms of *residues* that are drawn (the alternate locations chosen)."""
    return np.flatnonzero(np.isin(shown.structure.residue_of, residues) & shown.active)


#: the element a region colors (carbon); the others keep what they wear
CARBON = 6


def painted_atoms(shown: Display, residues: np.ndarray) -> np.ndarray:
    """The drawn carbons of *residues*: what a region's color goes on."""
    atoms = region_atoms(shown, residues)
    return atoms[shown.structure.element[atoms] == CARBON]


def _unit(rgb: tuple[int, int, int]) -> np.ndarray:
    return np.asarray(rgb, np.float32) / 255.0


def _packed(rows: np.ndarray) -> list[int]:
    b = np.clip(np.round(rows * 255), 0, 255).astype(np.int64)
    return (b[:, 0] << 16 | b[:, 1] << 8 | b[:, 2]).tolist()


def _unpacked(value: int) -> np.ndarray:
    return np.array([(value >> 16) & 255, (value >> 8) & 255, value & 255], np.float32) / 255.0


def _wearing(shown: Display, atoms: np.ndarray, rgb: tuple[int, int, int]) -> np.ndarray:
    return np.all(np.abs(shown.colours[atoms, :3] - _unit(rgb)) <= NEAR, axis=1)


def showing(shown: Display, residues: np.ndarray, rgb: tuple[int, int, int]) -> bool:
    """Whether every drawn carbon of *residues* wears *rgb* (False when none is drawn)."""
    atoms = painted_atoms(shown, residues)
    return bool(len(atoms)) and bool(_wearing(shown, atoms, rgb).all())


def show(
    session: WorkbenchSession,
    protein: str,
    residues: np.ndarray,
    rgb: tuple[int, int, int],
    covered: MutableMapping[int, int],
) -> int:
    """Paint the carbons of *residues* of *protein* in *rgb*, remembering in *covered*
    (uid -> 0xRRGGBB) what each atom wore; an atom already remembered keeps its first color.
    Returns the atoms painted."""
    shown = session.display(protein)
    if shown is None:
        return 0
    atoms = painted_atoms(shown, residues)
    if not len(atoms):
        return 0
    uids = shown.structure.uid[atoms].tolist()
    for uid, was in zip(uids, _packed(shown.colours[atoms, :3]), strict=True):
        covered.setdefault(int(uid), was)
    session.paint(protein, atoms, np.tile(_unit(rgb), (len(atoms), 1)))
    return len(atoms)


def hide(
    session: WorkbenchSession,
    protein: str,
    residues: np.ndarray,
    rgb: tuple[int, int, int],
    covered: MutableMapping[int, int],
    others: Iterable[MutableMapping[int, int]] = (),
) -> int:
    """Give back what *residues* wore before *rgb*, on the atoms still wearing it; *covered*
    is emptied. A region shown over this one (*others*: what the other regions remember)
    that remembers this one's color on an atom now remembers what this one covered there, so
    hiding it later gives back the right color. Returns the atoms given back."""
    mine = _packed(_unit(rgb)[None])[0]
    for other in others:
        if other is covered:
            continue
        for uid, was in other.items():
            if was == mine and uid in covered:
                other[uid] = covered[uid]
    shown = session.display(protein)
    if shown is None:
        covered.clear()
        return 0
    atoms = painted_atoms(shown, residues)
    atoms = atoms[_wearing(shown, atoms, rgb)]
    if len(atoms):
        scheme = colours.colour(shown.structure, shown.scheme)[atoms, :3]
        uids = shown.structure.uid[atoms].tolist()
        rows = np.array([_unpacked(covered[u]) if u in covered else scheme[k]
                         for k, u in enumerate(uids)], np.float32)  # fmt: skip
        session.paint(protein, atoms, rows)
    covered.clear()
    return len(atoms)
