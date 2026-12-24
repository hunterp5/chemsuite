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

"""The molecules of a patent's drawing, from the ChemDraw file the applicant's drawing was kept in.

The file says what each molecule is and where. It is laid over the picture, so that each molecule
is cut out and read on its own: the file can be wrong without a sign of it, and the reading is the
check. (The USPTO's MOL files are not used: they drop labels the ChemDraw file still has.)
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, replace

import numpy as np
from scipy import fft, ndimage

from chemsuite.chem.sketch import chemdraw, convert, edits
from chemsuite.chem.sketch.model import Atom, Sketch, Stereo

from .cutout import INK, Cutout
from .pictures import gray, inked

log = logging.getLogger(__name__)

#: a bond's length in the pictures, in pixels: 60 as ChemDraw's ACS style prints at 300 dpi
BONDS = (25.0, 90.0)
#: it is tried from the longest the picture has room for down to this share of that, in steps that
#: move the far end of the drawing by a few pixels
SHORTEST = 0.72
STEP = 6
#: the picture is searched at this fraction of its size
REDUCED = 4
#: the file fits its picture when this much of its bonds lies on ink
FITS = 0.85
#: ink this close to a molecule's bonds and atoms belongs to it, in bond lengths
NEAR = 0.42
#: and letters this close to each other are one label
LETTERS = 0.12
#: points looked at on each bond
STEPS = np.linspace(0.3, 0.7, 5)


@dataclass(frozen=True, eq=False)
class Filed:
    smiles: str  # "" when RDKit cannot make sense of it
    cutout: Cutout


def molecules(picture: np.ndarray, data: bytes) -> list[Filed]:
    """Every molecule of the ChemDraw file *data*, cut out of *picture*, in reading order. None
    when the file cannot be read or does not fit the picture."""
    try:
        sketch = chemdraw.read(data).sketch
    except ValueError as error:
        log.info("ChemDraw file not read: %s", error)
        return []
    parts = _parts(sketch)
    if not parts:
        return []
    ink = gray(picture) <= INK
    points = [_points(sketch, part) for part in parts]
    bond, corner = _laid_over(ink, np.concatenate(points))
    if not bond:
        log.info("ChemDraw file does not fit its picture")
        return []
    boxes = _cut(picture, ink, [p * bond + corner for p in points], bond)
    found = [Filed(_smiles(sketch, part), cut) for part, cut in zip(parts, boxes, strict=True)
             if cut is not None]  # fmt: skip
    return sorted(found, key=lambda f: (f.cutout.box[0] // (3 * int(bond)), f.cutout.box[1]))


def _parts(sketch: Sketch) -> list[list[int]]:
    """The atoms of each molecule; single atoms (a counterion's label) are left out."""
    left, parts = set(sketch.atoms), []
    while left:
        part = sketch.fragment(min(left))
        left -= part
        if len(part) > 1:
            parts.append(sorted(part))
    return parts


def _points(sketch: Sketch, part: list[int]) -> np.ndarray:
    """Points (x, y down) along the visible bonds of *part*; its atoms when it has none."""
    shown = set(part) - sketch.hidden_atoms()
    ends = [(sketch.atoms[b.begin].pos, sketch.atoms[b.end].pos)
            for b in sketch.bonds.values() if {b.begin, b.end} <= shown]  # fmt: skip
    if not ends:
        return np.array([sketch.atoms[a].pos for a in sorted(shown)]) * (1, -1)
    pairs = np.array(ends)
    steps = STEPS[None, :, None]
    along = pairs[:, None, 0] * (1 - steps) + pairs[:, None, 1] * steps
    return along.reshape(-1, 2) * (1, -1)


def _laid_over(ink: np.ndarray, points: np.ndarray) -> tuple[float, np.ndarray]:
    """The bond length and corner (x, y), in pixels, that put most *points* on *ink*; 0 when they
    do not fit."""
    high, wide = (-(-side // REDUCED) for side in ink.shape)
    padded = np.zeros((high * REDUCED, wide * REDUCED), bool)
    padded[: ink.shape[0], : ink.shape[1]] = ink
    small = padded.reshape(high, REDUCED, wide, REDUCED).any(axis=(1, 3))
    small = ndimage.binary_dilation(small)
    start = points.min(axis=0)
    points = points - start
    size = [fft.next_fast_len(side + 1, real=True) for side in small.shape]
    seen = fft.rfft2(small.astype(np.float32), size)
    span = np.maximum(points.max(axis=0), 1e-6)
    longest = min(BONDS[1], float((np.array(ink.shape[::-1]) / span).min()))
    step = STEP / float(span.max())
    tried = np.arange(longest, max(BONDS[0], SHORTEST * longest), -step)
    best = (0.0, 0.0, np.zeros(2))
    for bond in tried:
        best = max(best, _placed(seen, small.shape, size, points, bond), key=lambda b: b[0])
        if best[0] > 0.995:
            break
    share, bond, corner = best
    if share < FITS:
        return 0.0, corner
    return float(bond), corner - start * bond


def _placed(
    seen: np.ndarray, shape: tuple, size: list[int], points: np.ndarray, bond: float
) -> tuple[float, float, np.ndarray]:
    """The share of *points* on ink at the best place for this bond length, and that place."""
    cells = np.rint(points * bond / REDUCED).astype(int)
    if cells[:, 0].max() >= shape[1] or cells[:, 1].max() >= shape[0]:
        return 0.0, bond, np.zeros(2)
    drawn = np.zeros(size, np.float32)
    np.add.at(drawn, (cells[:, 1], cells[:, 0]), 1)
    hits = fft.irfft2(seen * np.conj(fft.rfft2(drawn)), size)[: shape[0], : shape[1]]
    row, column = np.unravel_index(int(hits.argmax()), hits.shape)
    share = float(hits[row, column]) / len(points)
    return share, bond, np.array([column, row], float) * REDUCED + REDUCED / 2


def _cut(
    picture: np.ndarray, ink: np.ndarray, places: list[np.ndarray], bond: float
) -> list[Cutout | None]:
    """Each molecule with the ink nearest to it: its bonds, and the labels at its atoms."""
    reach = max(1, round(LETTERS * bond))
    near = ndimage.maximum_filter(ink, size=2 * reach + 1, mode="constant", cval=0)
    parts, count = ndimage.label(near, structure=np.ones((3, 3)))
    far, whose = _nearest(ink.shape, places)
    at = ndimage.minimum_position(far, parts, range(1, count + 1))
    rows, columns = np.array(at, int).reshape(-1, 2).T
    nearest = np.concatenate(([-1], whose[rows, columns]))
    close = np.concatenate(([False], far[rows, columns] <= NEAR * bond))
    made: list[Cutout | None] = []
    for number in range(len(places)):
        mine = close & (nearest == number)
        alone = np.where(mine[parts][..., None], picture, np.uint8(255))
        box = inked(alone)
        made.append(box and Cutout(box, alone[box[0] : box[2], box[1] : box[3]].copy()))
    return made


def _nearest(shape: tuple[int, ...], places: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray]:
    """How far each pixel is from the nearest point of any molecule, and which molecule's it is."""
    owner = np.full(shape, -1)
    for number, spots in enumerate(places):
        cells = np.rint(spots).astype(int)
        owner[np.clip(cells[:, 1], 0, shape[0] - 1), np.clip(cells[:, 0], 0, shape[1] - 1)] = number
    far, (rows, columns) = ndimage.distance_transform_edt(owner < 0, return_indices=True)
    return far, owner[rows, columns]


def _opened(sketch: Sketch) -> Sketch:
    """The sketch with its marked ends as attachment points. ChemDraw has no wavy line across a
    bond: people draw it as two wavy bonds to bare ends, which the file says are methyls."""
    beside: dict[int, list] = {atom: [] for atom in sketch.atoms}
    for bond in sketch.bonds.values():
        beside[bond.begin].append((bond.end, bond))
        beside[bond.end].append((bond.begin, bond))

    def bare(atom: int) -> bool:
        return sketch.atoms[atom].symbol == "C" and len(beside[atom]) == 1

    for atom, near in beside.items():
        tips = [other for other, _ in near if bare(other)]
        waves = sum(bond.stereo is Stereo.EITHER for other, bond in near if other in tips)
        if sketch.atoms[atom].symbol != "C" or waves < 2 or len(near) - len(tips) != 1:
            continue
        kept = edits.subset(sketch, set(sketch.atoms) - set(tips))
        end = kept.atoms[atom]
        kept.atoms[atom] = Atom(end.x, end.y, symbol="*")
        for number, bond in kept.bonds.items():
            if atom in (bond.begin, bond.end):
                kept.bonds[number] = replace(bond, stereo=Stereo.NONE)
        return _opened(kept)
    return sketch


def _smiles(sketch: Sketch, part: list[int]) -> str:
    try:
        return convert.to_smiles(_opened(edits.subset(sketch, part)))
    except ValueError as error:
        log.info("no molecule in the ChemDraw file: %s", error)
        return ""
