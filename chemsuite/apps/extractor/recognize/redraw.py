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

"""A reading as a drawing for the sketcher, laid out as it is in the picture."""

from __future__ import annotations

import io
import logging
from dataclasses import replace

import numpy as np
from PIL import Image
from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor
from rdkit.Geometry import Point2D

from chemsuite.chem.sketch import convert
from chemsuite.chem.sketch.model import Atom, Bond, Order, Sketch, Stereo

from .found import Structure
from .graph import DOUBLE, HASH, SOURCE, TRIPLE, WEDGE, agree, is_tangle, molecule_from
from .read import Reading
from .symbols import printed

log = logging.getLogger(__name__)

#: a bond's length in RDKit's drawings
BOND = 1.5
_ORDERS = {DOUBLE: Order.DOUBLE, TRIPLE: Order.TRIPLE}
_WEDGES = {WEDGE: Stereo.WEDGE, HASH: Stereo.HASH}


def shape_of(structure: Structure) -> float:
    """Its picture's width over its height."""
    with Image.open(io.BytesIO(structure.picture), formats=["PNG"]) as held:
        return held.width / held.height


def sketch_of(reading: Reading, shape: float) -> Sketch:
    """The drawing of *reading*, which means the same molecule; *shape* is the picture's width
    over its height. A reading that is no molecule is drawn as it was seen, to be corrected."""
    return named_sketch(reading, shape)[0]


def named_sketch(reading: Reading, shape: float) -> tuple[Sketch, dict[int, str]]:
    """The same with what the picture has for each atom that stands in it (X, HetAr), by the
    sketch's number: the sketcher has no such names."""
    if not reading.labels or is_tangle(reading.labels, reading.bonds):
        return Sketch(), {}
    seen = [printed(label) for label in reading.labels]
    points = _points(reading, shape)
    mol = molecule_from(list(reading.labels), list(reading.places), list(reading.bonds), shape)
    if mol is not None:
        for laid_out in (_as_seen(mol, points), None):
            made = _sketch(mol if laid_out is None else laid_out, reading.smiles)
            if made is not None:  # its atoms are in the molecule's order
                names = {number: seen[atom.GetIntProp(SOURCE)]
                         for number, atom in zip(made.atoms, mol.GetAtoms(), strict=True)
                         if atom.HasProp(SOURCE)}  # fmt: skip
                return made, names
    made = _raw(reading, points)
    return made, dict(zip(made.atoms, seen, strict=True))


def _points(reading: Reading, shape: float) -> np.ndarray:
    """Where the atoms are (y up), with bonds of the usual length."""
    points = np.array(reading.places, float) * (shape, -1.0)
    lengths = [np.hypot(*(points[a] - points[b])) for a, b, _ in reading.bonds]
    usual = float(np.median(lengths)) if lengths else 0.0
    return points * (BOND / usual if usual > 0 else BOND * len(points) ** 0.5)


def _as_seen(mol: Chem.Mol, points: np.ndarray) -> Chem.Mol:
    """*mol* with its atoms where the picture has them; those of a written-out abbreviation, which
    it does not show, are laid out around them."""
    placed = Chem.Mol(mol)
    placed.RemoveAllConformers()
    known = {a.GetIdx(): Point2D(*points[a.GetIntProp(SOURCE)].tolist())
             for a in placed.GetAtoms() if a.HasProp(SOURCE)}  # fmt: skip
    if len(known) == placed.GetNumAtoms():
        flat = Chem.Conformer(len(known))
        flat.Set3D(False)
        for index, at in known.items():
            flat.SetAtomPosition(index, (at.x, at.y, 0.0))
        placed.AddConformer(flat)
        return placed
    with rdBase.BlockLogs():
        placed.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(placed)
        before = rdDepictor.GetPreferCoordGen()
        rdDepictor.SetPreferCoordGen(False)  # CoordGen does not keep the places given
        try:
            rdDepictor.Compute2DCoords(placed, coordMap=known)
        finally:
            rdDepictor.SetPreferCoordGen(before)
    return placed


def _sketch(mol: Chem.Mol, smiles: str) -> Sketch | None:
    """*mol* in the sketcher; None when it would mean something else there."""
    with rdBase.BlockLogs():
        try:
            mol = Chem.Mol(mol)
            Chem.SanitizeMol(mol)
            made = convert.from_mol(mol)
            drawn = convert.to_smiles(made)
        except (ValueError, RuntimeError) as error:  # RDKit's errors are both
            log.info("not drawn from its molecule: %s", error)
            return None
    return made if agree(drawn, smiles) else None


def _raw(reading: Reading, points: np.ndarray) -> Sketch:
    """The atoms and bonds as they were read, whatever sense they make."""
    made = Sketch()
    table = Chem.GetPeriodicTable()
    ids = []
    for label, (x, y) in zip(reading.labels, (points / BOND).tolist(), strict=True):
        name = label.strip("[]")
        with rdBase.BlockLogs():
            try:
                known = table.GetAtomicNumber(name) > 0
            except RuntimeError:
                known = False
        ids.append(made.new_id())
        made.atoms[ids[-1]] = Atom(x, y, symbol=name if known else "*")
    for first, second, kind in reading.bonds:
        made.bonds[made.new_id()] = Bond(ids[first], ids[second], _ORDERS.get(kind, Order.SINGLE),
                                         _WEDGES.get(kind, Stereo.NONE))  # fmt: skip
    try:
        convert.to_rdkit(made, sanitize=False)
    except convert.SketchError:  # wedges on an impossible atom: RDKit reads nothing of it
        made.bonds = {n: replace(b, stereo=Stereo.NONE) for n, b in made.bonds.items()}
    return made
