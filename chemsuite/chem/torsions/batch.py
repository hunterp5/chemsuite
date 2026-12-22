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
"""Torsion strain for many structures at once: one row of results per cell, and the same cells
with their red torsions fixed (:func:`fix_cells`).

Each cell is graded on its first conformer (:data:`FIRST`) or on whichever of its conformers
has the least statistical strain (:data:`LEAST`). About a millisecond a conformer, so it runs
in one thread; a cancelled run keeps the rows finished.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

import numpy as np
from rdkit import Chem, rdBase

from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.core.mols import has_3d, mol_from_blob, mol_from_text, mol_to_blob, smiles_of

from .bonds import torsions
from .library import Library, shipped
from .score import AMBER, RED, BondScore, conformer_strains, score, strain

Cell = bytes | str | None
FIRST, LEAST = "first", "least"
CHUNK_ROWS = 200  # between progress reports and cancel checks


def bond_name(mol: Chem.Mol, s: BondScore) -> str:
    """``C14–C20 0°``: the bond's atoms (element and index from zero) and its angle."""
    b, c = s.bond
    angle = s.angle - 360.0 if s.angle > 180.0 else s.angle
    sym = mol.GetAtomWithIdx
    return f"{sym(b).GetSymbol()}{b}–{sym(c).GetSymbol()}{c} {round(angle)}°"


@dataclass
class StrainResults:
    """Per cell: statistical strain, red and amber bond counts, the worst bond (only when it is
    red or amber), and the conformer graded (1 for the first). NaN and "" where a cell has no
    3D structure."""

    strain: list[float] = field(default_factory=list)
    red: list[float] = field(default_factory=list)
    amber: list[float] = field(default_factory=list)
    worst: list[str] = field(default_factory=list)
    conformer: list[float] = field(default_factory=list)
    not_3d: int = 0

    def __len__(self) -> int:
        return len(self.strain)

    def add(self, strain_: float, red: float, amber: float, worst: str, conformer: float) -> None:
        self.strain.append(strain_)
        self.red.append(red)
        self.amber.append(amber)
        self.worst.append(worst)
        self.conformer.append(conformer)


def _mol(cell: Cell) -> Chem.Mol | None:
    if isinstance(cell, bytes):
        return mol_from_blob(cell) if cell else None
    if isinstance(cell, str) and cell:
        return mol_from_text(cell)
    return None


def grade_cell(mol: Chem.Mol, mode: str, library: Library) -> tuple:
    """``(strain, red, amber, worst bond, conformer number)`` for one 3D molecule."""
    found = torsions(mol)
    ids = [c.GetId() for c in mol.GetConformers()]
    position = 0
    if mode == LEAST and len(ids) > 1:
        position = int(np.argmin(conformer_strains(mol, library, found)))
    scores = score(mol, library, ids[position], found=found)
    total, number = strain(scores), position + 1
    grades = [s.grade for s in scores]
    worst = max(scores, key=lambda s: s.strain, default=None)
    named = bond_name(mol, worst) if worst is not None and worst.grade in (RED, AMBER) else ""
    return total, grades.count(RED), grades.count(AMBER), named, number


def grade_cells(
    cells: Sequence[Cell],
    mode: str = FIRST,
    *,
    library: Library | None = None,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> StrainResults:
    """Grade every cell, in order. If *cancel* is set, raises :class:`Cancelled` whose
    ``partial`` holds the first rows finished, or None if none were."""
    library = library or shipped()
    results = StrainResults()
    total = len(cells)
    nan = math.nan
    with rdBase.BlockLogs():
        for start in range(0, total, CHUNK_ROWS):
            if cancel is not None and cancel.cancelled:
                raise Cancelled(results if len(results) else None)
            for cell in cells[start : start + CHUNK_ROWS]:
                mol = _mol(cell)
                if mol is None or not has_3d(mol):
                    results.not_3d += mol is not None
                    results.add(nan, nan, nan, "", nan)
                    continue
                results.add(*grade_cell(mol, mode, library))
            if progress is not None:
                progress(len(results), total)
    return results


@dataclass
class FixResults:
    """Per cell: the fixed structure as a blob and the text it shows (``b""`` and ``""`` where
    the cell had no 3D structure), how many bonds were turned, and how many red bonds the cell
    had before and has now, summed over its conformers."""

    blobs: list[bytes] = field(default_factory=list)
    displays: list[str] = field(default_factory=list)
    turned: list[float] = field(default_factory=list)
    red_before: list[float] = field(default_factory=list)
    red_after: list[float] = field(default_factory=list)
    not_3d: int = 0

    def __len__(self) -> int:
        return len(self.blobs)

    def add(self, blob: bytes, display: str, turned: float, before: float, after: float) -> None:
        self.blobs.append(blob)
        self.displays.append(display)
        self.turned.append(turned)
        self.red_before.append(before)
        self.red_after.append(after)

    @property
    def fixed_rows(self) -> int:
        """How many rows had a bond turned."""
        return sum(1 for n in self.turned if n > 0)


def fix_cell(mol: Chem.Mol) -> tuple[Chem.Mol, int, int, int]:
    """Every conformer of *mol* with its red torsions fixed: the molecule (a copy where
    anything moved), the bonds turned, and the red bonds before and after."""
    from .fix import fix

    out, turned, before, after = mol, 0, 0, 0
    for conformer in mol.GetConformers():
        result = fix(out, conf_id=conformer.GetId())
        out = result.mol
        turned += len(result.turns)
        before += result.red_before
        after += result.red_after
    return out, turned, before, after


def fix_cells(
    cells: Sequence[Cell],
    *,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> FixResults:
    """Fix every cell, in order. If *cancel* is set, raises :class:`Cancelled` whose ``partial``
    holds the first rows finished, or None if none were."""
    results = FixResults()
    total = len(cells)
    with rdBase.BlockLogs():
        for start in range(0, total, CHUNK_ROWS):
            if cancel is not None and cancel.cancelled:
                raise Cancelled(results if len(results) else None)
            for cell in cells[start : start + CHUNK_ROWS]:
                mol = _mol(cell)
                if mol is None or not has_3d(mol):
                    results.not_3d += mol is not None
                    results.add(b"", "", math.nan, math.nan, math.nan)
                    continue
                fixed, turned, before, after = fix_cell(mol)
                text = smiles_of(Chem.RemoveHs(fixed))  # as the cell shows it: heavy atoms only
                results.add(mol_to_blob(fixed), text, turned, before, after)
            if progress is not None:
                progress(len(results), total)
    return results
