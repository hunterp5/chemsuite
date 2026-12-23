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
"""Clustering compounds by scaffold (Bemis and Murcko, J. Med. Chem. 1996, 39, 2887): one
cluster per distinct scaffold, of a kind in ``descriptors.scaffold.SCAFFOLDS``.

Compounds without a ring (no scaffold) share one cluster. The center is the member with the
fewest heavy atoms, the one nearest its bare scaffold (ties: the first row).
"""

from __future__ import annotations

from collections.abc import Sequence
from concurrent.futures import Executor
from dataclasses import dataclass

import numpy as np
from rdkit import rdBase

from chemsuite.apps.table.descriptors.scaffold import scaffold_smiles
from chemsuite.core.jobs import CancelToken
from chemsuite.core.jobs.parallel import ordered_map

from ..descriptors.fingerprints import Cell, cell_mol
from .clustering import Clusters, Progress, finish

CHUNK_ROWS = 2000
POOL_MIN_ROWS = 4000  # fewer scaffolds are found faster in the job's own thread


@dataclass(frozen=True)
class Scaffolds:
    smiles: list[str | None]  # per row: its scaffold ("" without a ring), None if unreadable
    atoms: np.ndarray  # heavy atoms per row (0 if unreadable)


def scaffold_chunk(args: tuple[str, Sequence[Cell]]) -> list[tuple[str | None, int]]:
    """Per cell, ``(scaffold SMILES, heavy atoms)``; ``(None, 0)`` for a blank or unreadable
    cell (a picklable worker entry point)."""
    kind, cells = args
    out: list[tuple[str | None, int]] = []
    with rdBase.BlockLogs():
        for cell in cells:
            mol = cell_mol(cell)
            if mol is None or not mol.GetNumAtoms():
                out.append((None, 0))
            else:
                out.append((scaffold_smiles(mol, kind), mol.GetNumHeavyAtoms()))
    return out


def find_scaffolds(
    cells: Sequence[Cell],
    kind: str = "murcko",
    *,
    executor: Executor | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> Scaffolds:
    """Each cell's scaffold of *kind*, on *executor*'s workers when given."""
    chunks = ((kind, cells[s : s + CHUNK_ROWS]) for s in range(0, len(cells), CHUNK_ROWS))
    found: list[tuple[str | None, int]] = []
    for part in ordered_map(scaffold_chunk, chunks, executor, cancel=cancel):
        found.extend(part)
        if progress is not None:
            progress(len(found), len(cells))
    return Scaffolds([s for s, _ in found], np.array([a for _, a in found], dtype=np.int64))


def scaffold_clusters(scaffolds: Scaffolds) -> Clusters:
    """One cluster per distinct scaffold; rows without a ring share one, unreadable rows get
    none."""
    n = len(scaffolds.smiles)
    labels = np.full(n, -1, dtype=np.int64)
    ids: dict[str, int] = {}
    for i, smiles in enumerate(scaffolds.smiles):
        if smiles is not None:
            labels[i] = ids.setdefault(smiles, len(ids))
    rows = np.flatnonzero(labels >= 0)
    if not len(rows):
        return finish(labels, [])
    order = rows[np.lexsort((rows, scaffolds.atoms[rows], labels[rows]))]
    first = np.r_[True, labels[order][1:] != labels[order][:-1]]
    return finish(labels, order[first].tolist())
