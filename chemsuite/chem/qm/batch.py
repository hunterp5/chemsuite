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

"""Local strain for many structures at once: one row of results per cell.

The table's half of the semi-empirical layer (``docs/QM_PLAN.md`` X2), beside
:mod:`chemsuite.chem.torsions.batch`, which this follows — a cell is a blob or the text the
table has not parsed yet, a row that cannot be measured is NaN and counted rather than an
error, and a canceled run raises :class:`~chemsuite.core.jobs.Canceled` carrying the rows
already finished.

Two things are decided here rather than asked of the chemist:

- **The first conformer only.** A strain is seconds, not the millisecond a torsion grade costs,
  so a row of twenty conformers cannot be twenty strains. The first is the geometry the column
  shows: lowest energy for a generated column, the pose itself for a docked one.
- **Hydrogens are added where a row has none, and counted.** :func:`..molecule.prepared` refuses
  a molecule with implicit hydrogens by name, which is right for a docked pose (meeko placed
  them, and silently changing them would change the geometry being measured) but would empty the
  whole column for an SD file of crystal poses, which is where chemists keep heavy atoms alone.
  So they are placed on the geometry and the :data:`~.strain.RESTRAINED` preparation settles
  them while the heavy atoms are held — the step ``docs/qm/x1-review.md`` measured as the one
  that absorbs hydrogen placement. **Counted and said**, never silent: a strain measured on
  hydrogens chemsuite placed is a slightly different claim from one measured as deposited.

Each cell is a pair of xtb processes, pinned to one thread apiece (gate 4), so the cells fill the
machine instead: a thread each, up to :func:`~chemsuite.core.jobs.parallel.child_workers`, exactly
as the viewer runs a docking run's ligands.
"""

from __future__ import annotations

import logging
import math
import threading
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field

from rdkit import Chem, rdBase

from chemsuite.core.jobs import Canceled, CancelToken, Progress
from chemsuite.core.jobs.parallel import child_workers, ordered_map
from chemsuite.core.mols import has_3d, looks_like_molblock, mol_from_blob, mol_from_text

from . import run, strain
from .errors import QmError
from .program import Program

log = logging.getLogger(__name__)

#: a table cell: the parsed structure, or the text it has not been parsed from yet
Cell = bytes | str | None


@dataclass(frozen=True)
class StrainSettings:
    """What to ask of xtb for a strain, in either application.

    The method and the solvent are not among them: GFN2 in the gas phase is what
    ``docs/qm/x0-review.md`` measured and what every strain in a document has to be, or the
    numbers in one document cannot be read against each other. GFN-FF correlated at 0.94 but
    disagreed by 4.5 kcal/mol, so it is not offered as a strain method at all.
    """

    level: str = run.NORMAL
    #: what is done to the pose before its energy is taken: the heavy atoms are restrained and
    #: everything else settles, which is what ``docs/qm/x1-review.md`` measured and chose. Not
    #: a field of either dialog, for the same reason the method and the solvent are not.
    prepare: str = strain.RESTRAINED
    #: how hard the heavy atoms are held (Eh/Bohr²)
    force_constant: float = strain.FORCE_CONSTANT

    def options(self) -> run.Options:
        return run.Options(method=run.GFN2, solvent=run.GAS, level=self.level)


@dataclass
class StrainResults:
    """Per cell, in the order the cells were given.

    *kcal*, *moved* and *settled* are NaN where there was no number to report — a cell with no
    3D structure, or one xtb could not do honestly. The counts are what the message says out
    loud, because each of them means the column is not quite what it looks like.
    """

    kcal: list[float] = field(default_factory=list)
    #: heavy-atom RMSD between the geometry as it stood and its relaxed form (Å)
    moved: list[float] = field(default_factory=list)
    #: how far the preparation itself moved the heavy atoms before the energy was taken (Å)
    settled: list[float] = field(default_factory=list)
    #: where the row's own relaxation ended (Hartree). Not shown to anybody: it is what
    #: :func:`.ensemble.global_strain` adds the gap to, so a pose is never relaxed twice.
    relaxed: list[float] = field(default_factory=list)
    #: cells that held a molecule but no 3D conformer
    not_3d: int = 0
    #: rows whose missing hydrogens were placed before measuring
    hydrogens_added: int = 0
    #: rows xtb could not do honestly: the row's place in *cells*, and what it was turned down
    #: for, by name
    refused: list[tuple[int, str]] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.kcal)

    def add(self, kcal: float, moved: float, settled: float, relaxed: float = math.nan) -> None:
        self.kcal.append(kcal)
        self.moved.append(moved)
        self.settled.append(settled)
        self.relaxed.append(relaxed)

    @property
    def measured(self) -> int:
        """How many rows came back with a number."""
        return sum(1 for value in self.kcal if not math.isnan(value))

    @property
    def worst(self) -> float | None:
        """The largest strain measured, which is the one worth saying out loud."""
        found = [value for value in self.kcal if not math.isnan(value)]
        return max(found) if found else None


@dataclass(frozen=True)
class _Row:
    """What measuring one cell came to, before it is written into :class:`StrainResults`."""

    kcal: float = math.nan
    moved: float = math.nan
    settled: float = math.nan
    #: where the row's own relaxation ended (Hartree)
    relaxed: float = math.nan
    #: whether the row's missing hydrogens were placed before measuring
    added: bool = False
    #: what xtb or the driver turned the row down for, by name; ``""`` when it was measured
    refused: str = ""
    #: whether the cell held a molecule but no 3D geometry
    not_3d: bool = False


def mol_of(cell: Cell) -> Chem.Mol | None:
    """A cell as a molecule, **keeping its hydrogens**.

    :func:`~chemsuite.core.mols.mol_from_text` hands a molfile to RDKit's reader with its
    default, which strips them; here their positions are part of the geometry being measured,
    so a molblock is read as it stands and only a SMILES (which carries no geometry, and is
    counted as having none) goes the ordinary way.
    """
    if isinstance(cell, bytes):
        return mol_from_blob(cell) if cell else None
    if isinstance(cell, str) and cell.strip():
        if looks_like_molblock(cell):
            with rdBase.BlockLogs():
                return Chem.MolFromMolBlock(cell.rstrip(), removeHs=False)
        return mol_from_text(cell)
    return None


def first_conformer(mol: Chem.Mol) -> Chem.Mol:
    """*mol* with its first conformer alone, so what is measured is what the column shows."""
    if mol.GetNumConformers() < 2:
        return mol
    out = Chem.Mol(mol)
    kept = Chem.Conformer(mol.GetConformer())
    out.RemoveAllConformers()
    kept.SetId(0)
    out.AddConformer(kept, assignId=False)
    return out


def implicit_hydrogens(mol: Chem.Mol) -> int:
    """How many hydrogens the molecule has but does not draw, which xtb would never see."""
    return sum(atom.GetTotalNumHs() for atom in mol.GetAtoms())


def strain_of(
    mol: Chem.Mol,
    program: Program,
    settings: StrainSettings,
    cancel: CancelToken | None = None,
) -> strain.Strain:
    """One 3D molecule's local strain, its hydrogens placed first if it has none."""
    return strain.local(
        mol,
        program,
        settings.options(),
        cancel,
        prepare=settings.prepare,
        force_constant=settings.force_constant,
    )[0]


def strain_cells(
    cells: Sequence[Cell],
    program: Program,
    settings: StrainSettings | None = None,
    *,
    workers: int | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> StrainResults:
    """Measure every cell's local strain, in order.

    With *cancel*, raises :class:`~chemsuite.core.jobs.Canceled` whose ``partial`` holds the
    first rows finished, or None if none were. *workers* is how many xtb calculations run beside
    each other; without one, :func:`~chemsuite.core.jobs.parallel.child_workers` decides.
    """
    asked = settings or StrainSettings()
    results = StrainResults()
    total = len(cells)
    if not total:
        return results
    counted, lock = [0], threading.Lock()

    def one(index: int) -> _Row:
        with rdBase.BlockLogs():
            mol = mol_of(cells[index])
            if mol is None or not has_3d(mol):
                # a blank or unreadable cell is not a structure that was turned down: only one
                # that parsed and had no 3D geometry is counted and worth saying
                return _Row(not_3d=mol is not None)
            mol = first_conformer(mol)
            added = bool(implicit_hydrogens(mol))
            if added:
                mol = Chem.AddHs(mol, addCoords=True)
        try:
            found = strain_of(mol, program, asked, cancel)
        except QmError as refused:
            log.info("no strain for row %s: %s", index, refused)
            return _Row(added=added, refused=str(refused))
        return _Row(found.kcal, found.moved, found.settled, found.relaxed, added)

    def tick(_result) -> None:
        with lock:
            counted[0] += 1
            if progress is not None:
                progress(counted[0], total)

    # xtb is one thread per calculation (gate 4), so the cells fill the machine instead
    with ThreadPoolExecutor(max(1, workers if workers is not None else child_workers())) as pool:
        found = ordered_map(one, range(total), pool, cancel=cancel, finished=tick)
        try:
            for row in found:
                results.add(row.kcal, row.moved, row.settled, row.relaxed)
                results.hydrogens_added += row.added
                results.not_3d += row.not_3d
                if row.refused:
                    results.refused.append((len(results) - 1, row.refused))
        except Canceled as stop:
            raise Canceled(results if len(results) else None) from stop
    return results
