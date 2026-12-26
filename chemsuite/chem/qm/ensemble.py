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

"""An ensemble ranked by GFN2, and the global minimum that gives (``docs/QM_PLAN.md`` X3).

The ensembles :mod:`chemsuite.chem.conformers` generates are ordered and populated by **MMFF94**,
which is the method this whole layer exists because chemists do not fully trust for ranking.
:func:`rank` relaxes each conformer to its own GFN2 minimum and orders the ensemble by that
energy, re-writing each conformer's ΔE, population and method label
(:mod:`chemsuite.chem.conformers.energies`, whose ``"Force Field"`` property is a **saved name**
and keeps its spelling; only its value changes, to :data:`GFN2_LABEL`).

**A free relaxation, not a strain's.** Each conformer is walked downhill with nothing held, so
what is found is a real local minimum. That is the opposite of what :mod:`.strain` does to a pose,
which holds the heavy atoms precisely so the geometry being judged does not move.

**The lowest of those minima is the ensemble's global minimum**, and it is what global strain is
measured against:

    local  = E(the geometry, prepared) − E(its own nearest minimum)
    global = E(the geometry, prepared) − E(the global minimum)
           = local + (E(its own minimum) − E(the global minimum))

So global is **local plus the gap** between this geometry's minimum and the best one, and the two
are read together: a small local strain with a large global one is a reasonable geometry of the
wrong conformer. :func:`global_strain` does that addition on numbers :mod:`.batch` already has,
so a pose is never relaxed twice.

**The ranked ensemble holds the conformers that were ranked, and no others.** Conformers outside
the energy window are left out rather than carried along, because carrying them would put MMFF94
ΔE and GFN2 ΔE in one list and a reader could not tell which was which — the mix this layer is
careful never to make. Nothing is lost by it: the tool writes a new column by default, so the
generator's own ensemble stays in the table beside the ranked one.
"""

from __future__ import annotations

import logging
import math
import threading
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field

from rdkit import Chem, rdBase

from chemsuite.chem.conformers import energies
from chemsuite.chem.conformers.etkdg import relaxed_energies
from chemsuite.core.jobs import Canceled, CancelToken, Progress
from chemsuite.core.jobs.parallel import child_workers, ordered_map
from chemsuite.core.mols import has_3d

from . import run
from .batch import Cell, StrainSettings, mol_of
from .errors import QmError
from .program import Program

log = logging.getLogger(__name__)

#: what the conformers' method label reads once they have been ranked. A **saved name**: it is
#: written into documents beside the numbers it produced.
GFN2_LABEL = "GFN2-xTB"

#: how far above the ensemble's lowest force-field energy a conformer may sit, once the force
#: field has relaxed both, and still be ranked (kcal/mol). The same default Generate Conformers'
#: own energy window carries.
WINDOW_KCAL = 10.0


@dataclass
class Ranked:
    """One ensemble ranked by GFN2.

    *mol* holds the ranked conformers, lowest GFN2 energy first, each carrying its energy, ΔE,
    population and :data:`GFN2_LABEL`. It is None when nothing could be ranked.
    """

    mol: Chem.Mol | None = None
    #: each ranked conformer's GFN2 energy (Hartree), in the new order
    hartree: list[float] = field(default_factory=list)
    #: conformers inside the window, which is how many xtb was asked to relax
    considered: int = 0
    #: conformers outside it, left out of the ranked ensemble
    skipped: int = 0
    #: whether the window had nothing to go on, every conformer being considered for want of
    #: stored force-field energies
    windowless: bool = False
    #: whether GFN2 put a different conformer first than the ensemble arrived in: the answer to
    #: the question this tool exists to ask
    reordered: bool = False
    #: conformers xtb could not do honestly: the conformer's id, and what it was turned down for
    refused: list[tuple[int, str]] = field(default_factory=list)

    @property
    def minimum(self) -> float:
        """The ensemble's global minimum (Hartree); NaN when nothing was ranked."""
        return self.hartree[0] if self.hartree else math.nan

    @property
    def ranked(self) -> int:
        return len(self.hartree)


def within_window(mol: Chem.Mol, window: float = WINDOW_KCAL) -> tuple[list[int], bool]:
    """The conformers to relax, by id, and whether the window had nothing to go on.

    **The force field relaxes a copy, and only chooses.** The ΔE a generated ensemble carries is
    of its conformers as they were made, and CONFORGE's are never relaxed: most of it is atoms
    sitting too close, which GFN2 relaxes away. A window on it lost GFN2's best conformer on 14 of
    29 ligands, and on the relaxed energies on 2 (``docs/qm/x3-review.md``). GFN2 is still given the
    conformers as they came, since starting from the force field's own minima lost the best one too.

    An ensemble GFN2 has ranked already is windowed on what it carries, which is the better
    number. **An ensemble with no stored energies has every conformer considered** — an imported
    SD file of conformers is a set somebody chose, and is ranked whole.
    """
    ids = [conformer.GetId() for conformer in mol.GetConformers()]
    rows = energies.rows(mol)
    if len(rows) != len(ids):
        return ids, True
    deltas = [row.delta for row in rows]
    if len(ids) > 1 and energies.force_field(mol) != GFN2_LABEL:
        relaxed = relaxed_energies(mol)
        if relaxed:
            deltas = [energy - min(relaxed) for energy in relaxed]
    return [id for id, delta in zip(ids, deltas, strict=True) if delta <= window], False


def rank(
    mol: Chem.Mol,
    program: Program,
    settings: StrainSettings | None = None,
    window: float = WINDOW_KCAL,
    *,
    relaxed_geometries: bool = True,
    cancel: CancelToken | None = None,
) -> Ranked:
    """Relax *mol*'s conformers with GFN2 and order the ensemble by that energy.

    *relaxed_geometries* writes the GFN2 minima themselves; without it the conformers are only
    re-ordered and keep the coordinates they arrived with. The minima are the default because an
    energy taken from a relaxed structure and attached to an unrelaxed one is the mismatch this
    layer is careful never to make.
    """
    asked = settings or StrainSettings()
    options = asked.options()
    chosen, windowless = within_window(mol, window)
    found = Ranked(considered=len(chosen), windowless=windowless)
    found.skipped = mol.GetNumConformers() - len(chosen)
    measured: list[tuple[float, int, Chem.Conformer]] = []
    for id in chosen:
        try:
            result, moved = run.optimize(mol, program, options, cancel, conformer=id)
        except QmError as refused:
            log.info("no GFN2 energy for conformer %s: %s", id, refused)
            found.refused.append((id, str(refused)))
            continue
        source = moved if relaxed_geometries else mol
        measured.append((result.energy, id, Chem.Conformer(source.GetConformer(id))))
    if not measured:
        return found
    measured.sort(key=lambda item: item[0])
    found.reordered = measured[0][1] != mol.GetConformer().GetId()  # the one it arrived showing
    found.hartree = [energy for energy, _id, _conformer in measured]
    found.mol = rebuilt(mol, [conformer for _e, _id, conformer in measured])
    energies.annotate(found.mol, [energy * run.HARTREE_KCAL for energy in found.hartree],
                      GFN2_LABEL)  # fmt: skip
    return found


def rebuilt(like: Chem.Mol, conformers: Sequence[Chem.Conformer]) -> Chem.Mol:
    """*like* carrying *conformers* alone, numbered from zero in the order given.

    Public because :mod:`.tautomers` needs it too: a form relaxed by GFN2 is trimmed to the one
    conformer its energy belongs to.

    The same rebuild :func:`chemsuite.chem.conformers.etkdg._etkdg` does when it keeps a chosen
    subset: a copy of the molecule, emptied of conformers, then each one added back.
    """
    out = Chem.Mol(like)
    out.RemoveAllConformers()
    for number, conformer in enumerate(conformers):
        kept = Chem.Conformer(conformer)
        kept.SetId(number)
        out.AddConformer(kept, assignId=False)
    return out


def global_strain(local_kcal: float, own_minimum: float, ensemble_minimum: float) -> float:
    """Global strain (kcal/mol) from a local one: local plus the gap between the two minima.

    *own_minimum* is where the geometry's own relaxation ended and *ensemble_minimum* the lowest
    the ensemble reached, both in Hartree. NaN in gives NaN out, which is how a row that has one
    number and not the other is reported.

    **Never below the local strain.** An ensemble is a sample, and a pose sometimes relaxes into a
    minimum lower than any conformer's (``docs/qm/x3-review.md`` counts how often). That minimum
    is then the best one known, so there is no gap to add; taking the difference as it came would
    credit the pose for what the generator missed.
    """
    if math.isnan(local_kcal) or math.isnan(own_minimum) or math.isnan(ensemble_minimum):
        return math.nan
    return local_kcal + max(0.0, (own_minimum - ensemble_minimum) * run.HARTREE_KCAL)


@dataclass
class RankResults:
    """Per cell, in the order the cells were given: the ranked ensemble and what it came to."""

    #: the ranked ensemble as the table stores it, ``b""`` where there was nothing to rank
    blobs: list[bytes] = field(default_factory=list)
    #: the text each cell shows
    displays: list[str] = field(default_factory=list)
    #: each row's global minimum (Hartree), NaN where nothing was ranked
    minima: list[float] = field(default_factory=list)
    #: cells that held a molecule but no 3D conformer
    not_3d: int = 0
    #: conformers relaxed, and conformers left outside the window, summed over the rows
    relaxed: int = 0
    outside: int = 0
    #: rows whose ensemble had no force-field energies to window on
    windowless: int = 0
    #: rows where GFN2 put a different conformer first
    reordered: int = 0
    #: rows with at least one conformer xtb could not do: the row, and the first reason
    refused: list[tuple[int, str]] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.blobs)

    @property
    def ranked_rows(self) -> int:
        return sum(1 for blob in self.blobs if blob)


def rank_cells(
    cells: Sequence[Cell],
    program: Program,
    settings: StrainSettings | None = None,
    window: float = WINDOW_KCAL,
    *,
    relaxed_geometries: bool = True,
    workers: int | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> RankResults:
    """Rank every cell's ensemble, in order.

    With *cancel*, raises :class:`~chemsuite.core.jobs.Canceled` whose ``partial`` holds the first
    rows finished, or None if none were. A cell is a whole ensemble here rather than one
    geometry, so a row is several xtb runs; the threads still bound how many run at once.
    """
    from chemsuite.core.mols import mol_to_blob, smiles_of

    asked = settings or StrainSettings()
    results = RankResults()
    total = len(cells)
    if not total:
        return results
    counted, lock = [0], threading.Lock()

    def one(index: int) -> tuple[Ranked, Chem.Mol | None]:
        with rdBase.BlockLogs():
            mol = mol_of(cells[index])
            if mol is None or not has_3d(mol):
                return Ranked(skipped=0), mol
            return rank(mol, program, asked, window, relaxed_geometries=relaxed_geometries,
                        cancel=cancel), mol  # fmt: skip

    def tick(_result) -> None:
        with lock:
            counted[0] += 1
            if progress is not None:
                progress(counted[0], total)

    with ThreadPoolExecutor(max(1, workers if workers is not None else child_workers())) as pool:
        found = ordered_map(one, range(total), pool, cancel=cancel, finished=tick)
        try:
            for ranked, source in found:
                _collect(results, ranked, source, mol_to_blob, smiles_of)
        except Canceled as stop:
            raise Canceled(results if len(results) else None) from stop
    return results


def _collect(results: RankResults, ranked: Ranked, source: Chem.Mol | None, to_blob, to_text):
    """Write one cell's answer into *results*, counting what the column will not show."""
    row = len(results)
    if ranked.mol is None:
        results.blobs.append(b"")
        results.displays.append("")
        results.minima.append(math.nan)
        if source is not None and not has_3d(source):
            results.not_3d += 1
    else:
        with rdBase.BlockLogs():
            results.blobs.append(to_blob(ranked.mol))
            results.displays.append(to_text(Chem.RemoveHs(ranked.mol)))
        results.minima.append(ranked.minimum)
    results.relaxed += ranked.ranked
    results.outside += ranked.skipped
    results.windowless += ranked.windowless
    results.reordered += ranked.reordered
    if ranked.refused:
        results.refused.append((row, ranked.refused[0][1]))
