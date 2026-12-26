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

"""Which tautomer a compound is actually in, by GFN2-xTB in water (``docs/QM_PLAN.md`` X5a).

Every other number chemsuite works out for a ligand — strain, a docking score, MM/GBSA, a
pharmacophore fit, a torsion profile — is worked out for **one** tautomer, the one RDKit
canonicalized to or the one the input file happened to carry. Nothing in the app examines that
choice, and when it is wrong every number downstream of it is wrong while looking healthy. This
module answers it directly: enumerate the forms, relax each one, and say which is lowest and by
how much.

**Within the molecule's own net charge, deliberately** (decided with the user, 2026-12-25).
Comparing two forms with the same number of protons needs nothing but their two energies, since
everything constant about the molecule cancels. Comparing forms across charges — a protomer
against its conjugate base — needs the free energy of a proton in water, which is a fitted
quantity and not something GFN2 supplies; that is X5b's problem, and X5b competes with
chemsuite's own trained pKa model (:mod:`chemsuite.chem.ionization`). So :func:`of` enumerates at
one charge and never crosses a charge boundary.

**ΔE, not ΔG.** The number is an energy difference in ALPB water, labeled as one, with the same
care :mod:`.strain` labels its own and :doc:`MM/GBSA <GBSA_PLAN>` labels ΔE rather than ΔG. A
tautomer ratio in solution is strictly a free energy, and the vibrational and thermal part of it
is missing here: ``docs/QM_PLAN.md`` keeps Hessians, frequencies and thermochemistry out of
scope, and whether their absence changes the **ranking** — which is all this reports — is gate 5
of ``docs/qm/x5-review.md`` rather than something argued here.

**In water, not in the gas phase**, which is the opposite of every other number in this layer and
is the one place a solvent is not optional. Two things make it so. A tautomer equilibrium is a
charge-separation equilibrium as often as not, and the gas phase ranks the neutral form of a
zwitterionic pair far too low; and gas-phase relaxations of exactly these molecules are what
:mod:`.intact` was written for — the ammonium's proton crosses to the carboxylate and xtb reports
a converged energy of another molecule. :func:`~.run.optimize` applies that check itself, so a
form that reacted into another form is refused by name here for free, and is never counted as its
product.

**Its own geometry per form, and more than one.** GFN2 reads coordinates and nothing else, so each
tautomer has to be embedded before it can be compared, and a single embedding would charge the
comparison for whichever conformer RDKit happened to find — worth tens of kcal/mol, as X3
measured. So a small ensemble is embedded per form and the lowest GFN2 minimum of it is that
form's energy. ETKDG does the embedding with a fixed seed rather than CONFORGE, for two reasons
that both matter more here than ensemble quality does: the same input must give the same answer
twice on both machines (gate 4), and CONFORGE has no wheel on every platform chemsuite runs on.

**A near-tie is not a dominant form.** Two forms within :data:`NEAR_TIE_KCAL` of each other are
inside the method's own error, and :attr:`Tautomers.dominant` is then None: the honest answer is
that chemsuite cannot tell them apart, not whichever one came out 0.2 kcal/mol lower. This is the
one refusal X5 adds to the layer's list, and it is the one most likely to fire.
"""

from __future__ import annotations

import logging
import math
import threading
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

from chemsuite.core.jobs import Canceled, CancelToken, Progress
from chemsuite.core.jobs.parallel import child_workers, ordered_map

from . import run
from .batch import Cell, mol_of
from .errors import QmError
from .program import Program

log = logging.getLogger(__name__)

#: what a GFN2 tautomer ranking is labeled with, the same name :mod:`.ensemble` writes onto a
#: ranked ensemble and :mod:`chemsuite.chem.torsions.gfn2` onto a profile, so one method has one
#: name everywhere a chemist reads it. A **saved name**.
GFN2_LABEL = "GFN2-xTB"

#: kcal/mol within which two forms are not told apart. **Not a tolerance that can be tightened**:
#: GFN2's own solvation error is about 1.7 kcal/mol in the published benchmarks, and a ranking
#: decided by less than that is decided by the method's noise. What ``docs/qm/x5-review.md``
#: gate 1 measures is how often real pairs fall inside it.
NEAR_TIE_KCAL = 1.0

#: conformers embedded per tautomer before its energy is taken. The cost knob: a form is this
#: many xtb optimizations, so the whole molecule is this times its tautomer count. Gate 2
#: measures what it buys.
CONFORMERS = 5
#: how far above a form's own lowest force-field energy an embedded conformer may sit and still
#: be relaxed with GFN2 (kcal/mol)
WINDOW_KCAL = 10.0
#: most tautomers measured for one molecule. A large heteroaromatic can enumerate into dozens,
#: and at seconds apiece a column of them is not a column. Forms past this are counted and said,
#: never dropped silently.
LIMIT = 12

#: kT at 298.15 K in kcal/mol, for the Boltzmann weights. The temperature is not a setting: one
#: document's populations have to be readable against each other, the same reason
#: :class:`.batch.StrainSettings` fixes the method and the solvent.
KT_KCAL = 0.001987204259 * 298.15


@dataclass(frozen=True)
class TautomerSettings:
    """What to ask of xtb for a tautomer ranking.

    The solvent is a field with one sensible value rather than no field at all, because the gas
    phase is a legitimate thing for ``scripts/review/qm_bench.py`` to measure against even though
    no dialog offers it. The method is not a field: GFN2 is what the layer measured.
    """

    level: str = run.NORMAL
    solvent: str = run.WATER
    #: conformers embedded per form (:data:`CONFORMERS`)
    conformers: int = CONFORMERS
    #: most forms measured (:data:`LIMIT`)
    limit: int = LIMIT

    def options(self) -> run.Options:
        return run.Options(method=run.GFN2, solvent=self.solvent, level=self.level)


@dataclass(frozen=True)
class Form:
    """One tautomer, relaxed, with where it came out.

    *mol* is the form at its best GFN2 minimum, hydrogens explicit, so it can be written into a
    column and fed to anything else. *hartree* is that minimum as xtb printed it, *delta* is
    kcal/mol above the lowest form, and *population* its Boltzmann share at 298.15 K.
    """

    mol: Chem.Mol
    smiles: str
    hartree: float
    delta: float
    population: float
    #: conformers of this form that xtb relaxed, of the ones embedded
    relaxed: int
    #: whether this is the form the molecule arrived as
    as_drawn: bool = False


@dataclass
class Tautomers:
    """What GFN2 made of one molecule's tautomers, lowest first.

    *forms* is empty when nothing could be measured. The counts are what a caller says out loud,
    because each of them means the answer is not quite what it looks like.
    """

    forms: list[Form] = field(default_factory=list)
    #: forms enumerated before :attr:`TautomerSettings.limit` was applied
    enumerated: int = 0
    #: forms past the limit, not measured
    skipped: int = 0
    #: forms xtb could not do honestly: the form's SMILES, and what it was turned down for
    refused: list[tuple[str, str]] = field(default_factory=list)

    @property
    def best(self) -> Form | None:
        """The lowest form, whether or not it is far enough below the next to be believed."""
        return self.forms[0] if self.forms else None

    @property
    def gap(self) -> float:
        """kcal/mol between the two lowest forms; NaN with fewer than two.

        Infinity would be wrong for one form: a molecule with a single tautomer has no gap to
        report, which is not the same as an infinitely safe one.
        """
        return self.forms[1].delta if len(self.forms) > 1 else math.nan

    @property
    def told_apart(self) -> bool:
        """Whether the lowest form is clear of the next by more than the method's own error.

        True for a single form: there is nothing it could be confused with.
        """
        if not self.forms:
            return False
        return len(self.forms) == 1 or self.gap > NEAR_TIE_KCAL

    @property
    def dominant(self) -> Form | None:
        """The form the molecule is in, or None when chemsuite cannot tell.

        None on a near-tie **by design**: see :data:`NEAR_TIE_KCAL`. A caller that wants the
        lowest form regardless — a review measuring how often the tie is called correctly — asks
        for :attr:`best`.
        """
        return self.forms[0] if self.told_apart else None

    @property
    def reordered(self) -> bool:
        """Whether GFN2 put a different form first than the one the molecule arrived as.

        The question the tool exists to ask, as :attr:`.ensemble.Ranked.reordered` is for
        conformers. False when the drawn form could not be measured at all, which is counted in
        :attr:`refused` instead.
        """
        best = self.best
        return best is not None and not best.as_drawn


def forms_of(mol: Chem.Mol, limit: int = LIMIT) -> tuple[list[str], int]:
    """*mol*'s tautomers at its own net charge, the form it arrived as first, and how many were
    enumerated in all.

    Two enumerators, deduplicated by canonical SMILES, because neither alone is enough:

    * :mod:`chemsuite.chem.ionization.unipka.microstates` moves protons between the acid and base
      sites its templates name, which is where the pKa model's own microstates come from. Held to
      the input's charge, those are tautomers.
    * RDKit's ``TautomerEnumerator`` walks its own transform set, which catches the keto–enol and
      imine–enamine forms the protonation templates do not.

    The pairing is not new: ``docs/UNIPKA_PLAN.md`` already scores RDKit's tautomers of the best
    microstate with the model. **The drawn form is first** in the list whether or not either
    enumerator produced it, so a caller can tell a re-ranking from an agreement.
    """
    from chemsuite.chem.ionization.unipka import microstates

    with rdBase.BlockLogs():
        heavy = Chem.RemoveHs(Chem.Mol(mol))
        drawn = Chem.MolToSmiles(heavy)
        charge = Chem.GetFormalCharge(heavy)
        found = {drawn: None}
        try:
            # one charge either way, though only this one is kept: the enumerator moves a proton
            # by taking it off and putting it back, so held to one charge it never takes a step
            pools = microstates.ensemble(heavy, charge - 1, charge + 1)
            for state in pools.get(charge, ()):
                found.setdefault(state.smiles, None)
        except (ValueError, RuntimeError, KeyError, IndexError) as err:
            log.info("no protonation microstates for %s: %s", drawn, err)
        try:
            for form in rdMolStandardize.TautomerEnumerator().Enumerate(heavy):
                found.setdefault(Chem.MolToSmiles(form), None)
        except (ValueError, RuntimeError) as err:
            log.info("no RDKit tautomers for %s: %s", drawn, err)
    every = [smiles for smiles in found if Chem.MolFromSmiles(smiles) is not None]
    return every[: max(1, limit)], len(every)


def of(
    mol: Chem.Mol,
    program: Program,
    settings: TautomerSettings | None = None,
    cancel: CancelToken | None = None,
) -> Tautomers:
    """Rank *mol*'s tautomers by GFN2, lowest first.

    Each form is embedded, relaxed conformer by conformer, and kept at its lowest minimum; a form
    xtb could not do honestly — an element without parameters, a relaxation that did not
    converge, a geometry that came back as another molecule (:mod:`.intact`) — is refused by name
    and counted rather than quietly left out of the ranking.
    """
    asked = settings or TautomerSettings()
    options = asked.options()
    every, enumerated = forms_of(mol, asked.limit)
    found = Tautomers(enumerated=enumerated, skipped=max(0, enumerated - len(every)))
    drawn = every[0] if every else ""
    measured: list[tuple[float, str, Chem.Mol, int]] = []
    for smiles in every:
        try:
            energy, relaxed, count = _lowest(smiles, program, options, asked, cancel)
        except QmError as refused:
            log.info("no GFN2 energy for tautomer %s: %s", smiles, refused)
            found.refused.append((smiles, str(refused)))
            continue
        measured.append((energy, smiles, relaxed, count))
    if not measured:
        return found
    measured.sort(key=lambda item: item[0])
    lowest = measured[0][0]
    deltas = [(energy - lowest) * run.HARTREE_KCAL for energy, _s, _m, _c in measured]
    shares = populations(deltas)
    found.forms = [
        Form(
            mol=relaxed,
            smiles=smiles,
            hartree=energy,
            delta=delta,
            population=share,
            relaxed=count,
            as_drawn=smiles == drawn,
        )
        for (energy, smiles, relaxed, count), delta, share in zip(
            measured, deltas, shares, strict=True
        )
    ]
    return found


def populations(deltas: Sequence[float]) -> list[float]:
    """The Boltzmann share of each form at 298.15 K, from kcal/mol above the lowest.

    They sum to one. The shift by the lowest energy is what keeps the exponential from
    overflowing, and cancels in the ratio.
    """
    if not deltas:
        return []
    weights = np.exp(-np.asarray(deltas, dtype=np.float64) / KT_KCAL)
    total = float(weights.sum())
    if not total or not math.isfinite(total):  # every form beyond the exponential's reach
        return [1.0 if k == 0 else 0.0 for k in range(len(deltas))]
    return [float(weight / total) for weight in weights]


def _lowest(
    smiles: str,
    program: Program,
    options: run.Options,
    settings: TautomerSettings,
    cancel: CancelToken | None,
) -> tuple[float, Chem.Mol, int]:
    """One form's best GFN2 minimum: its energy, the molecule at it, and conformers relaxed.

    Raises :class:`.QmError` when no conformer of the form could be relaxed, carrying the reason
    the last one was turned down — the caller counts that as a refusal of the form.
    """
    from chemsuite.chem.conformers.etkdg import ConformerSettings, generate

    built = Chem.MolFromSmiles(smiles)
    if built is None:
        raise QmError("chemsuite could not read this tautomer back as a molecule.")
    ensemble = generate(
        built,
        ConformerSettings(
            count=max(1, settings.conformers),
            energy_window=WINDOW_KCAL,
            method="etkdg",
        ),
    )
    if ensemble.mol is None:
        raise QmError(f"this tautomer could not be built in 3D ({ensemble.error}).")
    best: tuple[float, Chem.Mol] | None = None
    relaxed = 0
    last = ""
    for conformer in ensemble.mol.GetConformers():
        try:
            result, moved = run.optimize(
                ensemble.mol, program, options, cancel, conformer=conformer.GetId()
            )
        except QmError as refused:
            last = str(refused)
            continue
        relaxed += 1
        if best is None or result.energy < best[0]:
            # only this conformer of *moved* holds a GFN2 minimum: the others are where the force
            # field left them. Keeping them would attach one energy to several geometries, the
            # mismatch :mod:`.ensemble` is careful never to make, so the form is trimmed to the
            # one geometry its energy belongs to.
            best = (result.energy, _only(moved, conformer.GetId()))
    if best is None:
        raise QmError(last or "xtb would not relax any conformer of this tautomer.")
    return best[0], best[1], relaxed


def _only(mol: Chem.Mol, keep: int) -> Chem.Mol:
    """*mol* carrying the conformer *keep* alone, numbered zero."""
    from .ensemble import rebuilt

    return rebuilt(mol, [mol.GetConformer(keep)])


@dataclass
class TautomerResults:
    """Per cell, in the order the cells were given.

    The structure columns hold ``b""`` where there is nothing to write, and *gap* is NaN where
    there was no second form to measure one against.
    """

    #: the dominant form as the table stores it; ``b""`` where chemsuite could not tell, which is
    #: the near-tie and is counted in *uncertain*
    blobs: list[bytes] = field(default_factory=list)
    #: the text each dominant cell shows
    displays: list[str] = field(default_factory=list)
    #: kcal/mol between the two lowest forms, NaN where there are not two
    gap: list[float] = field(default_factory=list)
    #: the dominant form's Boltzmann share, NaN where there is no dominant form
    population: list[float] = field(default_factory=list)
    #: forms measured for the row
    counted: list[float] = field(default_factory=list)
    #: cells that held no molecule chemsuite could read
    unreadable: int = 0
    #: rows whose two lowest forms were inside :data:`NEAR_TIE_KCAL` of each other
    uncertain: int = 0
    #: rows where GFN2 put a form other than the drawn one first
    reordered: int = 0
    #: rows with forms past the limit, which were not measured
    over_limit: int = 0
    #: rows with at least one form xtb could not do: the row, and the first reason
    refused: list[tuple[int, str]] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.blobs)

    @property
    def answered(self) -> int:
        return sum(1 for blob in self.blobs if blob)


def cells(
    cells: Sequence[Cell],
    program: Program,
    settings: TautomerSettings | None = None,
    *,
    workers: int | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> TautomerResults:
    """Rank every cell's tautomers, in order.

    With *cancel*, raises :class:`~chemsuite.core.jobs.Canceled` whose ``partial`` holds the rows
    already finished, or None if none were — what every per-row tool in the suite does, so a
    chemist who stops a long run keeps what it had worked out. A row here is a form's conformers
    times its forms, so it is many xtb runs; the threads bound how many run at once, each pinned
    to one thread of its own (gate 4), exactly as :mod:`.batch` runs a column of strains.
    """
    from chemsuite.core.mols import mol_to_blob, smiles_of

    asked = settings or TautomerSettings()
    results = TautomerResults()
    total = len(cells)
    if not total:
        return results
    counted, lock = [0], threading.Lock()

    def one(index: int) -> Tautomers | None:
        with rdBase.BlockLogs():
            mol = mol_of(cells[index])
            if mol is None:
                return None
            return of(mol, program, asked, cancel)

    def tick(_result) -> None:
        with lock:
            counted[0] += 1
            if progress is not None:
                progress(counted[0], total)

    with ThreadPoolExecutor(max(1, workers if workers is not None else child_workers())) as pool:
        found = ordered_map(one, range(total), pool, cancel=cancel, finished=tick)
        try:
            for ranked in found:
                _collect(results, ranked, mol_to_blob, smiles_of)
        except Canceled as stop:
            raise Canceled(results if len(results) else None) from stop
    return results


def _collect(results: TautomerResults, ranked: Tautomers | None, to_blob, to_text) -> None:
    """Write one cell's answer into *results*, counting what the columns will not show."""
    row = len(results)
    if ranked is None:
        results.unreadable += 1
        _blank(results, math.nan, 0.0)
        return
    dominant = ranked.dominant
    if dominant is None:
        # the structure and the share are empty, and the gap is still reported, because a
        # near-tie's gap is the number that explains the blank
        _blank(results, ranked.gap, float(len(ranked.forms)))
        if ranked.forms:
            results.uncertain += 1
    else:
        with rdBase.BlockLogs():
            results.blobs.append(to_blob(dominant.mol))
            results.displays.append(to_text(Chem.RemoveHs(dominant.mol)))
        results.population.append(dominant.population)
        results.gap.append(ranked.gap)
        results.counted.append(float(len(ranked.forms)))
    results.reordered += ranked.reordered
    results.over_limit += bool(ranked.skipped)
    if ranked.refused:
        results.refused.append((row, ranked.refused[0][1]))


def _blank(results: TautomerResults, gap: float, counted: float) -> None:
    """A row with no dominant form to write, every column still the same length."""
    results.blobs.append(b"")
    results.displays.append("")
    results.population.append(math.nan)
    results.gap.append(gap)
    results.counted.append(counted)
