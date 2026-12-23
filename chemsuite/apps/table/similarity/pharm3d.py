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

"""Screening a table's rows against a 3D pharmacophore (H9, docs/PHARMACOPHORE_PLAN.md).

A row is scored by aligning its conformers' features onto the hypothesis
(:mod:`chemsuite.chem.pharmacophore`): the score is the best conformer's fit, with how many
features it met and how far they sat from where the hypothesis wants them. Stored 3D conformers
are used as they are; a row that has only 2D gets conformers generated, as the 3D similarity
methods do (:mod:`.shape3d`).

A pharmacophore is **not** a reference molecule, so none of :mod:`.model`'s references, fusion or
nearest-reference machinery applies and nothing here touches it: one hypothesis, one score column
per run. What is shared with Superpose and the 3D methods is how the aligned pose is written — a
structure naming the asset it was fitted to — so the Browser and the document treat a
pharmacophore pose exactly as they treat a superposed row.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterator, Sequence
from concurrent.futures import Executor
from dataclasses import dataclass

import numpy as np
from rdkit import Chem, rdBase

from chemsuite.apps.table.analysis.fingerprints import Cell
from chemsuite.apps.table.superpose import model as sp
from chemsuite.apps.table.superpose.run import mol_of_cell, probe_of
from chemsuite.chem.conformers.energies import delta_of
from chemsuite.chem.pharmacophore import match as matching
from chemsuite.chem.pharmacophore import perceive
from chemsuite.chem.pharmacophore.model import Hypothesis
from chemsuite.core.jobs import Cancelled, CancelToken
from chemsuite.core.jobs.parallel import ordered_map
from chemsuite.core.mols import smiles_of

NAN = float("nan")

#: the asset kind a screened document keeps its hypothesis under
PHARMACOPHORE_KIND = "pharmacophore"

#: the columns a screen writes
SCORE_COLUMN = "Pharmacophore Fit"
MATCHED_COLUMN = "Features Matched"
RMSD_COLUMN = "Pharmacophore RMSD (Å)"

#: rows per worker task: a row costs its conformers and a match for each of them
CHUNK_ROWS = 4


@dataclass(frozen=True)
class Settings:
    """How a screen runs. *conformers* are generated for a row that has only 2D; *guesses* is how
    many seed alignments the matcher tries a conformer (:data:`~chemsuite.chem.pharmacophore.match.GUESSES`,
    G3PS's "Fast")."""  # noqa: E501

    conformers: int = 30
    guesses: int = matching.GUESSES

    def __post_init__(self) -> None:
        if self.conformers < 1:
            raise ValueError("conformers must be at least 1")
        if self.guesses < 1:
            raise ValueError("the matcher needs at least one guess")


#: the settings a screen runs with when none are named
DEFAULTS = Settings()


#: a row's aligned pose: the structure (naming the hypothesis asset), the SMILES it shows, and
#: the conformer's energy above its ensemble's lowest (NaN where unknown)
Pose = tuple[bytes, str, float]


@dataclass(frozen=True)
class Hit:
    """What one row made of the hypothesis: NaN scores where it did not match, or could not be
    read or embedded in 3D."""

    score: float = NAN
    matched: float = NAN
    rmsd: float = NAN
    pose: Pose | None = None

    @property
    def matched_any(self) -> bool:
        return not math.isnan(self.score)


def check_hypothesis(hypothesis: Hypothesis) -> None:
    """Raise :class:`ValueError` unless *hypothesis* can be screened with (the dialog shows the
    message as the problem that blocks it)."""
    if not hypothesis.enabled:
        raise ValueError("the pharmacophore has no features to match: enable at least one")
    if len(hypothesis.enabled) < 3:
        raise ValueError(
            "a pharmacophore needs three features to place a molecule in 3D; this one has "
            f"{len(hypothesis.enabled)}"
        )


def score_chunk(
    args: tuple[Hypothesis, Settings, Sequence[Cell], str | None],
) -> list[Hit]:
    """Each cell's best conformer against the hypothesis (a picklable worker entry point).

    *args* is ``(hypothesis, settings, cells, asset id)``. With an asset id, each hit carries its
    aligned pose, the structure naming that asset so the Browser can draw the two together;
    without one, no pose is built.
    """
    hypothesis, settings, cells, asset_id = args
    out: list[Hit] = []
    with rdBase.BlockLogs():
        for cell in cells:
            out.append(_screen_one(hypothesis, settings, cell, asset_id))
    return out


def _screen_one(
    hypothesis: Hypothesis, settings: Settings, cell: Cell, asset_id: str | None
) -> Hit:
    mol = mol_of_cell(cell)
    if mol is None:
        return Hit()
    probe = probe_of(mol, sp.Settings(conformers=settings.conformers))
    if probe is None:  # it would not embed in 3D
        return Hit()
    found = matching.best_conformer(hypothesis, probe, settings.guesses)
    if found is None:
        return Hit()
    conformer, match = found
    pose = None
    if asset_id is not None:
        moved = placed(probe, conformer, match)
        pose = (
            sp.blob_with_reference(moved, asset_id),
            smiles_of(Chem.RemoveHs(moved)),
            delta_of(moved),
        )
    return Hit(float(match.score), float(len(match.pairs)), float(match.rmsd), pose)


def placed(probe: Chem.Mol, conformer: int, match: matching.Match) -> Chem.Mol:
    """*probe*'s matching conformer alone, moved onto the hypothesis.

    :func:`~chemsuite.apps.table.superpose.run.placed` does this for a superpose ``Fit``; a
    :class:`~chemsuite.chem.pharmacophore.match.Match` carries its transform the same way, so the
    pose a screen keeps is built the same way too.
    """
    out = Chem.Mol(probe)
    keep = Chem.Conformer(probe.GetConformer(conformer))
    out.RemoveAllConformers()
    keep.SetId(0)
    sp.apply_transform(keep, match.transform)
    out.AddConformer(keep, assignId=False)
    return out


def _chunks(
    hypothesis: Hypothesis,
    settings: Settings,
    cells: Sequence[Cell],
    size: int,
    asset_id: str | None,
) -> Iterator[tuple]:
    for start in range(0, len(cells), size):
        yield hypothesis, settings, list(cells[start : start + size]), asset_id


def score(
    cells: Sequence[Cell],
    hypothesis: Hypothesis,
    settings: Settings = DEFAULTS,
    *,
    asset_id: str | None = None,
    executor: Executor | None = None,
    progress: Callable[[int, int], None] | None = None,
    cancel: CancelToken | None = None,
) -> list[Hit]:
    """Every cell screened against *hypothesis*, in order.

    With *asset_id* each hit keeps its aligned pose, naming that asset. On cancel, raises
    ``Cancelled`` whose partial is the hits of the cells finished so far (the rows a chemist
    already paid for), or None if none were.
    """
    check_hypothesis(hypothesis)
    hits: list[Hit] = []
    done = [0]

    def finished(part: list[Hit]) -> None:
        done[0] += len(part)
        if progress is not None:
            progress(done[0], len(cells))

    chunks = _chunks(hypothesis, settings, cells, CHUNK_ROWS, asset_id)
    try:
        for part in ordered_map(score_chunk, chunks, executor, cancel=cancel, finished=finished):
            hits.extend(part)
    except Cancelled:
        raise Cancelled(hits or None) from None
    return hits


def columns(hits: Sequence[Hit]) -> dict[str, np.ndarray]:
    """The number columns a screen writes: the fit, how many features were met, and the RMSD."""
    return {
        SCORE_COLUMN: np.array([hit.score for hit in hits], dtype=np.float64),
        MATCHED_COLUMN: np.array([hit.matched for hit in hits], dtype=np.float64),
        RMSD_COLUMN: np.array([hit.rmsd for hit in hits], dtype=np.float64),
    }


def would_screen(hypothesis: Hypothesis, cell: Cell) -> bool:
    """Whether *cell* could match at all, from its feature counts alone — the cheap filter a
    library screen keeps (H10) and a quick answer for a table that is mostly misses.

    It never says no to a molecule the matcher would hit
    (:func:`~chemsuite.chem.pharmacophore.match.possible`).
    """
    with rdBase.BlockLogs():
        mol = mol_of_cell(cell)
        if mol is None:
            return False
        return matching.possible(hypothesis, perceive.counts(mol))
