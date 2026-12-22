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
"""Superpose Proteins…: move proteins onto a reference by their sequences, in one undo step.

Each mobile chain is aligned to the reference chain (free end gaps) and its Cα fitted onto the
reference's (:mod:`chemsuite.apps.viewer.align.superpose`), on the whole chain or on a pocket.
One edit then moves every mobile protein, its docking runs, and the 3D ligands of the rows
linked to it, so one Undo puts everything back. The alignment each fit used is kept with the
document (the Sequence window can show it).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from chemsuite.apps.viewer.align import superpose as fitting
from chemsuite.apps.viewer.align.model import PAIRWISE, AlignedRow, Alignment
from chemsuite.apps.viewer.structure.model import AMINO, Structure
from chemsuite.apps.viewer.structure.sequence import ChainSequence, chain_sequences
from chemsuite.apps.viewer.workspace.superpose import move_ops
from chemsuite.bridge.protocols import MoveLinked

from ..context import ViewerContext

WHOLE, POCKET = "whole", "pocket"


@dataclass(frozen=True)
class Mobile:
    protein: str
    chain: str  # its label


@dataclass(frozen=True)
class Outcome:
    mobile: Mobile
    fit: fitting.Fit | None
    alignment: Alignment | None
    error: str = ""


def protein_chains(structure: Structure) -> list[tuple[str, ChainSequence]]:
    """The amino-acid chains with at least three modelled residues, by label."""
    out = []
    for chain in chain_sequences(structure):
        modelled = chain.residue_at[chain.residue_at >= 0]
        if len(modelled) < fitting.MIN_PAIRS:
            continue
        if not (structure.res_kind[modelled] == AMINO).any():
            continue
        out.append((structure.chain_label(chain.chain), chain))
    return out


def chain_named(structure: Structure, label: str) -> ChainSequence | None:
    return next((c for name, c in protein_chains(structure) if name == label), None)


def fit_all(
    reference: Structure, reference_label: str, ref_id: str,
    mobiles: list[tuple[Mobile, Structure]], scope: np.ndarray | None,
    cutoff: float, cycles: int, model: int = 0,
) -> list[Outcome]:  # fmt: skip
    """Each mobile chain's fit onto the reference chain (no Qt, no table: run in a job)."""
    ref_chain = chain_named(reference, reference_label)
    out = []
    for mobile, structure in mobiles:
        chain = chain_named(structure, mobile.chain)
        if ref_chain is None or chain is None:
            out.append(Outcome(mobile, None, None, "the chain is gone"))
            continue
        try:
            fit, pair = fitting.superpose_chains(reference, ref_chain, structure, chain,
                                                 scope=scope, cutoff=cutoff, cycles=cycles,
                                                 model=model)  # fmt: skip
        except ValueError as err:
            out.append(Outcome(mobile, None, None, str(err)))
            continue
        rows = (AlignedRow(ref_id, reference_label, pair.a.astype(np.int32), ref_chain.letters),
                AlignedRow(mobile.protein, mobile.chain, pair.b.astype(np.int32),
                           chain.letters))  # fmt: skip
        parameters = {"mode": "ends-free", "matrix": "BLOSUM62", "superposed": True}
        out.append(Outcome(mobile, fit, Alignment(rows, PAIRWISE, parameters)))
    return out


def apply(ctx: ViewerContext, reference_name: str, outcomes: list[Outcome]) -> str:
    """Move every fitted protein, its runs and its rows as one edit; keep the alignments.
    Returns the message to show."""
    from ..tool import macromolecule_workspace

    workspace = macromolecule_workspace(ctx)
    done: list[tuple[Mobile, fitting.Fit, Alignment]] = [
        (o.mobile, o.fit, o.alignment)
        for o in outcomes
        if o.fit is not None and o.alignment is not None
    ]
    ops: list = []
    for mobile, fit, _ in done:
        ops += move_ops(workspace, mobile.protein, fit.transform)
    names = ", ".join(_name(ctx, m.protein) for m, _, _ in done)
    label = f"Superpose {names} onto {reference_name}"
    ctx.edit(label, ops, rows=MoveLinked(tuple((m.protein, f.transform) for m, f, _ in done)))
    said = []
    for mobile, fit, alignment in done:
        name = _name(ctx, mobile.protein)
        workspace.alignments.add(Alignment(alignment.rows, PAIRWISE, alignment.parameters,
                                           f"{name} onto {reference_name}"))  # fmt: skip
        said.append(f"{name}: RMSD {fit.rmsd:.2f} Å over {fit.used} of {fit.total} Cα")
    said += [f"{_name(ctx, o.mobile.protein)}: {o.error}" for o in outcomes if o.fit is None]
    return "; ".join(said)


def _name(ctx: ViewerContext, protein: str) -> str:
    asset = ctx.store.assets.get(protein)
    return asset.name if asset is not None else protein
