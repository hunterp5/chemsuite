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
reference's (:mod:`chemsuite.macromolecule.align.superpose`), on the whole chain or on a pocket.
One edit then moves every mobile protein, its docking runs, and the 3D ligands of the rows
linked to it, so one Undo puts everything back. The alignment each fit used is kept with the
document (the Sequence window can show it).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from chemsuite.macromolecule.align import superpose as fitting
from chemsuite.macromolecule.align.model import PAIRWISE, AlignedRow, Alignment
from chemsuite.macromolecule.structure.model import AMINO, Structure
from chemsuite.macromolecule.structure.sequence import ChainSequence, chain_sequences
from chemsuite.macromolecule.workspace.superpose import move_ops

from .host import WorkbenchHost
from .rows import LIGAND_COLUMN, PROTEIN_COLUMN, mol_of

if TYPE_CHECKING:
    from chemsuite.app.document.tools import ToolContext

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


def moved_rows(
    ctx: ToolContext, protein: str, transform: np.ndarray
) -> tuple[list[int], list[bytes]]:
    """The rows of a table document linked to *protein* whose ligand is 3D, and their ligands
    moved (every conformer), as blobs."""
    from chemsuite.core.mols import has_3d, mol_to_blob
    from chemsuite.superpose.model import apply_transform

    table = ctx.table
    if PROTEIN_COLUMN not in table or LIGAND_COLUMN not in table:
        return [], []
    if table.kind(LIGAND_COLUMN) != "structure":
        return [], []
    proteins = [str(v) for v in table.read([PROTEIN_COLUMN])[PROTEIN_COLUMN].tolist()]
    linked = table.oids[np.array([p == protein for p in proteins], bool)]
    oids: list[int] = []
    blobs: list[bytes] = []
    if not len(linked):
        return oids, blobs
    cells = ctx.structure_inputs(LIGAND_COLUMN, linked)
    for oid, given in zip(linked.tolist(), cells, strict=True):
        mol = mol_of(given)
        if mol is None or not has_3d(mol):
            continue
        for conf in mol.GetConformers():
            apply_transform(conf, transform)
        oids.append(int(oid))
        blobs.append(mol_to_blob(mol))
    return oids, blobs


def apply(host: WorkbenchHost, reference_name: str, outcomes: list[Outcome]) -> str:
    """Move every fitted protein, its runs and (in a table document) its rows as one edit;
    keep the alignments. Returns the message to show."""

    workspace = host.workspace()
    done: list[tuple[Mobile, fitting.Fit, Alignment]] = [
        (o.mobile, o.fit, o.alignment)
        for o in outcomes
        if o.fit is not None and o.alignment is not None
    ]
    ops: list = []
    oids: list[int] = []
    blobs: list[bytes] = []
    for mobile, fit, _ in done:
        ops += move_ops(workspace, mobile.protein, fit.transform)
        if host.ctx is not None:
            moved_oids, moved_blobs = moved_rows(host.ctx, mobile.protein, fit.transform)
            oids += moved_oids
            blobs += moved_blobs
    names = ", ".join(_name(host, m.protein) for m, _, _ in done)
    label = f"Superpose {names} onto {reference_name}"
    if ops and oids and host.ctx is not None:
        from chemsuite.core.table.columns import StructureColumn

        ctx = host.ctx
        values = StructureColumn.from_parsed(blobs, ctx.texts(LIGAND_COLUMN, oids))
        ctx.apply_results({LIGAND_COLUMN: (np.array(oids, np.int64), values)}, label=label,
                          overwrite={LIGAND_COLUMN}, extra_ops=ops)  # fmt: skip
    elif ops:
        host.edit(label, ops)
    said = []
    for mobile, fit, alignment in done:
        name = _name(host, mobile.protein)
        workspace.alignments.add(Alignment(alignment.rows, PAIRWISE, alignment.parameters,
                                           f"{name} onto {reference_name}"))  # fmt: skip
        said.append(f"{name}: RMSD {fit.rmsd:.2f} Å over {fit.used} of {fit.total} Cα")
    said += [f"{_name(host, o.mobile.protein)}: {o.error}" for o in outcomes if o.fit is None]
    return "; ".join(said)


def _name(host: WorkbenchHost, protein: str) -> str:
    asset = host.store.assets.get(protein)
    return asset.name if asset is not None else protein
