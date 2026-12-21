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

"""Rescoring kept poses with MM/GBSA (``docs/GBSA_PLAN.md``, G2).

Vina's rescore and this one end in the same place — another run in the Poses panel, beside the
one it came from — so this is a third value of a run's ``scoring``, not a panel of its own. What
differs is what it needs: Vina scores a pose against a receptor PDBQT, while MM/GBSA needs a
force field over the whole complex, so the protein must be **prepared** (hydrogens placed, each
titratable residue in a named form) and every pose is put back into that prepared protein as a
residue before it is scored.

Each pose is scored on its own: the complex is built, the ligand's partial charges are computed
once per ligand by the worker's NAGL model, and the three parts are evaluated where they stand
(:func:`chemsuite.macromolecule.simulate.runner.Simulator.gbsa`). A pose the force field cannot
cover is counted as failed and the rest are still scored — one unparameterizable ligand in a set
must not lose the others.

**The number replaces the affinity in the run's poses**, where the panel already shows a
kcal/mol score, and the run's label says what made it. It is a ΔE, not a ΔG
(:data:`~chemsuite.macromolecule.simulate.gbsa.LABEL`).
"""

from __future__ import annotations

import logging
from collections.abc import Sequence

import numpy as np
from rdkit import Chem

from chemsuite.app.document.tools import ToolContext
from chemsuite.core.jobs import CancelToken
from chemsuite.core.mols import mol_from_text
from chemsuite.macromolecule.simulate import build, runner
from chemsuite.macromolecule.simulate import gbsa as engine
from chemsuite.macromolecule.simulate.spec import ForceFieldSpec
from chemsuite.macromolecule.structure import edit, parts, store
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.workspace.poses import RESCORED, DockedPoses, Pose
from chemsuite.macromolecule.workspace.prepared import PreparedRecord

from ..md.minimise import ready, simulator
from ..tool import macromolecule_workspace

log = logging.getLogger(__name__)

#: what a run scored this way is called (``DockedPoses.scoring``). A saved name: it is written
#: into documents, so it keeps its spelling.
MMGBSA = "mmgbsa"
#: the residue a pose is inserted as, when it is put back into the prepared protein
LIGAND_NAME = "LIG"
#: RDKit bond types we keep, by the order the structure stores. An aromatic bond is written as
#: the Kekulé form the molblock already carries, so nothing here sees one.
BOND_ORDERS = {
    Chem.BondType.SINGLE: 1,
    Chem.BondType.DOUBLE: 2,
    Chem.BondType.TRIPLE: 3,
}


class PoseError(ValueError):
    """A pose that cannot be scored; the message says why."""


def problem(ctx: ToolContext, protein: str) -> str:
    """Why MM/GBSA cannot score poses of *protein*, or ``""``.

    The same three questions minimization asks — is there an OpenMM environment, is the protein
    prepared, is it still the structure that was prepared — because MM/GBSA builds exactly the
    same system.
    """
    if why := ready():
        return why
    asset = ctx.table.assets.get(protein)
    if asset is None:
        return "There is no such protein"
    record = macromolecule_workspace(ctx).prepared(protein)
    if record is None:
        return f"Prepare {protein} first: MM/GBSA needs a force field over the whole complex"
    if not record.matches(store.as_structure(asset.payload)):
        return f"{protein} was edited after it was prepared: prepare it again"
    return ""


def ligand_of(pose: Pose) -> Chem.Mol:
    """*pose*'s molecule, with the hydrogens docking gave it."""
    mol = mol_from_text(pose.molblock)
    if mol is None or not mol.GetNumAtoms():
        raise PoseError(f"{pose.ligand}: its pose could not be read")
    if mol.GetNumConformers() == 0:
        raise PoseError(f"{pose.ligand}: its pose has no coordinates")
    return mol


def complex_of(s: Structure, pose: Pose) -> tuple[Structure, int]:
    """*s* with *pose*'s ligand added as a residue: the complex, and that residue's index.

    The ligand goes at the end of the last chain, which is where a heteroatom residue sits in a
    deposited structure, and carries its own bonds and bond orders so that the force field has
    the molecule docking posed rather than a guess from the geometry.
    """
    mol = ligand_of(pose)
    conformer = mol.GetConformer()
    xyz = np.array(conformer.GetPositions(), dtype=np.float32)
    elements = np.array([a.GetAtomicNum() for a in mol.GetAtoms()], dtype=np.int32)
    counts: dict[str, int] = {}
    names = []
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol().upper()
        counts[symbol] = counts.get(symbol, 0) + 1
        names.append(f"{symbol}{counts[symbol]}")
    n = s.n_atoms
    bonds, orders = [], []
    for bond in mol.GetBonds():
        kind = BOND_ORDERS.get(bond.GetBondType())
        if kind is None:
            raise PoseError(f"{pose.ligand}: it has a bond no force field reads")
        bonds.append([n + bond.GetBeginAtomIdx(), n + bond.GetEndAtomIdx()])
        orders.append(kind)
    chain = s.n_chains - 1
    seq = int(s.res_seq.max()) + 1 if s.n_residues else 1
    made = edit.insert_residue(
        s,
        at=s.n_residues,
        chain=chain,
        name=LIGAND_NAME,
        seq=seq,
        names=np.array(names, dtype=object),
        elements=elements,
        xyz=xyz,
        bonds=np.array(bonds, dtype=np.int64) if bonds else None,
        order=np.array(orders, dtype=np.int8) if orders else None,
    )
    return made, made.n_residues - 1


def score_pose(
    worker: runner.Simulator,
    s: Structure,
    record: PreparedRecord,
    pose: Pose,
    forcefield: ForceFieldSpec,
    protocol: engine.GbsaSpec | None = None,
    platform: str = "",
    cancel: CancelToken | None = None,
) -> engine.GbsaResult:
    """One pose scored in the prepared protein *s*."""
    whole, ligand = complex_of(s, pose)
    system = build.system_spec(whole, record.states_on(whole), cancel=cancel)
    system = worker.charges(system, forcefield, cancel=cancel)
    xyz = build.positions(whole, system)
    return worker.gbsa(system, forcefield, xyz, ligand, protocol,
                       platform=platform, cancel=cancel)  # fmt: skip


def scored_poses(
    protein: str,
    poses: Sequence[Pose],
    scores: Sequence[engine.GbsaResult | None],
) -> DockedPoses:
    """The run the document keeps: every pose that scored, its ΔE where its affinity was.

    The poses are ranked by ΔE, best first, because the rank a chemist reads off the panel
    should be the rank of the number the panel is showing.
    """
    kept = [(pose, score) for pose, score in zip(poses, scores, strict=True) if score is not None]
    kept.sort(key=lambda each: each[1].total)
    rescored = tuple(
        Pose(
            pose.ligand,
            rank,
            score.total,
            pose.rmsd_lb,
            pose.rmsd_ub,
            pose.molblock,
            pose.sidechains,
        )  # fmt: skip
        for rank, (pose, score) in enumerate(kept, start=1)
    )
    return DockedPoses(
        protein,
        rescored,
        RESCORED,
        failed=sum(1 for score in scores if score is None),
        scoring=MMGBSA,
    )


def rescore_kept(
    ctx: ToolContext,
    protein: str,
    poses: Sequence[Pose],
    protocol: engine.GbsaSpec | None = None,
    platform: str = "",
):
    """Score the poses kept with *protein* by MM/GBSA, as a job; None when there are none."""
    if not poses:
        return None
    workspace = macromolecule_workspace(ctx)
    record = workspace.prepared(protein)
    asset = ctx.table.assets.get(protein)
    if record is None or asset is None:
        return None
    s = parts.included(
        store.as_structure(asset.payload),
        parts.excluded(asset.meta, store.as_structure(asset.payload)),
    )
    kept = list(poses)
    forcefield = ForceFieldSpec()

    def work(job) -> DockedPoses:
        worker = simulator()
        scores: list[engine.GbsaResult | None] = []
        try:
            for i, pose in enumerate(kept):
                job.progress(i, len(kept))
                try:
                    scores.append(score_pose(worker, s, record, pose, forcefield, protocol,
                                             platform, job.cancel))  # fmt: skip
                except (PoseError, build.BuildError, runner.SimulateError, engine.GbsaError):
                    log.exception("MM/GBSA could not score %s", pose.ligand)
                    scores.append(None)
        finally:
            worker.close()
        return scored_poses(protein, kept, scores)

    def done(run: DockedPoses) -> None:
        workspace.add_poses(run)

    return ctx.run(work, done, label=f"Scoring {len(kept):,} poses with MM/GBSA…")
