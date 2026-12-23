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
(:func:`chemsuite.apps.viewer.simulate.runner.Simulator.gbsa`). A pose the force field cannot
cover is counted as failed and the rest are still scored — one unparameterizable ligand in a set
must not lose the others.

**The number replaces the affinity in the run's poses**, where the panel already shows a
kcal/mol score, and the run's label says what made it. It is a ΔE, not a ΔG
(:data:`~chemsuite.apps.viewer.simulate.gbsa.LABEL`).
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from rdkit import Chem

from chemsuite.apps.viewer.simulate import build, runner
from chemsuite.apps.viewer.simulate import gbsa as engine
from chemsuite.apps.viewer.simulate.spec import ForceFieldSpec
from chemsuite.apps.viewer.structure import edit, parts, store
from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.apps.viewer.workspace.poses import MMGBSA, RESCORED, DockedPoses, Pose
from chemsuite.apps.viewer.workspace.prepared import PreparedRecord
from chemsuite.core.jobs import CancelToken
from chemsuite.core.wording import plural

from ..context import ViewerContext
from ..md.minimize import ready, simulator
from ..window import macromolecule_workspace, say
from . import dock

log = logging.getLogger(__name__)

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


def problem(ctx: ViewerContext, protein: str) -> str:
    """Why MM/GBSA cannot score poses of *protein*, or ``""``.

    The same three questions minimization asks — is there an OpenMM environment, is the protein
    prepared, is it still the structure that was prepared — because MM/GBSA builds exactly the
    same system.
    """
    if why := ready():
        return why
    asset = ctx.store.assets.get(protein)
    if asset is None:
        return "There is no such protein"
    record = macromolecule_workspace(ctx).prepared(protein)
    if record is None:
        return f"Prepare {protein} first: MM/GBSA needs a force field over the whole complex"
    s = store.as_structure(asset.payload)
    if not record.matches(s):
        return f"{protein} was edited after it was prepared: prepare it again"
    return parts.left_out_problem(asset.meta, s, protein)


def ligand_of(pose: Pose) -> Chem.Mol:
    """*pose*'s molecule, with the hydrogens docking gave it.

    Read with its hydrogens kept (docking puts them back, ``dock.pdbqt``), because a force
    field needs every one of them, and kekulized, because a structure stores whole bond
    orders and has nowhere to put an aromatic one.
    """
    mol = Chem.MolFromMolBlock(pose.molblock, removeHs=False)
    if mol is None or not mol.GetNumAtoms():
        raise PoseError(f"{pose.ligand}: its pose could not be read")
    if mol.GetNumConformers() == 0:
        raise PoseError(f"{pose.ligand}: its pose has no coordinates")
    if any(atom.GetTotalNumHs() for atom in mol.GetAtoms()):
        raise PoseError(f"{pose.ligand}: its pose is missing hydrogens")
    Chem.Kekulize(mol, clearAromaticFlags=True)
    return mol


def atom_names(mol: Chem.Mol) -> list[str]:
    """A name per atom, unique in the residue, as a deposited heteroatom residue names its
    own (``C1``, ``C2``, ``N1``)."""
    counts: dict[str, int] = {}
    names = []
    for atom in mol.GetAtoms():
        symbol = atom.GetSymbol().upper()
        counts[symbol] = counts.get(symbol, 0) + 1
        names.append(f"{symbol}{counts[symbol]}")
    return names


@dataclass(frozen=True)
class PosedComplex:
    """A pose put back into the prepared protein, ready to be built."""

    structure: Structure
    #: the ligand's residue index in :attr:`structure` (its last)
    residue: int
    #: the ligand as SMILES in the form the pose holds it, hydrogens as counts and the formal
    #: charges the pose carries. The builder reads a ligand's bond orders by fitting a template
    #: onto its heavy-atom graph (``chem.ligands.to_mol``) and refuses a guess from the
    #: geometry, so the pose's own molecule is what it is given.
    smiles: str


def complex_of(s: Structure, pose: Pose) -> PosedComplex:
    """*s* with *pose*'s ligand added as a residue.

    The ligand goes at the end of the last chain, which is where a heteroatom residue sits in a
    deposited structure. Its bonds go in because every hydrogen must be bonded to the heavy atom
    it belongs to for the ligand to read as a molecule at all, and its formal charges because
    they are the protomer that was docked: a carboxylate scored as a neutral acid is a different
    molecule.
    """
    mol = ligand_of(pose)
    xyz = np.array(mol.GetConformer().GetPositions(), dtype=np.float32)
    elements = np.array([atom.GetAtomicNum() for atom in mol.GetAtoms()], dtype=np.int32)
    n = s.n_atoms
    bonds, orders = [], []
    for bond in mol.GetBonds():
        kind = BOND_ORDERS.get(bond.GetBondType())
        if kind is None:
            raise PoseError(f"{pose.ligand}: it has a bond no force field reads")
        bonds.append([n + bond.GetBeginAtomIdx(), n + bond.GetEndAtomIdx()])
        orders.append(kind)
    seq = int(s.res_seq.max()) + 1 if s.n_residues else 1
    made = edit.insert_residue(
        s,
        at=s.n_residues,
        chain=s.n_chains - 1,
        name=LIGAND_NAME,
        seq=seq,
        names=np.array(atom_names(mol), dtype=object),
        elements=elements,
        xyz=xyz,
        bonds=np.array(bonds, dtype=np.int64) if bonds else None,
        order=np.array(orders, dtype=np.int8) if orders else None,
        polymer=False,  # a ligand at the end of a chain of protein is still a ligand
    )
    charges = [atom.GetFormalCharge() for atom in mol.GetAtoms()]
    for charge in sorted(set(charges) - {0}):
        mask = np.zeros(made.n_atoms, dtype=bool)
        mask[[n + i for i, each in enumerate(charges) if each == charge]] = True
        made = edit.set_charge(made, mask, charge)
    bare = Chem.RemoveHs(Chem.Mol(mol))
    return PosedComplex(made, made.n_residues - 1, Chem.MolToSmiles(bare))


def graph_key(mol: Chem.Mol) -> tuple:
    """What makes two poses the same molecule in the same atom order: their elements, formal
    charges and bonds as the molblock lists them.

    The charge model is a graph model (``openff-gnn-am1bcc``), so two poses of one ligand have
    the same partial charges and the second pose need not pay for them again. The key is the
    order as well as the graph, because the charges are handed back atom by atom.
    """
    atoms = tuple(
        (atom.GetAtomicNum(), atom.GetFormalCharge(), atom.GetTotalNumHs())
        for atom in mol.GetAtoms()
    )
    bonds = tuple(
        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), BOND_ORDERS.get(bond.GetBondType(), 0))
        for bond in mol.GetBonds()
    )
    return atoms, bonds


def score_pose(
    worker: runner.Simulator,
    s: Structure,
    record: PreparedRecord,
    pose: Pose,
    forcefield: ForceFieldSpec,
    protocol: engine.GbsaSpec | None = None,
    platform: str = "",
    charges: dict[tuple, tuple[tuple[float, ...], str]] | None = None,
    cancel: CancelToken | None = None,
) -> engine.GbsaResult:
    """One pose scored in the prepared protein *s*.

    *charges* carries the partial charges already computed this run, by :func:`graph_key`, so
    that the nine poses of one ligand ask the charge model once.
    """
    posed = complex_of(s, pose)
    whole = posed.structure
    system = build.system_spec(whole, record.states_on(whole), {posed.residue: posed.smiles},
                               cancel=cancel)  # fmt: skip
    key = graph_key(ligand_of(pose))
    known = charges.get(key) if charges is not None else None
    if known is not None:
        system = system.with_charges(posed.residue, known[0], known[1])
    system = worker.charges(system, forcefield, cancel=cancel)
    if charges is not None and known is None:
        for molecule in system.molecules:
            if molecule.residue == posed.residue and molecule.charges:
                charges[key] = (molecule.charges, molecule.charge_model)
    xyz = build.positions(whole, system)
    return worker.gbsa(system, forcefield, xyz, posed.residue, protocol,
                       platform=platform, cancel=cancel)  # fmt: skip


def pose_terms(result: engine.GbsaResult) -> tuple[tuple[str, float], ...]:
    """*result*'s four terms as the panel shows them, in the order they are reported."""
    delta = result.delta
    return (("vdW", delta.vdw), ("Elec", delta.elec), ("GB", delta.gb), ("SA", delta.sa))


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
            pose_terms(score),
            score.note,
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
    ctx: ViewerContext,
    protein: str,
    poses: Sequence[Pose],
    protocol: engine.GbsaSpec | None = None,
    platform: str = "",
):
    """Score the poses kept with *protein* by MM/GBSA, as a job; None when there are none, or
    when the protein is no longer one MM/GBSA can score (:func:`problem`)."""
    if not poses or problem(ctx, protein):
        return None
    workspace = macromolecule_workspace(ctx)
    record = workspace.prepared(protein)
    asset = ctx.store.assets.get(protein)
    if record is None or asset is None:
        return None
    whole = store.as_structure(asset.payload)
    s = parts.included(whole, parts.excluded(asset.meta, whole))
    if s.n_models > 1:  # one pose, one geometry: the model the preparation was read from
        s = s.with_coords(s.coords[0])
    kept = list(poses)
    forcefield = ForceFieldSpec()

    def work(job) -> DockedPoses:
        worker = simulator()
        charges: dict[tuple, tuple[tuple[float, ...], str]] = {}
        scores: list[engine.GbsaResult | None] = []
        try:
            for i, pose in enumerate(kept):
                job.report(i, len(kept))
                try:
                    scores.append(score_pose(worker, s, record, pose, forcefield, protocol,
                                             platform, charges, job.cancel_token))  # fmt: skip
                except (PoseError, build.BuildError, runner.SimulateError, engine.GbsaError):
                    log.exception("MM/GBSA could not score %s", pose.ligand)
                    scores.append(None)
        finally:
            worker.close()
        return scored_poses(protein, kept, scores)

    def done(run: DockedPoses) -> None:
        if protein not in ctx.store.assets:
            say(ctx, f"{protein} is no longer in this document")
            return
        dock.show_poses(ctx, run)
        scored = len(run.poses)
        failed = f", {run.failed} that could not be scored" if run.failed else ""
        say(ctx, f"{plural(scored, 'pose')} scored with MM/GBSA{failed}")

    return ctx.run(f"Scoring {len(kept):,} poses with MM/GBSA…", work, done)
