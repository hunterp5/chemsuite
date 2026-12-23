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
"""PDBQT: the files AutoDock Vina reads and writes, through Meeko.

This is the only module that imports Meeko. :func:`receptor` turns a prepared structure into
the rigid receptor, :func:`ligand` a molecule with 3D coordinates into a flexible ligand, and
:func:`poses` reads Vina's output back as molecules whose bond orders survive (Meeko writes the
ligand's SMILES into the file and reads it back from there).

Meeko types a receptor residue by residue from templates it bundles, and **downloads the
component from the wwPDB for any residue name it does not know**. chemsuite never lets it:
:func:`receptor` keeps only the residues :func:`known_residues` lists, and names the rest in
:attr:`Receptor.dropped`, so the caller can say what was left out. Ligands, additives and
anything unrecognized are no part of a receptor anyway — a ligand is what is being docked.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from functools import cache
from typing import Any

import numpy as np
from rdkit import Chem

from ..ligands import poses as pose_tools
from ..structure import io
from ..structure.model import AMINO, GLYCAN, ION, NUCLEIC, WATER, Structure

#: the residue kinds a receptor is built from; a ligand is docked, not part of the receptor
RECEPTOR_KINDS = (AMINO, NUCLEIC, WATER, ION, GLYCAN)
#: what Meeko raises when it will not have the input (it has no exceptions of its own for
#: molecules: a ligand with no hydrogens or no conformer is a ``ValueError``, a PDBQT it cannot
#: read a ``RuntimeError``), plus what a molecule that breaks its own assumptions reaches us as
MEEKO_ERRORS = (ValueError, KeyError, IndexError, TypeError, AttributeError, RuntimeError)


class PdbqtError(Exception):
    """A structure or molecule Meeko could not turn into PDBQT, or an output it could not read."""


#: residues whose side chain cannot turn: glycine has none, alanine's is one atom, and
#: proline's is part of its ring
RIGID_SIDE_CHAINS = frozenset({"GLY", "ALA", "PRO"})


@dataclass(frozen=True)
class Receptor:
    """The rigid receptor as Vina reads it, with its flexible side chains beside it."""

    pdbqt: str
    #: residue names left out, because Meeko has no template for them
    dropped: tuple[str, ...] = ()
    #: the flexible side chains as their own PDBQT (``--flex``); empty for a rigid receptor
    flexible: str = ""
    #: the residues asked for but left rigid, by label, and why
    not_flexible: tuple[tuple[str, str], ...] = ()


@cache
def known_residues() -> frozenset[str]:
    """Every residue name Meeko can type from the templates it bundles (nothing downloaded)."""
    from meeko import ResidueChemTemplates

    templates = ResidueChemTemplates.create_from_defaults()
    names = {str(name).split("_")[0] for name in templates.residue_templates}
    return frozenset(names | {str(name) for name in templates.ambiguous})


def monomer_key(s: Structure, residue: int) -> str:
    """How Meeko's :class:`Polymer` names *residue*: ``A:797``, the chain and the author
    number with its insertion code."""
    chain = str(s.chain_name[int(s.chain_of[residue])]).strip()
    return f"{chain}:{s.res_seq[residue]}{str(s.icode[residue]).strip()}"


def receptor(
    s: Structure,
    keep: np.ndarray | None = None,
    model: int = 0,
    flexres: Sequence[int] = (),
) -> Receptor:
    """*s* (prepared, with hydrogens) as the receptor Vina reads.

    *keep* is an atom mask narrowing what goes in; of it, the residue kinds in
    :data:`RECEPTOR_KINDS` whose names :func:`known_residues` knows are kept.

    *flexres* are residue indices whose side chains Vina may turn: they are written to
    :attr:`Receptor.flexible` instead of the rigid part, for ``--flex``. A residue that has no
    side chain to turn, or that is not in the written receptor, stays rigid and is named in
    :attr:`Receptor.not_flexible`.
    """
    from meeko import PDBQTWriterLegacy, Polymer, PolymerCreationError, ResidueChemTemplates

    known = known_residues()
    names = [str(n).strip().upper() for n in s.res_name]
    typed = np.isin(s.res_kind, RECEPTOR_KINDS) & np.array([n in known for n in names], bool)
    wanted = np.ones(s.n_residues, bool) if keep is None else _residues_in(s, keep)
    chosen = typed & wanted
    if not chosen.any():
        raise PdbqtError("There is nothing in this protein that Vina can use as a receptor.")
    dropped = {name for name, out in zip(names, wanted & ~typed, strict=True) if out}
    atoms = chosen[s.residue_of]
    if keep is not None:
        atoms = atoms & np.asarray(keep, bool)
    one = s.with_coords(s.xyz(model)) if s.n_models > 1 else s
    try:
        polymer = Polymer.from_pdb_string(
            io.to_text(one, "pdb", keep=atoms), ResidueChemTemplates.create_from_defaults()
        )
        refused = _flexibilize(polymer, one, flexres, chosen)
        rigid, flexible = PDBQTWriterLegacy.write_string_from_polymer(polymer)
    except (PolymerCreationError, ValueError, KeyError, RuntimeError) as err:
        raise PdbqtError(f"Meeko could not type this receptor: {err}") from err
    if not rigid.strip():
        raise PdbqtError("Meeko wrote an empty receptor.")
    missed = set(polymer.monomers) - set(polymer.get_valid_monomers())
    return Receptor(
        rigid, tuple(sorted(dropped | {str(m) for m in missed})), flexible, tuple(refused)
    )


def _flexibilize(
    polymer: Any, s: Structure, flexres: Sequence[int], chosen: np.ndarray
) -> list[tuple[str, str]]:
    """Mark each of *flexres* movable on *polymer*; the ones left rigid, with their reason."""
    from meeko import MoleculePreparation

    if not len(flexres):
        return []
    prep = MoleculePreparation()
    keys = set(polymer.monomers)
    refused: list[tuple[str, str]] = []
    for residue in dict.fromkeys(int(r) for r in flexres):
        label = s.residue_label(residue)
        name = str(s.res_name[residue]).strip().upper()
        if name in RIGID_SIDE_CHAINS:
            refused.append((label, f"{name.title()} has no side chain to turn"))
            continue
        if int(s.res_kind[residue]) != AMINO:
            refused.append((label, "only an amino acid's side chain can turn"))
            continue
        if not chosen[residue]:
            refused.append((label, "it is not part of the receptor"))
            continue
        key = monomer_key(s, residue)
        if key not in keys:
            refused.append((label, "Meeko does not know this residue"))
            continue
        polymer.flexibilize_sidechain(key, prep)
    return refused


def _residues_in(s: Structure, keep: np.ndarray) -> np.ndarray:
    """The residues with at least one atom in the mask *keep*."""
    chosen = np.zeros(s.n_residues, bool)
    chosen[np.unique(s.residue_of[np.asarray(keep, bool)])] = True
    return chosen


def ligand(mol: Chem.Mol) -> str:
    """*mol*, with 3D coordinates, as a flexible ligand (Meeko finds its rotatable bonds)."""
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    posed = pose_tools.pose_of(mol)
    if posed is None:
        raise PdbqtError("A ligand needs 3D coordinates before it can be docked.")
    if not any(atom.GetAtomicNum() == 1 for atom in posed.GetAtoms()):
        posed = Chem.AddHs(posed, addCoords=True)
    try:
        setups = MoleculePreparation().prepare(posed)
    except MEEKO_ERRORS as err:
        raise PdbqtError(f"Meeko could not prepare this ligand: {err}") from err
    if not setups:
        raise PdbqtError("Meeko made nothing of this ligand.")
    text, ok, why = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise PdbqtError(f"Meeko could not write this ligand: {str(why).strip()}")
    return text


#: one flexible side chain's atom, where Vina put it: chain, author number with its insertion
#: code, and the atom's name
SideChainAtom = tuple[str, str, str]


def side_chain_blocks(text: str) -> list[str]:
    """Each pose's flexible side chains as their own PDBQT text, in the poses' order.

    Vina writes the side chains into the same output PDBQT as the ligand, inside
    ``BEGIN_RES``/``END_RES`` blocks. They are kept as text because the text names its own
    atoms, chains and residues, while the molecules Meeko rebuilds from these blocks carry no
    atom names at all — and the names are what matches a side chain back to its structure.
    A pose without any is the empty string, so the list always runs with the poses.
    """
    out = []
    for pose in text.split("MODEL")[1:] if "MODEL" in text else [text]:
        kept: list[str] = []
        inside = False
        for line in pose.splitlines():
            if line.startswith("BEGIN_RES"):
                inside = True
            if inside:
                kept.append(line)
            if line.startswith("END_RES"):
                inside = False
        out.append("\n".join(kept))
    return out


def side_chains(block: str) -> dict[SideChainAtom, np.ndarray]:
    """One pose's side-chain atoms, as :func:`side_chain_blocks` wrote them: where Vina put
    each named atom of each flexible residue."""
    atoms: dict[SideChainAtom, np.ndarray] = {}
    where: tuple[str, str] | None = None
    for line in block.splitlines():
        if line.startswith("BEGIN_RES"):
            parts = line.split()
            where = (parts[2], parts[3]) if len(parts) >= 4 else None
        elif line.startswith("END_RES"):
            where = None
        elif where is not None and line.startswith(("ATOM", "HETATM")):
            try:
                point = np.array(
                    [float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64
                )
            except ValueError as err:
                raise PdbqtError(f"A side chain's coordinates could not be read: {err}") from err
            atoms[(where[0], where[1], line[12:16].strip())] = point
    return atoms


def with_side_chains(
    s: Structure, block: str, model: int = 0
) -> tuple[Structure, np.ndarray, np.ndarray]:
    """*s* with its flexible side chains where this pose put them.

    Returns the structure, the atoms Vina placed, and the atoms left stale: Meeko merges a
    side chain's non-polar hydrogens into their heavy atoms, so Vina never reports where they
    went, and after a side chain turns a couple of Angstrom they no longer belong to it. Their
    positions are genuinely unknown, so the caller hides them rather than drawing them where
    they used to be. The backbone is not stale: it never moves.
    """
    atoms = side_chains(block)
    placed = np.zeros(s.n_atoms, bool)
    if not atoms:
        return s, placed, placed
    where: dict[tuple[str, str], int] = {}
    for residue in range(s.n_residues):
        chain = str(s.chain_name[int(s.chain_of[residue])]).strip()
        where[(chain, f"{s.res_seq[residue]}{str(s.icode[residue]).strip()}")] = residue
    coords = s.coords.copy()
    touched: set[int] = set()
    for (chain, seq, name), point in atoms.items():
        residue = where.get((chain, seq))
        if residue is None:
            continue
        span = s.atoms_of(residue)
        for i in range(span.start, span.stop):
            if str(s.name[i]).strip() == name:
                coords[:, i] = point
                placed[i] = True
                touched.add(residue)
                break
    if not touched:
        return s, placed, np.zeros(s.n_atoms, bool)
    moved_residues = np.isin(s.residue_of, sorted(touched))
    backbone = np.isin(
        np.array([str(n).strip() for n in s.name]), ["N", "CA", "C", "O", "OXT", "H", "HA"]
    )
    stale = moved_residues & ~placed & ~backbone
    return s.with_coords(coords), placed, stale


def poses(text: str) -> list[Chem.Mol]:
    """Vina's output PDBQT as one molecule per pose, bond orders and hydrogens restored, and
    stereo read from the pose's own geometry (a ligand docked with a center or double bond left
    undefined is still one isomer in each pose, as a pose read from a file would say)."""
    from meeko import PDBQTMolecule, RDKitMolCreate

    try:
        parsed = PDBQTMolecule(text, skip_typing=True)
        mols = [m for m in RDKitMolCreate.from_pdbqt_mol(parsed) if m is not None]
    except MEEKO_ERRORS as err:
        raise PdbqtError(f"Could not read the docked poses: {err}") from err
    out = []
    for mol in mols:
        for conformer in mol.GetConformers():
            one = Chem.Mol(mol)
            one.RemoveAllConformers()
            one.AddConformer(Chem.Conformer(conformer), assignId=True)
            Chem.AssignStereochemistryFrom3D(one)
            out.append(one)
    if not out:
        raise PdbqtError("The docking output held no poses.")
    return out
