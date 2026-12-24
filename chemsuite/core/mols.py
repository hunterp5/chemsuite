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

"""Converting between structure text, RDKit molecules and the compact binary the table stores.

The table keeps each structure as RDKit's binary pickle (connection table plus the file's
coordinates, no molecule properties; conformer properties such as a conformer's energy are
kept): about 200–600 bytes, immutable, cheap to send to worker
processes and fast to turn back into a molecule. RDKit's own warnings are silenced here because
a bad cell is reported through the cell's status, not through stderr.
"""

from __future__ import annotations

from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor

#: Exact pickle content, independent of any global RDKit default another module might change.
_PICKLE_FLAGS = Chem.PropertyPickleOptions.NoProps
#: RDKit pickles conformer properties only with the molecule's: used when a conformer has any
_CONFORMER_FLAGS = Chem.PropertyPickleOptions.MolProps


def looks_like_molblock(text: str) -> bool:
    return "\n" in text and "M  END" in text


def mol_from_text(text: str) -> Chem.Mol | None:
    """Parse SMILES, a molfile block or an InChI. None when the text is not a valid structure."""
    # A molfile's first three lines are positional (the title may be empty): only trim the end.
    text = text.rstrip() if looks_like_molblock(text) else text.strip()
    if not text:
        return None
    with rdBase.BlockLogs():
        if looks_like_molblock(text):
            return Chem.MolFromMolBlock(text)
        if text.startswith("InChI="):
            return Chem.MolFromInchi(text)
        return Chem.MolFromSmiles(text)


def mol_to_blob(mol: Chem.Mol) -> bytes:
    """*mol* as the table stores it: no molecule properties (a file's data fields go in their
    own columns), but conformer properties when a conformer has any."""
    if not any(c.GetPropNames() for c in mol.GetConformers()):
        return mol.ToBinary(_PICKLE_FLAGS)
    bare = Chem.Mol(mol)
    for name in bare.GetPropNames(includePrivate=True, includeComputed=True):
        bare.ClearProp(name)
    return bare.ToBinary(_CONFORMER_FLAGS)


def mol_from_blob(blob: bytes) -> Chem.Mol:
    return Chem.Mol(blob)


def smiles_of(mol: Chem.Mol) -> str:
    """Canonical isomeric SMILES ("" if RDKit cannot write one)."""
    with rdBase.BlockLogs():
        try:
            return Chem.MolToSmiles(mol)
        except (RuntimeError, ValueError):
            return ""


def has_3d(mol: Chem.Mol) -> bool:
    """Whether *mol*'s (first) conformer has 3D coordinates."""
    return mol.GetNumConformers() > 0 and mol.GetConformer().Is3D()


def as_read(mol: Chem.Mol | None) -> Chem.Mol | None:
    """A molecule a file reader parsed with its explicit hydrogens, as the table keeps it.

    A 3D structure keeps them: their positions are part of a pose, and 3D descriptors and
    exports need them. Any other loses them, as RDKit's readers do by default, so 2D cells stay
    hydrogen-free. None when the hydrogens cannot be removed (the record does not parse).
    """
    if mol is None or has_3d(mol):
        return mol
    with rdBase.BlockLogs():
        try:
            return Chem.RemoveHs(mol)
        except (RuntimeError, ValueError):
            return None


def without_hydrogens(mol: Chem.Mol) -> Chem.Mol:
    """*mol* without its explicit hydrogens (RDKit's ``RemoveHs``: isotopes and hydrogens that
    define stereo stay); *mol* itself when it has none or they cannot be removed."""
    if not any(atom.GetAtomicNum() == 1 for atom in mol.GetAtoms()):
        return mol
    with rdBase.BlockLogs():
        try:
            return Chem.RemoveHs(mol)
        except (RuntimeError, ValueError):
            return mol


def as_drawn(mol: Chem.Mol) -> Chem.Mol:
    """A 3D structure as drawn: without its explicit hydrogens and conformers, so 2D work
    (H counts, SMILES, InChI…) on it matches the same compound's 2D cell. Without conformers
    InChI cannot read stereo from the first one's geometry, which for a center or double bond
    the structure leaves undefined is the embedding's chance (a structure read from a file or a
    pose has its stereo set from its geometry already). *mol* itself when it is not 3D."""
    if not mol.GetNumConformers() or not mol.GetConformer().Is3D():
        return mol
    drawn = Chem.Mol(without_hydrogens(mol))
    drawn.RemoveAllConformers()
    return drawn


def with_hydrogens(mol: Chem.Mol, *, first_conformer: bool = False) -> Chem.Mol:
    """*mol* with every hydrogen an atom, placed on each conformer; *mol* itself when it has
    none to add or they cannot be added. *first_conformer* keeps only the first conformer,
    which is much quicker for a large ensemble."""
    if not any(atom.GetTotalNumHs() for atom in mol.GetAtoms()):
        return mol
    if first_conformer and mol.GetNumConformers() > 1:
        mol = Chem.Mol(mol, confId=mol.GetConformer().GetId())
    with rdBase.BlockLogs():
        try:
            return Chem.AddHs(mol, addCoords=True)
        except (RuntimeError, ValueError):
            return mol


def has_query_atoms(mol: Chem.Mol) -> bool:
    """Whether *mol* has wildcard or atom-list atoms (molfile A, Q, X, M, L, ...), which SMILES
    cannot write. R-groups are not counted: SMILES writes them as ``[1*]``."""
    return any(
        atom.GetAtomicNum() == 0
        and atom.HasQuery()
        and bool(atom.GetQueryType() or atom.HasProp("_MolFileAtomQuery"))
        for atom in mol.GetAtoms()
    )


def display_text(mol: Chem.Mol) -> str:
    """How a parsed molfile is shown in a cell: canonical SMILES, or SMARTS when the drawing
    has query atoms that SMILES would turn into plain ``*``."""
    if has_query_atoms(mol):
        with rdBase.BlockLogs():
            try:
                return Chem.MolToSmarts(mol)
            except (RuntimeError, ValueError):
                pass
    return smiles_of(mol)


def parse_structure(text: str) -> tuple[bytes, str]:
    """``(blob, display text)`` for one structure cell; ``(b"", text)`` when it does not parse.

    Valid SMILES and InChI keep the text exactly as written. A molfile block is displayed as its
    canonical SMILES, or SMARTS when it has query atoms (the block's coordinates and queries
    are kept in the blob).
    """
    mol = mol_from_text(text)
    if mol is None:
        return b"", text
    return mol_to_blob(mol), (display_text(mol) if looks_like_molblock(text) else text.strip())


def parse_structures(texts: list[str]) -> list[bytes]:
    """Blobs for many texts (``b""`` where invalid). Picklable entry point for worker processes."""
    return [parse_structure(text)[0] if text else b"" for text in texts]


def named_structures(text: str) -> list[tuple[str, Chem.Mol | None]]:
    """``(name, molecule)`` for each structure in a block of pasted text.

    One structure a line, as a ``.smi`` file's lines are: a SMILES or InChI, optionally followed
    by whitespace and a name. Blank lines, and lines beginning ``#``, are left out. A line with
    no name of its own is named by its own text, so an unnamed SMILES still labels itself.

    A line that does not parse keeps its text as the name and ``None`` for the molecule: the
    caller counts it rather than losing it silently.

    A whole block that is one molfile is read as the single molecule it is, named by the
    molfile's title line, since pasting one is the obvious mistake to be kind about.
    """
    if looks_like_molblock(text):
        mol = mol_from_text(text)
        title = mol.GetProp("_Name").strip() if mol is not None and mol.HasProp("_Name") else ""
        if not title:  # the molfile's title line, which is the first line and may be blank
            title = next(iter(text.splitlines()), "").strip()
        return [(title or "Molecule", mol)]
    out: list[tuple[str, Chem.Mol | None]] = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split(None, 1)
        structure = fields[0]
        name = fields[1].strip() if len(fields) > 1 else ""
        out.append((name or structure, mol_from_text(structure)))
    return out


def molblock_of(mol: Chem.Mol) -> str:
    """A V2000 molfile (2D coordinates computed when the molecule has none)."""
    if mol.GetNumConformers() == 0:
        mol = Chem.Mol(mol)
        rdDepictor.Compute2DCoords(mol)
    return Chem.MolToMolBlock(mol)
