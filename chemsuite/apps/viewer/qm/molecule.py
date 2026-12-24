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

"""A molecule as xtb must be handed it: elements, coordinates, charge and unpaired electrons.

The geometry goes in as **XYZ**, not a molfile. A tight-binding method reads nothing from bond
orders — it builds its own Hamiltonian from the elements and where they are — so XYZ carries
everything GFN2 uses and none of what it would ignore. It also means a ligand whose bond orders
were guessed is not penalized for the guess.

**The charge and the unpaired electrons are the molecule's own, never a default.** xtb takes both
on the command line (``--chrg``, ``--uhf``) and, given neither, assumes a neutral singlet; a
carboxylate handed over as neutral is a wrong energy that looks entirely reasonable, which is the
classic way this kind of feature lies. So the charge is RDKit's formal-charge sum and the unpaired
electrons are its radical-electron count, and a molecule carrying any is refused in X0 rather than
run as something it is not (``docs/QM_PLAN.md``, gate 5).

Hydrogens must be there and must have coordinates: a GFN energy of a heavy-atom skeleton is not
the energy of the molecule. An implicit hydrogen is refused rather than added here, because where
the hydrogens go is the caller's decision and adding them silently changes the geometry being
measured.
"""

from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem

from . import elements
from .errors import QmError

#: how many decimals a coordinate is written with. xtb reads XYZ in ångström.
PLACES = 10


@dataclass(frozen=True)
class Input:
    """One molecule ready for xtb: its XYZ text and what the command line must say about it."""

    xyz: str
    charge: int
    unpaired: int
    atoms: int

    @property
    def name(self) -> str:
        """The file this is written to inside a calculation's own folder."""
        return "input.xyz"


def charge_of(mol: Chem.Mol) -> int:
    """The molecule's total formal charge, as RDKit records it on the atoms."""
    return sum(atom.GetFormalCharge() for atom in mol.GetAtoms())


def unpaired_of(mol: Chem.Mol) -> int:
    """The molecule's unpaired electrons, as RDKit's radical-electron counts record them.

    This is xtb's ``--uhf``: the number of unpaired electrons, not the spin multiplicity.
    """
    return sum(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms())


def prepared(mol: Chem.Mol, conformer: int = -1) -> Input:
    """*mol*'s conformer as xtb input, or raise :class:`~.errors.QmError` saying why not.

    Everything that would make the answer meaningless is refused here, before a process starts:
    no conformer, implicit hydrogens, an element without GFN parameters, or unpaired electrons.
    """
    if mol is None:
        raise QmError("There is no molecule to run.")
    if not mol.GetNumConformers():
        raise QmError("This molecule has no 3D conformer, so it has no energy to work out.")
    _check_hydrogens(mol)
    _check_elements(mol)
    unpaired = unpaired_of(mol)
    if unpaired:
        raise QmError(
            f"This molecule has {unpaired} unpaired electron{'s' if unpaired > 1 else ''}. "
            "chemsuite does not run open-shell molecules through xtb."
        )
    return Input(
        xyz=to_xyz(mol, conformer),
        charge=charge_of(mol),
        unpaired=unpaired,
        atoms=mol.GetNumAtoms(),
    )


def _check_hydrogens(mol: Chem.Mol) -> None:
    missing = sum(atom.GetTotalNumHs() for atom in mol.GetAtoms())
    if missing:
        raise QmError(
            f"This molecule has {missing} implicit hydrogen"
            f"{'s' if missing > 1 else ''}. Add hydrogens with coordinates before running it."
        )


def _check_elements(mol: Chem.Mol) -> None:
    absent = elements.uncovered(atom.GetAtomicNum() for atom in mol.GetAtoms())
    if not absent:
        return
    named = ", ".join(elements.symbol(number) for number in absent)
    raise QmError(
        f"GFN has no parameters for {named}; it goes up to "
        f"{elements.symbol(elements.HEAVIEST_Z)} (element {elements.HEAVIEST_Z})."
    )


def to_xyz(mol: Chem.Mol, conformer: int = -1) -> str:
    """*mol*'s conformer as XYZ text, in ångström, with a blank comment line.

    RDKit's own writer is not used: it puts the molecule's name on the comment line, and a name
    holding a newline or a non-ASCII character has broken other people's parsers. Here the line
    is always empty.
    """
    positions = mol.GetConformer(conformer).GetPositions()
    lines = [str(mol.GetNumAtoms()), ""]
    for atom, (x, y, z) in zip(mol.GetAtoms(), positions, strict=True):
        lines.append(
            f"{atom.GetSymbol():<3s} {x:>{PLACES + 8}.{PLACES}f}"
            f" {y:>{PLACES + 8}.{PLACES}f} {z:>{PLACES + 8}.{PLACES}f}"
        )
    return "\n".join(lines) + "\n"


def from_xyz(text: str, like: Chem.Mol, conformer: int = -1) -> Chem.Mol:
    """*like* with the coordinates in XYZ *text*: the same molecule, moved.

    xtb's optimizer writes ``xtbopt.xyz`` in the input's atom order, so the geometry is read back
    onto a copy of the molecule that went in rather than perceived afresh. That keeps the bond
    orders, the charges, the properties and the atom order the caller already has, and it is why
    the atom count and every element are checked against *like* before anything is moved.
    """
    from rdkit.Geometry import Point3D

    found = _coordinates(text)
    moved = Chem.Mol(like)
    if len(found) != moved.GetNumAtoms():
        raise QmError(
            f"xtb's geometry has {len(found)} atoms where the molecule has "
            f"{moved.GetNumAtoms()}; it was not read back."
        )
    target = moved.GetConformer(conformer)
    for index, (symbol, x, y, z) in enumerate(found):
        expected = moved.GetAtomWithIdx(index).GetSymbol()
        if symbol.capitalize() != expected.capitalize():
            raise QmError(
                f"xtb's geometry has {symbol} where the molecule has {expected} "
                f"(atom {index}); it was not read back."
            )
        target.SetAtomPosition(index, Point3D(x, y, z))
    target.Set3D(True)
    return moved


def _coordinates(text: str) -> list[tuple[str, float, float, float]]:
    """The atom lines of XYZ *text*, as ``(symbol, x, y, z)``."""
    lines = text.splitlines()
    if len(lines) < 2:
        raise QmError("xtb wrote a geometry file with nothing in it.")
    try:
        count = int(lines[0].strip())
    except ValueError as err:
        raise QmError("xtb's geometry file does not start with an atom count.") from err
    found: list[tuple[str, float, float, float]] = []
    for line in lines[2 : 2 + count]:
        parts = line.split()
        if len(parts) < 4:
            raise QmError(f"xtb's geometry file has a line chemsuite cannot read: {line.strip()!r}")
        try:
            found.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
        except ValueError as err:
            raise QmError(
                f"xtb's geometry file has a coordinate chemsuite cannot read: {line.strip()!r}"
            ) from err
    if len(found) != count:
        raise QmError(f"xtb's geometry file says {count} atoms and has {len(found)}.")
    return found
