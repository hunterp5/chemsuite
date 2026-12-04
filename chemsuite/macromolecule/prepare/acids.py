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


"""Strong acids on a ligand: the OH groups no plausible pH leaves protonated.

A component is drawn with every phosphate and sulfate OH protonated (ADP at net charge 0),
and chemsuite pKa cannot always correct it: a phosphate cofactor has more microstates than the
model is given (:data:`~chemsuite.ionisation.unipka.ranges.MAX_MICROSTATES`), or the charge
range stops widening before it reaches −3 or −4. Left neutral, such an OH hydrogen (which Sage
gives almost no Lennard-Jones radius) collapses onto the oxygen beside it in dynamics.

So these lose their proton by rule, before the model sees the ligand:

- **one OH on each phosphorus**: a phosphate monoester's first pKa is about 1.5, a diester's
  about 1.3 (Guthrie, Can. J. Chem. 1977, 55, 3700), the inner phosphates of a pyrophosphate or
  triphosphate about 1 or lower. A monoester's **second** OH (pKa about 6.3, near the pH of a
  crystal) is left to the model, as is every other site;
- **every OH on a sulfonyl sulfur**: a sulfate monoester or sulfonic acid, pKa below 0.

A phosphorus that already carries an O⁻ has lost its first proton; an oxygen bonded to another
residue is left alone.
"""

from __future__ import annotations

from collections.abc import Collection

from rdkit import Chem

PHOSPHORUS_OH = Chem.MolFromSmarts("[OX2H1+0]-[PX4]")
SULFONYL_OH = Chem.MolFromSmarts("[OX2H1+0]-[SX4](=O)=O")
PHOSPHORUS_O_MINUS = Chem.MolFromSmarts("[OX1-]-[PX4]")
SULFONYL_O_MINUS = Chem.MolFromSmarts("[OX1-]-[SX4](=O)=O")


def strong_acids(mol: Chem.Mol, skip: Collection[int] = ()) -> list[int]:
    """The oxygens of *mol* (implicit or explicit hydrogen counts) whose proton goes by rule,
    leaving out those in *skip*."""
    taken = {p for _o, p in mol.GetSubstructMatches(PHOSPHORUS_O_MINUS)}
    found = set()
    for o, p in mol.GetSubstructMatches(PHOSPHORUS_OH):
        if o not in skip and p not in taken:
            taken.add(p)
            found.add(o)
    for match in mol.GetSubstructMatches(SULFONYL_OH):
        if match[0] not in skip:
            found.add(match[0])
    return sorted(found)


def ionised(mol: Chem.Mol, oxygens: Collection[int]) -> Chem.Mol:
    """*mol* with each of *oxygens* an O⁻ carrying no hydrogen."""
    if not oxygens:
        return mol
    out = Chem.RWMol(mol)
    for k in oxygens:
        atom = out.GetAtomWithIdx(k)
        atom.SetFormalCharge(-1)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(True)
    done = out.GetMol()
    Chem.SanitizeMol(done)
    return done


def held(mol: Chem.Mol) -> list[int]:
    """The O⁻ of *mol* that :func:`strong_acids` would have made: the first on each
    phosphorus, every one on a sulfonyl sulfur. These the model must not protonate again."""
    taken = set()
    found = set()
    for o, p in mol.GetSubstructMatches(PHOSPHORUS_O_MINUS):
        if p not in taken:
            taken.add(p)
            found.add(o)
    for match in mol.GetSubstructMatches(SULFONYL_O_MINUS):
        found.add(match[0])
    return sorted(found)
