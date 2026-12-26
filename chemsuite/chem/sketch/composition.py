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

"""The formula and masses of a drawing, or of the atoms chosen in it.

Atoms are counted as drawn, with the hydrogens the drawing shows on them: a part cut out of a
molecule gets no hydrogens where its bonds were cut. RDKit does the arithmetic, so a whole
molecule gives what the table's Formula, MW and Exact Mass columns give.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from chemsuite.chem.sketch.model import Sketch
from chemsuite.chem.sketch.valence import Report


@dataclass(frozen=True)
class Composition:
    formula: str
    weight: float  # average, with natural isotopes
    exact: float  # monoisotopic; an ion's is without its missing electrons


def of(sketch: Sketch, report: Report, atoms: Iterable[int] | None = None) -> Composition | None:
    """What *atoms* (the whole drawing when None) are made of. None when that has no answer:
    nothing drawn, a bad valence, a query, or a whole reaction, which is several substances."""
    if atoms is None and (sketch.arrows or sketch.pluses):
        return None
    chosen = set(sketch.atoms) if atoms is None else set(atoms) & set(sketch.atoms)
    if not chosen or not report.valid or any(sketch.atoms[a].is_query for a in chosen):
        return None
    if any(b.order.is_query and {b.begin, b.end} & chosen for b in sketch.bonds.values()):
        return None
    mol = Chem.RWMol()  # the atoms alone: masses do not depend on bonds
    for aid in sorted(chosen):
        atom = sketch.atoms[aid]
        counted = Chem.Atom(atom.symbol)
        counted.SetNoImplicit(True)
        counted.SetNumExplicitHs(report.hydrogens.get(aid, 0))
        counted.SetFormalCharge(atom.charge)
        counted.SetIsotope(atom.isotope)
        mol.AddAtom(counted)
    mol.UpdatePropertyCache(strict=False)
    return Composition(
        rdMolDescriptors.CalcMolFormula(mol), Descriptors.MolWt(mol), Descriptors.ExactMolWt(mol)
    )
