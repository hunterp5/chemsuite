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

"""What a structure holds that a drawing cannot, so the user is told before an edit drops it.

Dative bonds, polymer brackets, attached data and enhanced stereo are kept; these are not.
"""

from __future__ import annotations

from rdkit import Chem

from chemsuite.chem.sketch.sgroups import DATA
from chemsuite.core.mols import mol_from_text
from chemsuite.core.reactions import looks_like_reaction, read_reaction

_DRAWN = {
    Chem.BondType.SINGLE,
    Chem.BondType.DOUBLE,
    Chem.BondType.TRIPLE,
    Chem.BondType.AROMATIC,
    Chem.BondType.DATIVE,
}
_CENTERS = {
    Chem.ChiralType.CHI_SQUAREPLANAR: "square-planar",
    Chem.ChiralType.CHI_TRIGONALBIPYRAMIDAL: "trigonal-bipyramidal",
    Chem.ChiralType.CHI_OCTAHEDRAL: "octahedral",
    Chem.ChiralType.CHI_ALLENE: "allene",
}


def of_mol(mol: Chem.Mol, *, component: bool = False) -> list[str]:
    """What drawing *mol* would lose, each as a short phrase; [] when the sketcher holds it.

    A reaction's *component* is a template: RDKit gives its atoms queries of its own, and the
    sketcher lays it out from its SMILES, without its S-groups.
    """
    out: list[str] = []
    multicenter = [b for b in mol.GetBonds() if b.HasProp("_MolFileBondEndPts")]
    if multicenter:
        out.append("bonds to several atoms at once (haptic or variable position)")
    if not component and any(_other_bond(b) for b in mol.GetBonds()):
        out.append("hydrogen or other special bonds (drawn as any bond)")
    if mol.HasProp("_molLinkNodes"):
        out.append("link nodes")
    for tag, name in _CENTERS.items():
        if any(a.GetChiralTag() == tag for a in mol.GetAtoms()):
            out.append(f"{name} stereo")
    if not component and any(a.GetAtomicNum() and a.HasQuery() for a in mol.GetAtoms()):
        out.append("query conditions on atoms")
    if any(a.GetNumRadicalElectrons() > 2 for a in mol.GetAtoms()):
        out.append("atoms with more than two unpaired electrons")
    if component:
        if any(g.GetProp("TYPE") != "SUP" for g in Chem.GetMolSubstanceGroups(mol)):
            out.append("polymer brackets and attached data")
        return out
    return out + _sgroup_losses(mol)


def _other_bond(bond: Chem.Bond) -> bool:
    if bond.GetBondType() in _DRAWN:
        return False
    kind = bond.GetIntProp("_MolFileBondType") if bond.HasProp("_MolFileBondType") else 0
    return not 5 <= kind <= 8


def _sgroup_losses(mol: Chem.Mol) -> list[str]:
    out = []
    for group in Chem.GetMolSubstanceGroups(mol):
        kind = group.GetProp("TYPE")
        if kind == "SUP" and not group.HasProp("LABEL"):
            out.append("a group without a name")
        fields = group.GetStringVectProp("DATAFIELDS") if group.HasProp("DATAFIELDS") else ()
        if kind == DATA and len(fields) > 1:
            out.append("all but the first line of attached data")
        if group.HasProp("XBCORR") and len(group.GetUnsignedVectProp("XBCORR")):
            out.append("how the bonds of a ladder polymer pair up")
    return list(dict.fromkeys(out))


def of_text(text: str) -> list[str]:
    """:func:`of_mol` for a structure or a reaction given as text; [] when it is neither."""
    if not text.strip():
        return []
    if not looks_like_reaction(text):
        mol = mol_from_text(text)
        return [] if mol is None else of_mol(mol)
    rxn = read_reaction(text)
    if rxn is None:
        return []
    parts = [*rxn.GetReactants(), *rxn.GetAgents(), *rxn.GetProducts()]
    return list(dict.fromkeys(phrase for part in parts for phrase in of_mol(part, component=True)))
