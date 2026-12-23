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

"""Ligands as table rows: the columns that link a row to a protein, and the rows themselves.

A ligand row names its protein (``Protein``, the asset id), its residue (``Ligand ID``, as
:meth:`~chemsuite.apps.viewer.structure.model.Structure.residue_label` writes it) and holds the
ligand in its pose (``Ligand``, a molfile), with where its bond orders came from.
"""

from __future__ import annotations

from rdkit import Chem

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.structure.components import CcdCache
from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.bridge.columns import (
    BOND_ORDERS_COLUMN,
    LIGAND_COLUMN,
    LIGAND_ID_COLUMN,
    PROTEIN_COLUMN,
)
from chemsuite.core.jobs import CancelToken

SOURCE_TITLES = {
    molecules.SMILES: "SMILES",
    molecules.FILE: "File",
    molecules.CCD: "CCD (downloaded)",
    molecules.TEMPLATE: "CCD template",
    molecules.GEOMETRY: "Guessed from geometry",
}


def ligand_rows(
    structure: Structure,
    protein: str,
    residues: list[int] | None = None,
    ccd: CcdCache | None = None,
    cancel: CancelToken | None = None,
) -> dict[str, list[str]]:
    """One row per ligand (or per residue of ``residues``): the protein's asset id, the residue,
    a molfile in the ligand's pose and where its bond orders came from. A ligand RDKit cannot
    read is left out, and so are cofactors when the protein has another ligand."""
    rows: dict[str, list[str]] = {PROTEIN_COLUMN: [], LIGAND_ID_COLUMN: [], LIGAND_COLUMN: [],
                                  BOND_ORDERS_COLUMN: []}  # fmt: skip
    if residues is None:
        residues = molecules.row_residues(structure)
    for residue in residues:
        try:
            ligand = molecules.to_mol(structure, residue, ccd=ccd, cancel=cancel)
            block = Chem.MolToMolBlock(ligand.mol)
        except (ValueError, RuntimeError):
            continue
        rows[PROTEIN_COLUMN].append(protein)
        rows[LIGAND_ID_COLUMN].append(structure.residue_label(residue))
        rows[LIGAND_COLUMN].append(block)
        rows[BOND_ORDERS_COLUMN].append(SOURCE_TITLES[ligand.source])
    return rows


def guessed(rows: dict[str, list[str]]) -> list[str]:
    """The ligand IDs of ``rows`` whose bond orders are a guess."""
    pairs = zip(rows[LIGAND_ID_COLUMN], rows[BOND_ORDERS_COLUMN], strict=True)
    return [label for label, source in pairs if source == SOURCE_TITLES[molecules.GEOMETRY]]
