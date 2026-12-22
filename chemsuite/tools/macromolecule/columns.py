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
"""The table's columns that link a row to a protein in the viewer: the names both sides know."""

from __future__ import annotations

from rdkit import Chem

PROTEIN_COLUMN = "Protein"
LIGAND_ID_COLUMN = "Ligand ID"
LIGAND_COLUMN = "Ligand"
BOND_ORDERS_COLUMN = "Bond Orders"
#: a pose taken from an MD run (a cluster's representative): the run's key and its frame there
RUN_COLUMN, FRAME_COLUMN = "MD Run", "MD Frame"
#: the columns that say what a row shows in the workbench: editing one follows the row again
ROW_COLUMNS = (PROTEIN_COLUMN, LIGAND_ID_COLUMN, LIGAND_COLUMN)


def mol_of(given: bytes | str | None) -> Chem.Mol | None:
    """A molecule from a :data:`~.bridge.Cell` (a blob, unparsed text or None)."""
    from chemsuite.core.mols import mol_from_blob, mol_from_text

    if isinstance(given, bytes):
        return mol_from_blob(given) if given else None
    return mol_from_text(given) if given else None
