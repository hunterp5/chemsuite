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

"""The ligands of the viewer's proteins, in their bound poses."""

from __future__ import annotations

from collections.abc import Mapping

from rdkit import Chem

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.structure import store
from chemsuite.apps.viewer.structure.components import CcdCache
from chemsuite.bridge.protocols import LigandRef
from chemsuite.core.assets import Asset

from .structures import KIND


def refs_in(assets: Mapping[str, Asset]) -> list[LigandRef]:
    """Every ligand of every protein of *assets*, in order."""
    found = []
    for asset in assets.values():
        if asset.kind != KIND:
            continue
        structure = store.as_structure(asset.payload)
        for residue in molecules.ligand_residues(structure).tolist():
            found.append(LigandRef(asset.id, asset.name, structure.residue_label(residue)))
    return found


def mol_in(assets: Mapping[str, Asset], ref: LigandRef, ccd: CcdCache) -> Chem.Mol | None:
    """The ligand's heavy atoms in their pose (bond orders from the file, the dictionary
    already on disk, or a template); None if the protein or the ligand has gone."""
    asset = assets.get(ref.protein)
    if asset is None or asset.kind != KIND:
        return None
    structure = store.as_structure(asset.payload)
    residue = molecules.residue_named(structure, ref.label)
    if residue < 0:
        return None
    return molecules.to_mol(structure, residue, ccd=ccd).mol
