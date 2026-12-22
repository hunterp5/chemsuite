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
"""The document's proteins' ligands, in their bound poses, for tools that take a reference
(Chemistry ▸ 3D ▸ Superpose)."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

from rdkit import Chem

from chemsuite.app.document.tools import ToolContext
from chemsuite.core.assets import Asset
from chemsuite.macromolecule.chem import ligands
from chemsuite.macromolecule.structure import store
from chemsuite.macromolecule.structure.components import CcdCache

from .table_host import viewer_document
from .tool import KIND


@dataclass(frozen=True)
class LigandRef:
    protein: str  # the protein asset's id
    protein_name: str
    label: str  # the residue, as ``A/ATP 355``

    @property
    def title(self) -> str:
        return f"{self.protein_name} ▸ {self.label}"


def ligand_refs(ctx: ToolContext) -> list[LigandRef]:
    """Every ligand of every protein in the viewer, in order."""
    return refs_in(viewer_document(ctx).store.assets)


def ligand_mol(ctx: ToolContext, ref: LigandRef) -> Chem.Mol | None:
    """The ligand's heavy atoms in their pose; None if the protein or the ligand has gone."""
    ccd = CcdCache(ctx.cache_folder("ccd"), offline=True)
    return mol_in(viewer_document(ctx).store.assets, ref, ccd)


def refs_in(assets: Mapping[str, Asset]) -> list[LigandRef]:
    """Every ligand of every protein of *assets*, in order."""
    found = []
    for asset in assets.values():
        if asset.kind != KIND:
            continue
        structure = store.as_structure(asset.payload)
        for residue in ligands.ligand_residues(structure).tolist():
            found.append(LigandRef(asset.id, asset.name, structure.residue_label(residue)))
    return found


def mol_in(assets: Mapping[str, Asset], ref: LigandRef, ccd: CcdCache) -> Chem.Mol | None:
    """The ligand's heavy atoms in their pose (bond orders from the file, the dictionary
    already on disk, or a template); None if the protein or the ligand has gone."""
    asset = assets.get(ref.protein)
    if asset is None or asset.kind != KIND:
        return None
    structure = store.as_structure(asset.payload)
    residue = ligands.residue_named(structure, ref.label)
    if residue < 0:
        return None
    return ligands.to_mol(structure, residue, ccd=ccd).mol
