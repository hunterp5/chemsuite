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

"""Ligands and their interactions as table rows: Ligands to Table, Add Ligand to Table and
Interactions to Table, from the Protein Viewer's Ligand menu."""

from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np

from chemsuite.apps.viewer.chem import profile
from chemsuite.apps.viewer.structure import store
from chemsuite.bridge.columns import LIGAND_COLUMN, PROTEIN_COLUMN, mol_of
from chemsuite.core.wording import plural

from .context import ViewerContext
from .rows import ligand_rows
from .tool import KIND, ccd, say, say_rows


def extract_ligands(ctx: ViewerContext, then: Callable[[], object] | None = None):
    """Ligand ▸ Ligands to Table: add rows for the ligands of every protein that has none in
    the table yet. A background job (the CCD may be asked for bond orders); *then* runs once
    the rows are in. Returns the job, or None when there is nothing to add."""
    linked = ctx.bridge.linked_proteins()
    pending = [(asset.id, store.as_structure(asset.payload)) for asset in ctx.store.assets.values()
               if asset.kind == KIND and asset.id not in linked]  # fmt: skip
    if not pending:
        say(ctx, "No new ligands to add")
        return None
    cache = ccd(ctx)

    def work(job):
        return [(protein, ligand_rows(structure, protein, ccd=cache,
                                              cancel=job.cancel_token))
                for protein, structure in pending]  # fmt: skip

    def done(found) -> None:
        added = 0
        for protein, rows in found:
            if protein in ctx.store.assets and rows[PROTEIN_COLUMN]:
                ctx.bridge.add_rows(rows, f"Ligands of {protein} to table",
                                    structures=(LIGAND_COLUMN,))  # fmt: skip
                added += len(rows[PROTEIN_COLUMN])
        if added:
            say_rows(ctx, f"Added {plural(added, 'ligand row')}")
        else:
            say(ctx, "No ligands to add")
        if then is not None and added:
            then()

    return ctx.run("Reading ligands…", work, done)


def add_ligand(ctx: ViewerContext, protein: str, residue: int) -> int:
    """Add a row for one ligand (a cofactor, say), unless the table has it already."""
    asset = ctx.store.assets.get(protein)
    if asset is None or asset.kind != KIND:
        return 0
    structure = store.as_structure(asset.payload)
    label = structure.residue_label(residue)
    if ctx.bridge.has_ligand(protein, label):
        say(ctx, f"{label} of {protein} is in the table already")
        return 0
    rows = ligand_rows(structure, protein, [residue], ccd=ccd(ctx, offline=True))
    if not rows[PROTEIN_COLUMN]:
        say(ctx, f"{label} could not be read as a molecule")
        return 0
    ctx.bridge.add_rows(rows, f"Add ligand {label}", structures=(LIGAND_COLUMN,))
    say_rows(ctx, f"Added {label} of {protein}")
    return 1


def interactions_to_table(ctx: ViewerContext):
    """Count each ligand row's interactions with its protein, by kind, and name the residues
    (the selected rows, or every row): a queued job that keeps the rows finished if cancelled."""
    if not ctx.bridge.has_links():  # no ligand rows yet: asking for this adds them
        return extract_ligands(ctx, then=lambda: interactions_to_table(ctx))
    proteins = {id for id, asset in ctx.store.assets.items() if asset.kind == KIND}
    chosen = ctx.bridge.chosen(proteins)
    if not chosen:
        say(ctx, "No rows name a structure in this document")
        return None
    structures = {
        id: store.as_structure(ctx.store.assets[id].payload)
        for id in dict.fromkeys(row.protein for row in chosen)
        if id is not None
    }

    def work(job):
        rows = [profile.Row(structures[row.protein], row.label, mol_of(row.ligand), row.smiles)
                for row in chosen]  # fmt: skip
        return profile.for_rows(rows, progress=job.report, cancel=job.cancel_token)

    def done(found) -> None:
        ids = np.array([row.id for row in chosen[: len(found)]], np.int64)
        columns: dict[str, Sequence[object]] = {
            title: np.array([p.counts[k] if p else np.nan for p in found], float)
            for k, title in enumerate(profile.COUNT_COLUMNS.values())
        }
        columns[profile.CONTACTS_COLUMN] = [p.contacts if p else "" for p in found]
        ctx.bridge.write_columns(ids, columns, "Interactions to table")
        said = f"Found interactions for {len(found):,} of {plural(len(chosen), 'ligand row')}"
        say_rows(ctx, said)

    return ctx.run("Finding interactions…", work, done, keep_partial=True)
