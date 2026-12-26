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
"""Data ▸ Browser: the table's structures one row at a time, in 2D or 3D, in a panel."""

from __future__ import annotations

from chemsuite.apps.table.document.tool_api import Tool, ToolContext
from chemsuite.ui.shell.jobs import QUICK

TOOL_ID = "viewer"


def reference_finder(ctx: ToolContext):
    """For the Browser: the reference a superposed molecule names, read from the document's
    assets (kept per asset: assets never change in place)."""
    from chemsuite.apps.table.superpose.model import (
        REFERENCE_KIND,
        reference_from_block,
        reference_id_of,
    )

    read: dict[int, object] = {}

    def find(mol):
        asset = ctx.table.assets.get(reference_id_of(mol) or "")
        if asset is None or asset.kind != REFERENCE_KIND:
            return None
        if id(asset) not in read:
            read.clear()  # one reference at a time is the usual case
            read[id(asset)] = (asset, reference_from_block(asset.data()))
        return read[id(asset)][1]

    return find


def pharmacophore_finder(ctx: ToolContext):
    """For the Browser: the pharmacophore a screened molecule names, read from the document's
    assets (kept per asset: assets never change in place).

    A pose written by the 3D Pharmacophore Screen names its hypothesis exactly as a superposed
    row names its reference molecule, so the two finders are the same shape; which of them answers
    is decided by the asset's kind.
    """
    import json

    from chemsuite.apps.table.similarity.pharm3d import PHARMACOPHORE_KIND
    from chemsuite.apps.table.superpose.model import reference_id_of
    from chemsuite.chem.pharmacophore.model import Hypothesis

    read: dict[int, object] = {}

    def find(mol):
        asset = ctx.table.assets.get(reference_id_of(mol) or "")
        if asset is None or asset.kind != PHARMACOPHORE_KIND:
            return None
        if id(asset) not in read:
            read.clear()  # one pharmacophore at a time is the usual case
            try:
                read[id(asset)] = Hypothesis.from_json(json.loads(asset.data().decode("utf-8")))
            except (ValueError, TypeError, KeyError, UnicodeDecodeError):
                read[id(asset)] = None  # an asset this chemsuite cannot read draws nothing
        return read[id(asset)]

    return find


def open_viewer(
    ctx: ToolContext,
    mode: str | None,
    state: dict | None = None,
    at: int | None = None,
    column: str | None = None,
):
    """Bring the open viewer forward in *mode* (None: as it is; a new one opens in 2D), or
    open one (with *state*, when reopening a document); *at* first makes that row current.

    *column* is the column whose cell was browsed: it is the one shown, and a cell that holds
    conformers opens in 3D, where they can be stepped through, rather than in 2D.
    """
    from chemsuite.apps.table.browser.panel import StructureViewer  # imported on first use

    if at is not None:
        ctx.set_current_oid(at)
    if column and at is not None and ctx.cell_has_3d(column, at):
        mode = "3d"
    if state is None:
        panel = ctx.find_panel(TOOL_ID)
        if panel is not None:
            if column:
                panel.show_column(column)
            if mode is not None:
                panel.set_mode(mode)
            panel.setFocus()
            return panel

    def run(label, work, on_done, **options):  # 3D made for the view: never holds up closing
        return ctx.run(label, work, on_done, **{"lane": QUICK, "background": True, **options})

    def watch_current(callback):
        """The table's current row, followed; stopping it (the panel closing) also clears
        the row's mark in the table."""
        stop = ctx.watch_current(callback)

        def stop_marking() -> None:
            stop()
            ctx.mark_row(None)

        return stop_marking

    panel = StructureViewer(
        ctx.table,
        ctx.selection,
        current=ctx.current_oid,
        run=run,
        move_to=ctx.browse_to,
        watch_current=watch_current,
        mode=mode or "2d",
        reference_of=reference_finder(ctx),
        pharmacophore_of=pharmacophore_finder(ctx),
    )
    panel.row_shown.connect(ctx.mark_row)  # the row shown is marked in the table at once
    if column:
        panel.show_column(column)
    if state is not None:
        panel.set_state(state)
    ctx.mark_row(panel.oid)
    ctx.add_panel(panel, panel.title())
    panel.setFocus()
    return panel


def _restore(ctx: ToolContext, state: dict):
    return open_viewer(ctx, state.get("mode", "3d"), state)


TOOL = Tool(
    id=TOOL_ID,
    title="Browser",
    menu=(),  # the window puts it at the bottom of Data, in a section of its own
    open=lambda ctx: open_viewer(ctx, None),
    restore=_restore,
    aliases=("molview",),  # the 3D Viewer, before it drew in 2D too
    requires=("rdkit",),
    needs_structures=True,
    shortcut="Ctrl+Shift+B",
    tip="Browse the table's structures one row at a time, in 2D or 3D: step through or "
    "overlay conformers, measure, show column values over the structure.",
    # a cell's Browse brings it to that row and column, in 3D where the cell holds conformers
    open_at=lambda ctx, oid, column=None: open_viewer(ctx, None, at=oid, column=column),
)
