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
"""The table hosting the viewer: the one module here that knows both.

:class:`TableHost` is the viewer's :class:`~.context.ViewerContext` and :class:`TableBridge` its
:class:`~.bridge.Bridge`, each over the ``ToolContext`` of the document the viewer was opened
from. Neither keeps the table, which is replaced when another document opens in the window.
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from concurrent.futures import Executor
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import QUEUE, Job
from chemsuite.core.assets import AssetHost
from chemsuite.core.history import Op
from chemsuite.core.table import Changed, Table
from chemsuite.core.table.columns import STRUCTURE, StructureColumn
from chemsuite.core.table.events import CellsChanged
from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace
from chemsuite.plotting.data import shown_oids

from .bridge import Bridge, Cell, LinkedLigand, MoveLinked, Plot, RowChange, RowCounts, Stop
from .context import ViewerContext
from .follow import TableRow
from .rows import (
    FRAME_COLUMN,
    LIGAND_COLUMN,
    LIGAND_ID_COLUMN,
    PROTEIN_COLUMN,
    ROW_COLUMNS,
    RUN_COLUMN,
    mol_of,
)

if TYPE_CHECKING:
    from PySide6.QtWidgets import QDialog, QMainWindow, QMenuBar, QStatusBar, QWidget


#: the document part holding the protein workspace
WORKSPACE_KEY = "protein_workspace"  # a saved name: kept, so every document opens
#: the columns a row's name is read from, the first there is
NAME_COLUMNS = ("Name", "ID", "Compound")


def hosted(command: Callable[..., Any]) -> Callable[..., Any]:
    """*command*, which takes a viewer's context, as a table's menu entry calls it."""

    def call(ctx: ToolContext, *args: Any) -> Any:
        return command(TableHost(ctx), *args)

    return call


class TableHost(ViewerContext):
    """The viewer's context in a table's document."""

    def __init__(self, tools: ToolContext) -> None:
        self._tools = tools  # one for all: it knows which job's results are being applied
        self._bridge = TableBridge(tools)

    # -- the document -------------------------------------------------------------------------
    @property
    def store(self) -> AssetHost:
        return self._tools.table

    @property
    def workspace(self) -> MacromoleculeWorkspace:
        rows = TableRow(self._bridge)

        def make(saved: Any) -> MacromoleculeWorkspace:
            return MacromoleculeWorkspace(
                self.store, saved, relabel=rows.relabel, count_named=rows.naming
            )

        return self._tools.document_part(WORKSPACE_KEY, make)

    @property
    def bridge(self) -> Bridge:
        return self._bridge

    def edit(self, label: str, ops: Sequence[Op], *, rows: RowChange | None = None) -> None:
        if rows is None:
            self._tools.edit(label, ops)
        elif isinstance(rows, MoveLinked):
            self._move(label, ops, rows)
        else:
            linked = self._bridge.linked(rows.proteins)
            self._tools.remove_rows(linked, label, extra_ops=ops)

    def _move(self, label: str, ops: Sequence[Op], rows: MoveLinked) -> None:
        ids: list[int] = []
        blobs: list[bytes] = []
        for protein, transform in rows.moved:
            moved, made = self._bridge.moved(protein, transform)
            ids += moved
            blobs += made
        if ops and ids:
            values = StructureColumn.from_parsed(blobs, self._tools.texts(LIGAND_COLUMN, ids))
            self._tools.apply_results({LIGAND_COLUMN: (np.array(ids, np.int64), values)},
                                      label=label, overwrite={LIGAND_COLUMN},
                                      extra_ops=ops)  # fmt: skip
        elif ops:
            self._tools.edit(label, ops)

    def same_document(self, other: ViewerContext) -> bool:
        return self.home_window is other.home_window

    # -- work ---------------------------------------------------------------------------------
    @property
    def jobs(self) -> Any:
        return self._tools.jobs

    def run(
        self,
        label: str,
        work: Callable[[Job], Any],
        on_done: Callable[[Any], None],
        *,
        lane: str = QUEUE,
        keep_partial: bool = False,
        background: bool = False,
        counted: bool | None = None,
    ) -> Job:
        return self._tools.run(
            label,
            work,
            on_done,
            lane=lane,
            keep_partial=keep_partial,
            background=background,
            counted=counted,
        )

    def workers_for(self, rows: int, min_rows: int) -> Executor | None:
        return self._tools.workers_for(rows, min_rows)

    def show_message(self, text: str) -> None:
        self._tools.show_message(text)

    # -- files, downloads and remembered settings ---------------------------------------------
    def cache_folder(self, name: str) -> Path:
        return self._tools.cache_folder(name)

    def network_allowed(self) -> bool:
        return self._tools.network_allowed()

    def tool_options(self, key: str) -> dict:
        return self._tools.tool_options(key)

    def set_tool_options(self, key: str, values: dict) -> None:
        self._tools.set_tool_options(key, values)

    # -- showing ------------------------------------------------------------------------------
    @property
    def home_window(self) -> QWidget:
        return self._tools.parent

    def show_dialog(self, dialog: QDialog) -> QDialog:
        return self._tools.show_dialog(dialog)

    def find_panel(self, tool_id: str, *, front: bool = True) -> QWidget | None:
        return self._tools.find_panel(tool_id, front=front)

    def add_panel(self, widget: QWidget, title: str, *, beside: QWidget | None = None) -> Any:
        return self._tools.add_panel(widget, title, beside=beside)

    def add_window(
        self,
        widget: QWidget,
        title: str,
        *,
        menu_bar: QMenuBar | None = None,
        on_close: Callable[[], None] | None = None,
        docks: bool = False,
        status: QStatusBar | None = None,
    ) -> QMainWindow:
        return self._tools.add_window(widget, title, menu_bar=menu_bar, on_close=on_close,
                                      docks=docks, status=status)  # fmt: skip


class TableBridge(Bridge):
    """The open table, as the viewer knows it."""

    def __init__(self, tools: ToolContext) -> None:
        self._tools = tools

    @property
    def _table(self) -> Table:
        return self._tools.table

    # -- the current row ----------------------------------------------------------------------
    def current(self) -> int | None:
        return self._tools.current_oid()

    def watch_current(self, callback: Callable[[int | None], None]) -> Stop:
        return self._tools.watch_current(callback)

    def watch_linked(self, callback: Callable[[np.ndarray], None]) -> Stop:
        def on_event(event: object) -> None:
            if isinstance(event, Changed):
                edited = [c.oids for c in event.changes
                          if isinstance(c, CellsChanged) and c.column in ROW_COLUMNS]  # fmt: skip
                if edited:
                    callback(np.unique(np.concatenate(edited)))

        return self._table.subscribe(on_event)

    def row(self, id: int) -> LinkedLigand | None:
        if id not in self._table.oids:
            return None
        protein = self._text(PROTEIN_COLUMN, id) if self.has_links() else None
        return self._read([id], [protein])[0]

    def _read(self, ids: list[int], proteins: Sequence[str | None]) -> list[LinkedLigand]:
        """Rows *ids*, which name *proteins*."""
        table = self._table
        cells: list[Cell] = [None] * len(ids)
        drawn = LIGAND_COLUMN in table and table.kind(LIGAND_COLUMN) == STRUCTURE
        if drawn and ids:
            cells = self._tools.structure_inputs(LIGAND_COLUMN, ids)
        return [
            LinkedLigand(
                id,
                protein,
                self._text(LIGAND_ID_COLUMN, id),
                cell,
                self._text(LIGAND_COLUMN, id) if drawn else "",
                self._text(RUN_COLUMN, id),
                self._frame(id),
            )
            for id, protein, cell in zip(ids, proteins, cells, strict=True)
        ]

    def _text(self, column: str, id: int) -> str:
        return str(self._table.cell(column, id) or "") if column in self._table else ""

    def _frame(self, id: int) -> int | None:
        try:
            return int(float(self._text(FRAME_COLUMN, id))) - 1
        except ValueError:
            return None

    # -- rows linked to proteins --------------------------------------------------------------
    def has_links(self) -> bool:
        return PROTEIN_COLUMN in self._table

    def _named(self) -> list[str]:
        """The protein each row names, in storage order."""
        if not self.has_links():
            return []
        return [str(v) for v in self._table.read([PROTEIN_COLUMN])[PROTEIN_COLUMN].tolist()]

    def linked(self, proteins: Collection[str]) -> np.ndarray:
        """The rows naming one of *proteins*."""
        if not self.has_links():
            return np.zeros(0, np.int64)
        return self._table.oids[np.array([p in proteins for p in self._named()], bool)]

    def linked_count(self, proteins: Collection[str]) -> int:
        return len(self.linked(proteins))

    def linked_proteins(self) -> set[str]:
        return set(self._named())

    def has_ligand(self, protein: str, label: str) -> bool:
        return self.naming(protein, (label,)) > 0

    def chosen(self, proteins: Collection[str]) -> list[LinkedLigand]:
        if not self.has_links():
            return []
        ids = self._tools.target_oids(selected_only=len(self._tools.selection) > 0).tolist()
        named = [(int(id), self._text(PROTEIN_COLUMN, id)) for id in ids]
        kept = [(id, protein) for id, protein in named if protein in proteins]
        return self._read([id for id, _ in kept], [protein for _, protein in kept])

    def naming(self, protein: str, labels: Collection[str]) -> int:
        return len(self._labeled(protein, labels)[0])

    def relabel(self, protein: str, labels: Mapping[str, str]) -> Sequence[object]:
        ids, names = self._labeled(protein, labels)
        new = [labels[name] for name in names]
        return self._tools.cell_ops(LIGAND_ID_COLUMN, ids, new) if len(ids) else []

    def _labeled(self, protein: str, labels: Collection[str]) -> tuple[np.ndarray, list[str]]:
        """The rows linked to *protein* whose Ligand ID is one of *labels*, and those IDs."""
        table = self._table
        if not self.has_links() or LIGAND_ID_COLUMN not in table:
            return np.zeros(0, np.int64), []
        ids = [str(v) for v in table.read([LIGAND_ID_COLUMN])[LIGAND_ID_COLUMN].tolist()]
        keep = [i for i, (p, name) in enumerate(zip(self._named(), ids, strict=True))
                if p == protein and name in labels]  # fmt: skip
        return table.oids[np.array(keep, np.int64)], [ids[i] for i in keep]

    def moved(self, protein: str, transform: np.ndarray) -> tuple[list[int], list[bytes]]:
        """The rows linked to *protein* whose ligand is 3D, and their ligands moved (every
        conformer), as blobs."""
        from chemsuite.core.mols import has_3d, mol_to_blob
        from chemsuite.superpose.model import apply_transform

        table = self._table
        ids: list[int] = []
        blobs: list[bytes] = []
        linked = self.linked((protein,))
        if LIGAND_COLUMN not in table or table.kind(LIGAND_COLUMN) != STRUCTURE or not len(linked):
            return ids, blobs
        cells = self._tools.structure_inputs(LIGAND_COLUMN, linked)
        for id, given in zip(linked.tolist(), cells, strict=True):
            mol = mol_of(given)
            if mol is None or not has_3d(mol):
                continue
            for conf in mol.GetConformers():
                apply_transform(conf, transform)
            ids.append(int(id))
            blobs.append(mol_to_blob(mol))
        return ids, blobs

    # -- structures to work on ----------------------------------------------------------------
    def structure_columns(self) -> list[str]:
        return self._tools.structure_columns()

    def default_structure_column(self) -> str | None:
        return self._tools.default_structure_column()

    def counts(self) -> RowCounts:
        table = self._table
        return RowCounts(len(table), len(shown_oids(table)), len(self._tools.selection))

    def watch_counts(self, callback: Callable[[], None]) -> Stop:
        stops = [self._tools.selection.subscribe(lambda *_a: callback()),
                 self._table.subscribe(lambda *_a: callback())]  # fmt: skip

        def stop() -> None:
            while stops:
                stops.pop()()

        return stop

    def ids(self, scope: str) -> np.ndarray:
        return self._tools.scope_oids(scope)

    def ligands(self, column: str, ids: np.ndarray) -> list[tuple[str, Cell]]:
        names = [self._name(int(id)) for id in ids]
        return list(zip(names, self._tools.structure_inputs(column, ids), strict=True))

    def _name(self, id: int) -> str:
        """What a row is called: its name column's cell, else its row number."""
        column = next((name for name in NAME_COLUMNS if name in self._table), "")
        return self._text(column, id) or str(id)

    # -- results ------------------------------------------------------------------------------
    def add_rows(
        self, cells: Mapping[str, Sequence[str]], label: str, *, structures: Collection[str] = ()
    ) -> None:
        self._tools.add_rows(cells, label, structures=structures)

    def write_columns(
        self, ids: np.ndarray, columns: Mapping[str, Sequence[object]], label: str
    ) -> None:
        results = {name: (ids, values) for name, values in columns.items()}
        self._tools.apply_results(results, label=label, overwrite=True)

    def open_table(
        self, columns: Mapping[str, Sequence[object]], title: str, plots: Sequence[Plot] = ()
    ) -> None:
        window = self._tools.open_table(Table.from_values(columns), title)
        for plot in plots:
            window.open_tool(plot.kind).set_spec(**plot.spec)

    # -- the table's window -------------------------------------------------------------------
    def show(self) -> None:
        window = self._tools.parent
        if window.isMinimized():
            window.showNormal()
        window.raise_()
        window.activateWindow()

    def tell(self, text: str) -> None:
        self._tools.tell_table(text)
