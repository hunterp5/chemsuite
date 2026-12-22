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

"""The table beside a viewer that is a program of its own: there now, gone later, back again."""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from typing import Any, TypeVar

import numpy as np

from chemsuite.bridge.link import BridgeClosed
from chemsuite.bridge.protocols import Bridge, Cell, LinkedLigand, Plot, RowChange, RowCounts, Stop
from chemsuite.bridge.remote import RemoteTable

T = TypeVar("T")

NO_TABLE = "No table is open beside the viewer"


class AttachedTable(Bridge):
    """:attr:`table`, or an empty one while there is none: it holds no rows, and what would add
    to it raises BridgeClosed. What is watched here stays watched from one table to the next."""

    def __init__(self) -> None:
        self.table: RemoteTable | None = None
        self._current: list[Callable[[int | None], None]] = []
        self._linked: list[Callable[[np.ndarray], None]] = []
        self._counts: list[Callable[[], None]] = []

    def attach(self, table: RemoteTable) -> None:
        self.detach()
        self.table = table
        table.link.on_close.append(lambda: self._gone(table))
        table.watch_current(lambda id: _tell(self._current, id))
        table.watch_linked(lambda ids: _tell(self._linked, ids))
        table.watch_counts(lambda: _tell(self._counts))
        _tell(self._current, table.current())
        _tell(self._counts)

    def detach(self) -> None:
        if self.table is not None:
            self.table.link.close()

    def _gone(self, table: RemoteTable) -> None:
        if self.table is table:
            self.table = None
            _tell(self._current, None)
            _tell(self._counts)

    # -- reading ------------------------------------------------------------------------------
    def _read(self, read: Callable[[RemoteTable], T], empty: T) -> T:
        if self.table is None:
            return empty
        try:
            return read(self.table)
        except BridgeClosed:  # it went as it was asked
            return empty

    def current(self) -> int | None:
        return self._read(lambda t: t.current(), None)

    def row(self, id: int) -> LinkedLigand | None:
        return self._read(lambda t: t.row(id), None)

    def has_links(self) -> bool:
        return self._read(lambda t: t.has_links(), False)

    def linked_count(self, proteins: Collection[str]) -> int:
        return self._read(lambda t: t.linked_count(proteins), 0)

    def linked_proteins(self) -> set[str]:
        return self._read(lambda t: t.linked_proteins(), set())

    def has_ligand(self, protein: str, label: str) -> bool:
        return self._read(lambda t: t.has_ligand(protein, label), False)

    def chosen(self, proteins: Collection[str]) -> list[LinkedLigand]:
        return self._read(lambda t: t.chosen(proteins), [])

    def naming(self, protein: str, labels: Collection[str]) -> int:
        return self._read(lambda t: t.naming(protein, labels), 0)

    def structure_columns(self) -> list[str]:
        return self._read(lambda t: t.structure_columns(), [])

    def default_structure_column(self) -> str | None:
        return self._read(lambda t: t.default_structure_column(), None)

    def counts(self) -> RowCounts:
        return self._read(lambda t: t.counts(), RowCounts())

    def ids(self, scope: str) -> np.ndarray:
        return self._read(lambda t: t.ids(scope), np.zeros(0, np.int64))

    def ligands(self, column: str, ids: np.ndarray) -> list[tuple[str, Cell]]:
        return self._there().ligands(column, ids)  # rows chosen from a table: not from none

    # -- following ----------------------------------------------------------------------------
    def watch_current(self, callback: Callable[[int | None], None]) -> Stop:
        return _add(self._current, callback)

    def watch_linked(self, callback: Callable[[np.ndarray], None]) -> Stop:
        return _add(self._linked, callback)

    def watch_counts(self, callback: Callable[[], None]) -> Stop:
        return _add(self._counts, callback)

    # -- changing -----------------------------------------------------------------------------
    def _there(self) -> RemoteTable:
        if self.table is None:
            raise BridgeClosed(NO_TABLE)
        return self.table

    def relabel(self, protein: str, labels: Mapping[str, str], step: str) -> None:
        if self.table is not None:  # else no rows name it
            self.table.relabel(protein, labels, step)

    def change(self, step: str, rows: RowChange) -> None:
        if self.table is not None:
            self.table.change(step, rows)

    def add_rows(
        self, cells: Mapping[str, Sequence[str]], label: str, *, structures: Collection[str] = ()
    ) -> None:
        self._there().add_rows(cells, label, structures=structures)

    def write_columns(
        self, ids: np.ndarray, columns: Mapping[str, Sequence[object]], label: str
    ) -> None:
        self._there().write_columns(ids, columns, label)

    def open_table(
        self, columns: Mapping[str, Sequence[object]], title: str, plots: Sequence[Plot] = ()
    ) -> None:
        self._there().open_table(columns, title, plots)

    def show(self) -> None:
        self._there().show()

    def tell(self, text: str) -> None:
        if self.table is not None:
            self.table.tell(text)


def _add(watchers: list, callback: Callable[..., None]) -> Stop:
    entry = lambda *values: callback(*values)  # noqa: E731 (its own, however often it is given)
    watchers.append(entry)
    return lambda: watchers.remove(entry) if entry in watchers else None


def _tell(watchers: list, *values: Any) -> None:
    for callback in list(watchers):
        callback(*values)
