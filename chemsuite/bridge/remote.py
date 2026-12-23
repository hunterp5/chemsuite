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

"""The bridge over a :class:`~.link.Link`: each side as the other one holds it.

:func:`serve_table` lets a link's other end use a :class:`~.bridge.Bridge`, and
:class:`RemoteTable` is that other end's; :func:`viewer_calls` and :class:`RemoteViewer` are the
same for what the table asks of the viewer. The methods listed here are all a peer can reach.
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from typing import Any

import numpy as np

from .link import BridgeError, Link, checked, loopback, protocol_calls
from .protocols import (
    Bridge,
    Cell,
    Ids,
    LigandRef,
    LinkedLigand,
    PharmRef,
    Plot,
    RowChange,
    RowCounts,
    Stop,
    ViewerBridge,
)

#: what the table tells of, and the values that come with it
CURRENT, LINKED, COUNTS = "current", "linked", "counts"
NEWS: dict[str, tuple[Any, ...]] = {CURRENT: (int | None,), LINKED: (Ids,), COUNTS: ()}
#: what the table wants of the viewer, which waits for no answer: a person may have to give it
FORWARD, OPEN = "forward", "open"
WISHES: dict[str, tuple[Any, ...]] = {FORWARD: (), OPEN: (str,)}
#: what the viewer tells of: the session file it has open ("": none)
SESSION = "session"
#: the rows asked about at once, so that no answer is very large
ROWS_AT_ONCE = 2000


def _watch(topic: str) -> None:
    """Be told of *topic* from now on."""


def _unwatch(topic: str) -> None:
    """Be told of *topic* no more."""


# -- the table's end -----------------------------------------------------------------------------
class _Watches:
    """What the other end wants to be told of, followed on the table."""

    def __init__(self, table: Bridge) -> None:
        self.link: Link | None = None
        self._start: dict[str, Callable[[], Stop]] = {
            CURRENT: lambda: table.watch_current(lambda id: self._tell(CURRENT, id)),
            LINKED: lambda: table.watch_linked(lambda ids: self._tell(LINKED, ids)),
            COUNTS: lambda: table.watch_counts(lambda: self._tell(COUNTS)),
        }
        self._stops: dict[str, Stop] = {}

    def _tell(self, topic: str, *values: Any) -> None:
        if self.link is not None:
            self.link.tell(topic, *values)

    def watch(self, topic: str) -> None:
        if topic not in self._start:
            raise BridgeError(f"the table tells of no {topic}")
        if topic not in self._stops:
            self._stops[topic] = self._start[topic]()

    def unwatch(self, topic: str) -> None:
        if topic in self._stops:
            self._stops.pop(topic)()

    def stop(self) -> None:
        for topic in list(self._stops):
            self.unwatch(topic)


def serve_table(served: Bridge, *, password: str | None = None) -> Link:
    """A link whose other end may use *served*."""
    watches = _Watches(served)
    reads = protocol_calls(
        (Bridge.current, served.current),
        (Bridge.row, served.row),
        (Bridge.has_links, served.has_links),
        (Bridge.linked_count, served.linked_count),
        (Bridge.linked_proteins, served.linked_proteins),
        (Bridge.has_ligand, served.has_ligand),
        (Bridge.chosen, served.chosen),
        (Bridge.naming, served.naming),
        (Bridge.structure_columns, served.structure_columns),
        (Bridge.default_structure_column, served.default_structure_column),
        (Bridge.counts, served.counts),
        (Bridge.ids, served.ids),
        (Bridge.ligands, served.ligands),
        (_watch, watches.watch),
        (_unwatch, watches.unwatch),
        reads=True,
    )
    changes = protocol_calls(
        (Bridge.relabel, served.relabel),
        (Bridge.change, served.change),
        (Bridge.add_rows, lambda cells, label, structures:
            served.add_rows(cells, label, structures=structures)),
        (Bridge.write_columns, served.write_columns),
        (Bridge.open_table, served.open_table),
        (Bridge.show, served.show),
        (Bridge.tell, served.tell),
        reads=False,
    )  # fmt: skip
    link = Link({**reads, **changes}, password=password)
    watches.link = link
    link.on_close.append(watches.stop)
    return link


class RemoteTable(Bridge):
    """The table at the other end of *link*."""

    def __init__(self, link: Link) -> None:
        self.link = link
        self._watchers: dict[str, list[Callable[..., None]]] = {
            topic: [] for topic in (*NEWS, *WISHES)
        }
        link.heard = self._heard

    # -- following ----------------------------------------------------------------------------
    def _heard(self, topic: str, values: list[Any]) -> None:
        checked(values, {**NEWS, **WISHES}.get(topic, ()), topic)
        for callback in list(self._watchers.get(topic, ())):
            callback(*values)

    def when_told(self, topic: str, callback: Callable[..., None]) -> None:
        """Do *callback* when the table wants *topic*, one of :data:`WISHES`."""
        self._watchers[topic].append(callback)

    def _follow(self, topic: str, callback: Callable[..., None]) -> Stop:
        watchers = self._watchers[topic]
        if not watchers:
            self.link.call(_watch, topic)
        entry = lambda *values: callback(*values)  # noqa: E731 (its own, however often it is given)
        watchers.append(entry)

        def stop() -> None:
            if entry in watchers:
                watchers.remove(entry)
                if not watchers and not self.link.closed:
                    self.link.call(_unwatch, topic)

        return stop

    def watch_current(self, callback: Callable[[int | None], None]) -> Stop:
        return self._follow(CURRENT, callback)

    def watch_linked(self, callback: Callable[[np.ndarray], None]) -> Stop:
        return self._follow(LINKED, callback)

    def watch_counts(self, callback: Callable[[], None]) -> Stop:
        return self._follow(COUNTS, callback)

    # -- asking -------------------------------------------------------------------------------
    def current(self) -> int | None:
        return self.link.call(Bridge.current)

    def row(self, id: int) -> LinkedLigand | None:
        return self.link.call(Bridge.row, id)

    def has_links(self) -> bool:
        return self.link.call(Bridge.has_links)

    def linked_count(self, proteins: Collection[str]) -> int:
        return self.link.call(Bridge.linked_count, list(proteins))

    def linked_proteins(self) -> set[str]:
        return self.link.call(Bridge.linked_proteins)

    def has_ligand(self, protein: str, label: str) -> bool:
        return self.link.call(Bridge.has_ligand, protein, label)

    def chosen(self, proteins: Collection[str]) -> list[LinkedLigand]:
        return self.link.call(Bridge.chosen, list(proteins))

    def naming(self, protein: str, labels: Collection[str]) -> int:
        return self.link.call(Bridge.naming, protein, list(labels))

    def structure_columns(self) -> list[str]:
        return self.link.call(Bridge.structure_columns)

    def default_structure_column(self) -> str | None:
        return self.link.call(Bridge.default_structure_column)

    def counts(self) -> RowCounts:
        return self.link.call(Bridge.counts)

    def ids(self, scope: str) -> np.ndarray:
        return self.link.call(Bridge.ids, scope)

    def ligands(self, column: str, ids: np.ndarray) -> list[tuple[str, Cell]]:
        found: list[tuple[str, Cell]] = []
        for start in range(0, len(ids), ROWS_AT_ONCE):
            found += self.link.call(Bridge.ligands, column, ids[start : start + ROWS_AT_ONCE])
        return found

    # -- changing -----------------------------------------------------------------------------
    def relabel(self, protein: str, labels: Mapping[str, str], step: str) -> None:
        self.link.call(Bridge.relabel, protein, labels, step)

    def change(self, step: str, rows: RowChange) -> None:
        self.link.call(Bridge.change, step, rows)

    def add_rows(
        self, cells: Mapping[str, Sequence[str]], label: str, *, structures: Collection[str] = ()
    ) -> None:
        self.link.call(Bridge.add_rows, cells, label, list(structures))

    def write_columns(
        self, ids: np.ndarray, columns: Mapping[str, Sequence[object]], label: str
    ) -> None:
        self.link.call(Bridge.write_columns, ids, columns, label)

    def open_table(
        self, columns: Mapping[str, Sequence[object]], title: str, plots: Sequence[Plot] = ()
    ) -> None:
        self.link.call(Bridge.open_table, columns, title, plots)

    def show(self) -> None:
        self.link.call(Bridge.show)

    def tell(self, text: str) -> None:
        self.link.call(Bridge.tell, text)


# -- the viewer's end ----------------------------------------------------------------------------
def viewer_calls(viewer: ViewerBridge) -> dict:
    """What the table may ask of *viewer*; all of it reads, so that both ends can ask at once."""
    return protocol_calls(
        (ViewerBridge.is_empty, viewer.is_empty),
        (ViewerBridge.ligand_refs, viewer.ligand_refs),
        (ViewerBridge.ligand, viewer.ligand),
        (ViewerBridge.pharmacophore_refs, viewer.pharmacophore_refs),
        (ViewerBridge.pharmacophore, viewer.pharmacophore),
        reads=True,
    )


class RemoteViewer(ViewerBridge):
    """The viewer at the other end of *link*."""

    def __init__(self, link: Link, session: Callable[[str], None] = lambda _path: None) -> None:
        """*session* is told which session file the viewer has open."""
        self.link = link
        self._session = session
        link.heard = self._heard

    def _heard(self, topic: str, values: list[Any]) -> None:
        if topic == SESSION:
            checked(values, (str,), topic)
            self._session(values[0])

    def is_empty(self) -> bool:
        return self.link.call(ViewerBridge.is_empty)

    def ligand_refs(self) -> list[LigandRef]:
        return self.link.call(ViewerBridge.ligand_refs)

    def ligand(self, protein: str, label: str) -> bytes | None:
        return self.link.call(ViewerBridge.ligand, protein, label)

    def pharmacophore_refs(self) -> list[PharmRef]:
        return self.link.call(ViewerBridge.pharmacophore_refs)

    def pharmacophore(self, protein: str, id: str) -> str | None:
        return self.link.call(ViewerBridge.pharmacophore, protein, id)


# -- both in one program -------------------------------------------------------------------------
def near_table(table: Bridge) -> RemoteTable:
    """*table* over messages within this program."""
    return RemoteTable(loopback(serve_table(table)))
