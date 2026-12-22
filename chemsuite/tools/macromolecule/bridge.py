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
"""What passes between the viewer and the table: the whole of it, as plain values.

The viewer is on the way to being an application of its own (``docs/ROADMAP.md`` §7.0l), so
its commands know the table only as a :class:`Bridge`. Nothing live crosses one: no table, no
column, no window, only ids, text, numbers, molecules as stored bytes or text, and the small
frozen classes here. That is what lets a bridge become messages between two programs.

One exception is left until the viewer has a document of its own: :meth:`Bridge.relabel` hands
back ops of the document both still share, so that a renamed ligand and its rows are one undo
step. :meth:`~.context.ViewerContext.edit` takes a :data:`RowChange` for the same reason.
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, Protocol

import numpy as np

#: a molecule as the table stores it: a blob, text not parsed yet, or None for a blank cell
Cell = bytes | str | None
#: stops what a ``watch_*`` started
Stop = Callable[[], None]


@dataclass(frozen=True)
class LinkedLigand:
    """A row as the viewer reads it: the protein it names, which ligand, and its own pose."""

    id: int
    protein: str | None  # None: the table has no column linking rows to proteins
    label: str = ""  # the residue, as ``A/ATP 355``
    ligand: Cell = None
    smiles: str = ""
    run: str = ""  # the MD run its pose was taken from, by key
    frame: int | None = None  # and the frame there, from 0


@dataclass(frozen=True)
class RowCounts:
    """How many rows each scope holds now."""

    all: int = 0
    shown: int = 0
    selected: int = 0


@dataclass(frozen=True)
class Plot:
    """A plot to open with a table: its kind and its settings, by name."""

    kind: str
    spec: Mapping[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class RemoveLinked:
    """The rows linked to *proteins* go."""

    proteins: tuple[str, ...]


@dataclass(frozen=True, eq=False)
class MoveLinked:
    """The 3D ligands of the rows linked to each protein move with it: ``(protein, 4 x 4
    transform)`` pairs."""

    moved: tuple[tuple[str, np.ndarray], ...]


#: what an edit of the viewer's does to the rows linked to its proteins
RowChange = RemoveLinked | MoveLinked


class Bridge(Protocol):
    """The table, as far as the viewer knows it."""

    # -- the current row ----------------------------------------------------------------------
    def current(self) -> int | None:
        """The table's current row, if any."""
        ...

    def watch_current(self, callback: Callable[[int | None], None]) -> Stop:
        """Call *callback* with the new current row whenever it changes."""
        ...

    def watch_linked(self, callback: Callable[[np.ndarray], None]) -> Stop:
        """Call *callback* with the rows whose protein, ligand label or ligand changed."""
        ...

    def row(self, id: int) -> LinkedLigand | None:
        """What row *id* says, or None when there is no such row."""
        ...

    # -- rows linked to proteins --------------------------------------------------------------
    def has_links(self) -> bool:
        """Whether the table has a column linking rows to proteins."""
        ...

    def linked_count(self, proteins: Collection[str]) -> int:
        """How many rows name one of *proteins*."""
        ...

    def linked_proteins(self) -> set[str]:
        """The proteins the rows name."""
        ...

    def has_ligand(self, protein: str, label: str) -> bool:
        """Whether a row holds the ligand *label* of *protein*."""
        ...

    def chosen(self, proteins: Collection[str]) -> list[LinkedLigand]:
        """The selected rows (every row when none is) that name one of *proteins*."""
        ...

    def naming(self, protein: str, labels: Collection[str]) -> int:
        """How many rows linked to *protein* name one of these ligand labels."""
        ...

    def relabel(self, protein: str, labels: Mapping[str, str]) -> Sequence[object]:
        """The ops renaming *protein*'s ligand labels in its rows (see the module docstring)."""
        ...

    # -- structures to work on ----------------------------------------------------------------
    def structure_columns(self) -> list[str]: ...

    def default_structure_column(self) -> str | None: ...

    def counts(self) -> RowCounts: ...

    def watch_counts(self, callback: Callable[[], None]) -> Stop:
        """Call *callback* when the rows, the filters or the selection change."""
        ...

    def ids(self, scope: str) -> np.ndarray:
        """The rows in *scope*: ``all``, ``shown`` or ``selected``."""
        ...

    def ligands(self, column: str, ids: np.ndarray) -> list[tuple[str, Cell]]:
        """What each of *ids* is called and the structure *column* holds for it, in order."""
        ...

    # -- results ------------------------------------------------------------------------------
    def add_rows(
        self, cells: Mapping[str, Sequence[str]], label: str, *, structures: Collection[str] = ()
    ) -> None:
        """Append rows, the columns named in *structures* holding molecules."""
        ...

    def write_columns(
        self, ids: np.ndarray, columns: Mapping[str, Sequence[object]], label: str
    ) -> None:
        """Write *columns* over the rows *ids*, replacing columns of those names."""
        ...

    def open_table(
        self, columns: Mapping[str, Sequence[object]], title: str, plots: Sequence[Plot] = ()
    ) -> None:
        """Open *columns* as a new table of its own, with *plots* of it."""
        ...

    # -- the table's window -------------------------------------------------------------------
    def show(self) -> None:
        """Bring the table forward."""
        ...

    def tell(self, text: str) -> None:
        """Say *text* at the table's foot."""
        ...
