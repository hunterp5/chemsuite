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
frozen classes here. It crosses as messages (:mod:`.messages`, :mod:`.remote`), within one program
as between two, and these protocols' annotations are what each message is checked against.
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Annotated, Any, Protocol

import numpy as np

from .messages import Array, value

#: a molecule as the table stores it: a blob, text not parsed yet, or None for a blank cell
Cell = bytes | str | None
#: rows, by id
Ids = Annotated[np.ndarray, Array("iu", (None,))]
#: a move in space: a 4 x 4 matrix
Transform = Annotated[np.ndarray, Array("f", (4, 4))]
#: stops what a ``watch_*`` started
Stop = Callable[[], None]


@value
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


@value
@dataclass(frozen=True)
class RowCounts:
    """How many rows each scope holds now."""

    all: int = 0
    shown: int = 0
    selected: int = 0


@value
@dataclass(frozen=True)
class Plot:
    """A plot to open with a table: its kind and its settings, by name."""

    kind: str
    spec: Mapping[str, Any] = field(default_factory=dict)


@value
@dataclass(frozen=True)
class RemoveLinked:
    """The rows linked to *proteins* go."""

    proteins: tuple[str, ...]


@value
@dataclass(frozen=True, eq=False)
class MoveLinked:
    """The 3D ligands of the rows linked to each protein move with it: ``(protein, 4 x 4
    transform)`` pairs."""

    moved: tuple[tuple[str, Transform], ...]


#: what an edit of the viewer's does to the rows linked to its proteins
RowChange = RemoveLinked | MoveLinked


@value
@dataclass(frozen=True)
class LigandRef:
    """A ligand of one of the viewer's proteins."""

    protein: str  # the protein's id
    protein_name: str
    label: str  # the residue, as ``A/ATP 355``

    @property
    def title(self) -> str:
        return f"{self.protein_name} ▸ {self.label}"


@value
@dataclass(frozen=True)
class PharmRef:
    """A pharmacophore the viewer keeps, for a table that wants to screen by it.

    *summary* is what it holds, already worded by the viewer (``9 features, 20 exclusions``), so
    the table need not know the feature types to show a chemist which one to pick.
    """

    protein: str  # the protein's id, whose frame the hypothesis is in
    protein_name: str
    id: str  # the hypothesis's id in the viewer's store (``h1``, ``h2``, …)
    name: str
    features: int = 0
    summary: str = ""

    @property
    def title(self) -> str:
        return f"{self.protein_name} ▸ {self.name}"


class ViewerBridge(Protocol):
    """The viewer, as far as the table knows it. Everything here only reads: the table may ask
    while the viewer waits for it."""

    def is_empty(self) -> bool:
        """Whether nothing was opened in it: closing it loses nothing."""
        ...

    def ligand_refs(self) -> list[LigandRef]:
        """Every ligand of every protein in the viewer, in order."""
        ...

    def ligand(self, protein: str, label: str) -> bytes | None:
        """The ligand *label* of *protein*, its heavy atoms in their pose, as a stored molecule;
        None if either has gone."""
        ...

    def pharmacophore_refs(self) -> list[PharmRef]:
        """Every pharmacophore the viewer keeps, of every protein, in order."""
        ...

    def pharmacophore(self, protein: str, id: str) -> str | None:
        """The hypothesis *id* of *protein* as its own JSON
        (:meth:`~chemsuite.chem.pharmacophore.model.Hypothesis.to_json`), in that protein's frame;
        None if either has gone. The table reads it with the shared engine's own model, so the
        viewer's store never crosses."""
        ...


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

    def relabel(self, protein: str, labels: Mapping[str, str], step: str) -> None:
        """Rename *protein*'s ligand labels in its rows, as one step of the table's called
        *step*."""
        ...

    def change(self, step: str, rows: RowChange) -> None:
        """Make *rows* happen, as one step of the table's called *step*."""
        ...

    # -- structures to work on ----------------------------------------------------------------
    def structure_columns(self) -> list[str]: ...

    def default_structure_column(self) -> str | None: ...

    def counts(self) -> RowCounts: ...

    def watch_counts(self, callback: Callable[[], None]) -> Stop:
        """Call *callback* when the rows, the filters or the selection change."""
        ...

    def ids(self, scope: str) -> Ids:
        """The rows in *scope*: ``all``, ``shown`` or ``selected``."""
        ...

    def ligands(self, column: str, ids: Ids) -> list[tuple[str, Cell]]:
        """What each of *ids* is called and the structure *column* holds for it, in order."""
        ...

    # -- results ------------------------------------------------------------------------------
    def add_rows(
        self, cells: Mapping[str, Sequence[str]], label: str, *, structures: Collection[str] = ()
    ) -> None:
        """Append rows, the columns named in *structures* holding molecules."""
        ...

    def write_columns(self, ids: Ids, columns: Mapping[str, Sequence[object]], label: str) -> None:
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
