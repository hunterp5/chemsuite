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
"""Turning a run's CSV into rows.

The columns a run writes depend on which generator ran, and REINVENT documents none of them, so
**the header is read and never assumed** — a column this module does not recognise is kept under
its own name rather than dropped, the way retrosynthesis keeps statistics it was not expecting.
Phase 0 §4 recorded the headers of all four generators; §4a recorded the two rows that have to go:

- ``SMILES_state`` is the validity flag. A row whose state is not 1 did not parse, and REINVENT
  writes those out too.
- **Beamsearch returns the seed itself as its own top hit** (Tanimoto 1.0), so a molecule
  identical to the structure it was generated from is dropped unless the chemist asks to keep it.

Nothing here builds a :class:`~chemsuite.apps.table.model.table.Table`: it returns plain columns,
and the tool makes the table. That keeps this module Qt-free and keeps table writes out of the tool.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

from .config import Generator

#: the column a generated structure lands in
STRUCTURE = "Structure"
#: the seed a row came from, which is how a generated row is traced back
INPUT = "Input Structure"
#: REINVENT's own names, as the table should show them
TITLES = {
    "SMILES": STRUCTURE,
    "Input_SMILES": INPUT,
    "Tanimoto": "Tanimoto",
    "NLL": "NLL",
    "Scaffold": "Scaffold",
    "R-groups": "R-groups",
    "Warheads": "Warheads",
    "Linker": "Linker",
    # a staged-learning run's own columns (``docs/generate/phase2.md`` §4)
    "Score": "Score",
    "Agent": "Agent NLL",
    "Prior": "Prior NLL",
    "Target": "Target NLL",
    "step": "Step",
}
#: read to decide what to keep, never shown
VALIDITY = "SMILES_state"
#: columns holding a structure, so the table parses them
STRUCTURE_COLUMNS = (STRUCTURE, INPUT)


@dataclass(frozen=True)
class Generated:
    """What a run produced, as columns ready for a table."""

    columns: dict[str, list[str]] = field(default_factory=dict)
    #: rows REINVENT wrote that did not parse (``SMILES_state`` not 1)
    invalid: int = 0
    #: rows identical to the seed they came from
    same_as_input: int = 0

    @property
    def count(self) -> int:
        first = next(iter(self.columns.values()), [])
        return len(first)

    @property
    def structures(self) -> tuple[str, ...]:
        """The columns the table should parse as structures."""
        return tuple(name for name in STRUCTURE_COLUMNS if name in self.columns)


def read_csv(path: Path, generator: Generator, *, drop_input: bool = True) -> Generated:
    """The rows in *path*, named for the table and filtered as phase 0 §4a requires.

    A missing file, an empty one or one with only a header gives an empty result rather than an
    error: a run that was cancelled before it wrote anything is a normal outcome.
    """
    rows, header = rows_of(path)
    if not header:
        return Generated()

    keep = [name for name in header if name != VALIDITY]
    columns: dict[str, list[str]] = {TITLES.get(name, name): [] for name in keep}
    invalid = 0
    same = 0
    for row in rows:
        if not is_valid(row, header):
            invalid += 1
            continue
        if drop_input and _is_its_input(row):
            same += 1
            continue
        for name in keep:
            columns[TITLES.get(name, name)].append(row.get(name, "") or "")
    return Generated(columns=columns, invalid=invalid, same_as_input=same)


def rows_of(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    """The CSV's rows and its header, or ``([], [])`` when there is nothing to read.

    Shared with :mod:`chemsuite.apps.table.generate.learn`, which reads a campaign's summary CSV the
    same header-driven way.
    """
    if not Path(path).is_file():
        return [], []
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    if not text.strip():
        return [], []
    reader = csv.DictReader(text.splitlines())
    header = list(reader.fieldnames or [])
    if not header:
        return [], []
    return list(reader), header


def is_valid(row: dict[str, str], header: list[str]) -> bool:
    """Whether REINVENT managed to parse this molecule.

    A generator that writes no validity flag is taken at its word.
    """
    if VALIDITY not in header:
        return bool((row.get("SMILES") or "").strip())
    return (row.get(VALIDITY) or "").strip() == "1"


def _is_its_input(row: dict[str, str]) -> bool:
    """Whether the molecule is the seed it was generated from, written back out."""
    seed = (row.get("Input_SMILES") or "").strip()
    return bool(seed) and seed == (row.get("SMILES") or "").strip()
