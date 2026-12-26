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
"""Turning table columns into plot data.

Everything is keyed by row oid so the GUI can map a hit point back to a row (and to the shared
selection) no matter how the table is sorted or filtered.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.columns import NUMBER, TEXT, TextColumn
from chemsuite.apps.table.model.table.filters import number_values

BLANK_LABEL = "(blank)"
OTHER_LABEL = "Other"
MAX_CATEGORIES = 12


def number_columns(table: Table) -> list[str]:
    return [n for n in table.column_names if table.kind(n) == NUMBER]


def colorable_columns(table: Table) -> list[str]:
    """Columns that can color points: numbers (a scale) and text (categories)."""
    return [n for n in table.column_names if table.kind(n) in (NUMBER, TEXT)]


def numbers(table: Table, name: str, oids: np.ndarray) -> np.ndarray:
    """float64 per oid; NaN where the cell is blank or not a number."""
    return number_values(table.column(name))[table.slots_of(oids)]


def unique_values(table: Table, name: str, limit: int = 200) -> list[str]:
    """The distinct values of a text column, commonest first, blanks left out."""
    column = table.column(name)
    slots = table.slots_of(table.oids)
    texts = column.displays(slots)
    counts: dict[str, int] = {}
    for text in texts:
        if text:
            counts[text] = counts.get(text, 0) + 1
    ordered = sorted(counts, key=lambda value: (-counts[value], value))
    return ordered[:limit]


@dataclass(frozen=True)
class Categories:
    codes: np.ndarray  # int per point, index into labels
    labels: list[str]
    counts: list[int]


def categories(
    table: Table,
    name: str,
    oids: np.ndarray,
    *,
    limit: int = MAX_CATEGORIES,
    among: np.ndarray | None = None,
) -> Categories:
    """The most frequent *limit* values keep their own code; the rest share "Other".

    Labels are ordered by frequency; blank cells get their own "(blank)" category, listed last.
    With *among* (rows that include *oids*), the codes, labels and counts are those of *among*,
    so plots of different parts of it agree.
    """
    if among is not None:
        every = categories(table, name, among, limit=limit)
        order = np.argsort(among)
        codes = every.codes[order[np.searchsorted(among[order], oids)]]
        return Categories(codes, every.labels, every.counts)
    column = table.column(name)
    slots = table.slots_of(oids)
    if isinstance(column, TextColumn):  # group by dictionary code: no string per row
        codes, strings = column.coded(slots)
        counts_all = np.bincount(codes, minlength=len(strings))
        present = np.flatnonzero(counts_all)
        values = np.array([strings[i] for i in present], dtype=object)
        counts = counts_all[present]
        lookup = np.full(len(strings), -1, dtype=np.int64)
        lookup[present] = np.arange(len(present))
        inverse = lookup[codes]
    else:
        texts = np.array(column.displays(slots), dtype=object)
        values, inverse, counts = np.unique(texts, return_inverse=True, return_counts=True)
    texts = inverse  # only its length is used below
    order = sorted(range(len(values)), key=lambda i: (values[i] == "", -counts[i], values[i]))
    keep = [i for i in order if values[i] != ""][:limit]
    remap = np.full(len(values), -1, dtype=np.int64)
    labels: list[str] = []
    for code, i in enumerate(keep):
        remap[i] = code
        labels.append(str(values[i]))
    others = [i for i in order if values[i] != "" and remap[i] < 0]
    if others:
        remap[others] = len(labels)
        labels.append(OTHER_LABEL)
    blank = np.flatnonzero(values == "")
    if len(blank):
        remap[blank] = len(labels)
        labels.append(BLANK_LABEL)
    codes = remap[inverse] if len(texts) else np.empty(0, dtype=np.int64)
    counts_out = np.bincount(codes, minlength=len(labels)).tolist() if len(codes) else []
    return Categories(codes, labels, counts_out)


@dataclass(frozen=True)
class XY:
    """Points with both coordinates present, plus how many rows were left out."""

    oids: np.ndarray
    x: np.ndarray
    y: np.ndarray
    missing: int
    nonpositive: int = 0  # rows left out because a log axis cannot show zero or below

    def __len__(self) -> int:
        return len(self.oids)


def log_values(values: np.ndarray) -> tuple[np.ndarray, int]:
    """log10 of *values* for a log axis, NaN where a value is zero or below; and how many such
    values there were (blanks are not counted)."""
    finite = np.isfinite(values)
    positive = finite & (values > 0)
    logged = np.full(len(values), np.nan)
    logged[positive] = np.log10(values[positive])
    return logged, int((finite & ~positive).sum())


def xy(
    table: Table, x: str, y: str, oids: np.ndarray, *, log_x: bool = False, log_y: bool = False
) -> XY:
    """Points with both values; a log axis takes log10 of its values and leaves out the rows
    whose value is zero or below, counted apart from the blanks."""
    xs, ys = numbers(table, x, oids), numbers(table, y, oids)
    ok = np.isfinite(xs) & np.isfinite(ys)
    shown = ok.copy()
    if log_x:
        shown &= xs > 0
    if log_y:
        shown &= ys > 0
    xs, ys = xs[shown], ys[shown]
    if log_x:
        xs = np.log10(xs)
    if log_y:
        ys = np.log10(ys)
    return XY(oids[shown], xs, ys, int((~ok).sum()), int((ok & ~shown).sum()))
