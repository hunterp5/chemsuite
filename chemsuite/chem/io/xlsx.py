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

"""Excel workbooks (.xlsx) via openpyxl, imported only when an Excel file is opened or saved."""

from __future__ import annotations

import datetime as dt
from collections.abc import Iterator
from pathlib import Path

from chemsuite.core.jobs import CancelToken, check

from .delimited import AUTO, CHUNK_ROWS
from .formats import (
    Batch,
    Reactions,
    Structures,
    guess_structure_column,
    reaction_columns,
    unique_headers,
)


def _cell(value: object) -> object:
    if isinstance(value, dt.datetime):
        return value.isoformat(sep=" ", timespec="seconds")
    if isinstance(value, dt.date | dt.time):
        return value.isoformat()
    return value


def text_cell(sheet, text: str | None) -> object:
    """*text* as a cell of a write-only *sheet*. openpyxl stores a text that starts with "=" as a
    formula, so such a one says that it is text."""
    if text and text[0] == "=":
        from openpyxl.cell import WriteOnlyCell

        cell = WriteOnlyCell(sheet, value=text)
        cell.data_type = "s"
        return cell
    return text or None


def read_xlsx(
    path: str | Path,
    *,
    sheet: str | None = None,
    structure_column: str | None = AUTO,
    chunk_rows: int = CHUNK_ROWS,
    cancel: CancelToken | None = None,
) -> Iterator[Batch]:
    """Rows of the first (or named) sheet; the first row is the header."""
    import openpyxl

    workbook = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        worksheet = workbook[sheet] if sheet else workbook.worksheets[0]
        rows = worksheet.iter_rows(values_only=True)
        header = next(rows, None)
        if header is None:
            return
        headers = unique_headers(["" if h is None else str(h) for h in header])
        auto = structure_column == AUTO
        if auto:
            structure_column = guess_structure_column(headers)
        reactions: set[str] | None = None

        def batch(rows: list[tuple]) -> Batch:
            nonlocal reactions, structure_column
            if reactions is None:  # decided once, from the first rows
                reactions = reaction_columns(headers, rows)
                if not auto:
                    reactions.discard(structure_column)  # named as structures on purpose
                if auto and structure_column in reactions:
                    structure_column = guess_structure_column(
                        [h for h in headers if h not in reactions]
                    )
            return _batch(headers, rows, structure_column, reactions)

        chunk: list[tuple] = []
        for row in rows:
            if row and any(v is not None and v != "" for v in row):
                chunk.append(row)
            if len(chunk) >= chunk_rows:
                check(cancel)
                yield batch(chunk)
                chunk = []
        if chunk:
            yield batch(chunk)
    finally:
        workbook.close()


def _batch(
    headers: list[str], rows: list[tuple], structure: str | None, reactions: set[str]
) -> Batch:
    batch: dict[str, object] = {}
    for i, name in enumerate(headers):
        values = [_cell(row[i]) if i < len(row) else None for row in rows]
        if name == structure:
            batch[name] = Structures(["" if v is None else str(v) for v in values])
        elif name in reactions:
            batch[name] = Reactions(["" if v is None else str(v) for v in values])
        else:
            batch[name] = values
    return batch  # type: ignore[return-value]
