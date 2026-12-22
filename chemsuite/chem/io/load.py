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

"""Reading compound files: each format's own reader, and the structures of any of them."""

from __future__ import annotations

from collections.abc import Iterable
from concurrent.futures import Executor
from pathlib import Path

from chemsuite.core.jobs import CancelToken, Progress

from . import delimited, mol2, molecules, rdf, sdf, xlsx
from .formats import CSV, MOL2, RDF, RXN, SDF, SMILES, TSV, XLSX, Batch, Structures, split_suffix

#: the column a record's name is read from where the file has no titles
NAME = "Name"


def read_batches(
    path: str | Path,
    *,
    executor: Executor | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
    structure_column: str | None = delimited.AUTO,
) -> Iterable[Batch]:
    fmt, _ = split_suffix(path)
    if fmt == SDF:
        return sdf.read_sdf(path, executor=executor, progress=progress, cancel=cancel)
    if fmt in (CSV, TSV):
        return delimited.read_delimited(
            path, structure_column=structure_column, progress=progress, cancel=cancel
        )
    if fmt == SMILES:
        return delimited.read_smiles(path, progress=progress, cancel=cancel)
    if fmt == XLSX:
        return xlsx.read_xlsx(path, structure_column=structure_column, cancel=cancel)
    if fmt in (RDF, RXN):
        return rdf.read_rdf(path, executor=executor, progress=progress, cancel=cancel)
    if fmt == MOL2:
        return mol2.read_mol2(path, executor=executor, progress=progress, cancel=cancel)
    if fmt in molecules.FORMATS:
        return molecules.read_molecules(path, cancel=cancel)
    raise AssertionError(fmt)  # split_suffix only returns known formats


def read_named_structures(
    path: str | Path, *, cancel: CancelToken | None = None
) -> list[tuple[str, bytes | str | None]]:
    """Every structure of a molecule file as it is stored (a blob, text not parsed yet, or None
    for a blank), with the title or name the file gives it ("" for none)."""
    out: list[tuple[str, bytes | str | None]] = []
    for batch in read_batches(path, cancel=cancel):
        column = next((v for v in batch.values() if isinstance(v, Structures)), None)
        if column is None:
            continue
        titles = batch.get(sdf.TITLE) or batch.get(NAME) or ()
        for i, cell in enumerate(column.inputs()):
            named = i < len(titles) and titles[i] is not None
            out.append((str(titles[i]).strip() if named else "", cell))
    return out
