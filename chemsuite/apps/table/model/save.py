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

"""Writing a table's rows to a compound file, in each format chemsuite saves."""

from __future__ import annotations

import csv
import datetime as dt
from collections.abc import Sequence
from concurrent.futures import Executor
from pathlib import Path

import numpy as np
from rdkit import Chem

from chemsuite.apps.table.model.table import NUMBER, Table
from chemsuite.apps.table.model.table.columns import NumberColumn, ReactionColumn, StructureColumn
from chemsuite.chem.io.formats import (
    CDXML,
    CSV,
    INCHI,
    MAE,
    MOL2,
    MRV,
    RDF,
    RXN,
    SDF,
    SMILES,
    TSV,
    XLSX,
    XYZ,
    atomic_write,
    split_suffix,
)
from chemsuite.chem.io.mol2 import mol2_block
from chemsuite.chem.io.rdf import rxn_blocks
from chemsuite.chem.io.sdf import (
    ADD_H,
    AS_STORED,
    HYDROGENS,
    REMOVE_H,
    TITLE,
    conformer_blocks,
    energy_fields,
    field_name,
    field_value,
    molblock,
)
from chemsuite.core.jobs import CancelToken, Progress, check
from chemsuite.core.jobs.parallel import ordered_map
from chemsuite.core.mols import as_drawn, with_hydrogens, without_hydrogens

#: The delimiters an export can offer, ``(label, character)``.
EXPORT_DELIMITERS = (
    ("Tab", "\t"),
    ("Comma", ","),
    ("Semicolon", ";"),
    ("Pipe", "|"),
    ("Space", " "),
)
WRITE_CHUNK = 256  # reactions per worker task when writing
#: Formats chemsuite writes with :func:`write_molecules`.
WRITE_FORMATS = frozenset({CDXML, MRV, MAE, XYZ, INCHI})
_ONE_MOLECULE = frozenset({CDXML, MRV})


def save_table(
    table: Table,
    path: str | Path,
    *,
    oids: Sequence[int] | np.ndarray | None = None,
    columns: Sequence[str] | None = None,
    structure: str | None = None,
    delimiter: str | None = None,
    header: bool | None = None,
    name_column: str | None = None,
    executor: Executor | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> None:
    """Export to the format given by *path*'s suffix (written atomically). *executor* lays out
    reactions for RD files in worker processes.

    Text and SMILES files take a *delimiter* (else comma for ``.csv``, tab otherwise) and
    *header* (else a header line for tables, none for SMILES). A SMILES file's names come
    from *name_column*: None picks ``Name``, ``Title`` or ``ID``; ``""`` writes no names."""
    fmt, gzipped = split_suffix(path)
    if gzipped:
        raise ValueError("saving compressed files is not supported")
    check(cancel)
    if fmt == SDF:
        write_sdf(
            table,
            path,
            oids=oids,
            structure=structure,
            columns=columns,
            progress=progress,
            cancel=cancel,
        )
    elif fmt in (CSV, TSV):
        write_delimited(
            table,
            path,
            delimiter=delimiter or ("," if fmt == CSV else "\t"),
            oids=oids,
            columns=columns,
            header=True if header is None else header,
            progress=progress,
            cancel=cancel,
        )
    elif fmt == SMILES:
        structure = structure or first_structure_column(table)
        if name_column is None:
            name_column = next((c for c in ("Name", "Title", "ID") if c in table), None)
        write_smiles(
            table,
            path,
            structure=structure,
            name_column=name_column,
            oids=oids,
            delimiter=delimiter or "\t",
            header=bool(header),
        )
    elif fmt == XLSX:
        write_xlsx(table, path, oids=oids, columns=columns, cancel=cancel)
    elif fmt == RDF:
        write_rdf(
            table,
            path,
            oids=oids,
            columns=columns,
            executor=executor,
            progress=progress,
            cancel=cancel,
        )
    elif fmt == MOL2:
        write_mol2(table, path, oids=oids, structure=structure, progress=progress, cancel=cancel)
    elif fmt in WRITE_FORMATS:
        write_molecules(table, path, oids=oids, structure=structure, columns=columns, cancel=cancel)
    elif fmt == RXN:
        rows = table.oids if oids is None else np.asarray(oids)
        if len(rows) != 1:
            raise ValueError("an RXN file holds one reaction: save several as an RD file")
        write_rxn(table, path, int(rows[0]))


def write_delimited(
    table: Table,
    path: str | Path,
    *,
    delimiter: str = ",",
    oids: Sequence[int] | np.ndarray | None = None,
    columns: Sequence[str] | None = None,
    header: bool = True,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> None:
    """Write the cells exactly as displayed; structure columns are written as their SMILES.
    *header* writes the column names as the first line."""
    names = list(columns or table.column_names)
    slots = np.arange(len(table)) if oids is None else table.slots_of(oids)
    with atomic_write(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter=delimiter, lineterminator="\n")
        if header:
            writer.writerow(names)
        for start in range(0, len(slots), 4096):
            check(cancel)
            chunk = slots[start : start + 4096]
            cells = [table.column(name).displays(chunk) for name in names]
            writer.writerows(zip(*cells, strict=True))
            if progress is not None:
                progress(min(start + 4096, len(slots)), len(slots))


def write_smiles(
    table: Table,
    path: str | Path,
    *,
    structure: str,
    name_column: str | None = None,
    oids: Sequence[int] | np.ndarray | None = None,
    delimiter: str = "\t",
    header: bool = False,
) -> None:
    """One SMILES per line, then *name_column*'s value after *delimiter*. *header* writes
    ``SMILES`` and the name column's name first. After a comma, ``;`` or ``|`` a name is
    quoted where it needs to be; after a tab or space the rest of the line is the name."""
    column = table.column(structure)
    names = table.column(name_column) if name_column else None
    slots = np.arange(len(table)) if oids is None else table.slots_of(oids)
    quoted = delimiter not in ("\t", " ")
    with atomic_write(path, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.writer(handle, delimiter=delimiter, lineterminator="\n")

        def write(smiles: str, name: str) -> None:
            if not name:
                handle.write(f"{smiles}\n")
            elif quoted:
                writer.writerow([smiles, name])
            else:
                handle.write(f"{smiles}{delimiter}{name}\n")

        if header:
            write("SMILES", name_column or "")
        for slot in slots.tolist():
            smiles = column.display(slot)
            if "\n" in smiles:  # an unparsed molfile cannot be written to a SMILES list
                smiles = ""
            name = names.display(slot).replace("\n", " ") if names is not None else ""
            write(smiles, name)


def write_xlsx(
    table: Table,
    path: str | Path,
    *,
    oids: Sequence[int] | np.ndarray | None = None,
    columns: Sequence[str] | None = None,
    cancel: CancelToken | None = None,
) -> None:
    """Numbers are written as numbers (so Excel can compute with them), everything else as text."""
    import openpyxl
    from openpyxl.cell import WriteOnlyCell

    names = list(columns or table.column_names)
    slots = np.arange(len(table)) if oids is None else table.slots_of(oids)
    workbook = openpyxl.Workbook(write_only=True)
    sheet = workbook.create_sheet("chemsuite")

    def text_cell(text: str | None) -> object:
        # openpyxl stores a string starting with "=" as a formula: say it is text
        if text and text[0] == "=":
            cell = WriteOnlyCell(sheet, value=text)
            cell.data_type = "s"
            return cell
        return text or None

    sheet.append([text_cell(name) for name in names])
    for start in range(0, len(slots), 4096):
        check(cancel)
        chunk = slots[start : start + 4096]
        cells = []
        for name in names:
            column = table.column(name)
            if column.kind == NUMBER:
                values = column.values(chunk)
                cells.append([None if np.isnan(v) else float(v) for v in values])
            else:
                cells.append([text_cell(text) for text in column.displays(chunk)])
        for row in zip(*cells, strict=True):
            sheet.append(list(row))
    with atomic_write(path, "wb") as handle:
        workbook.save(handle)


def write_sdf(
    table: Table,
    path: str | Path,
    *,
    oids: Sequence[int] | np.ndarray | None = None,
    structure: str | None = None,
    columns: Sequence[str] | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
    all_conformers: bool = False,
    hydrogens: str = AS_STORED,
) -> None:
    """Write rows as an SD file. Other columns become data fields (all of them by default).

    *structure* defaults to the first structure column. A ``Title`` column becomes each
    record's title line. Invalid structures read from a molfile are written back as read.
    With *all_conformers*, a row whose molecule has several conformers is written once per
    conformer (lowest energy first, as stored), with a ``Conformer`` field numbering them, and
    each conformer's stored energy, relative energy, population and force field as fields.
    *hydrogens* writes the hydrogens as stored, adds every one (placed on each conformer) or
    removes them (:data:`HYDROGENS`).
    """
    if hydrogens not in HYDROGENS:
        raise ValueError(f"unknown hydrogens option {hydrogens!r}")
    structure = structure or first_structure_column(table)
    column = table.column(structure)
    if not isinstance(column, StructureColumn):
        raise ValueError(f"{structure!r} is not a structure column")
    fields = [c for c in (columns or table.column_names) if c not in (structure, TITLE)]
    slots = np.arange(len(table)) if oids is None else table.slots_of(oids)
    titles = table.column(TITLE) if TITLE in table else None
    tags = {name: field_name(name) for name in fields}
    step = 16 if all_conformers else 2048  # rows between cancel checks and progress
    with atomic_write(path, "w", encoding="utf-8", newline="\n") as handle:
        for start in range(0, len(slots), step):
            check(cancel)
            chunk = slots[start : start + step]
            values = {name: table.column(name).displays(chunk) for name in fields}
            for i, slot in enumerate(chunk.tolist()):
                title = titles.display(slot) if titles is not None else ""
                mol = column.mol(slot)
                if mol is not None:
                    mol = _with(mol, hydrogens)
                conformers = mol.GetNumConformers() if all_conformers and mol is not None else 0
                if conformers > 1:
                    blocks = conformer_blocks(mol, title)
                else:
                    text = column.display(slot) if mol is None else ""
                    blocks = [molblock(mol, text, title)]
                for index, block in enumerate(blocks):
                    conformer = index if conformers > 1 else None
                    handle.write(block)
                    handle.write("\n")
                    if conformer is not None:
                        handle.write(f"> <Conformer>\n{index + 1}\n\n")
                    if conformers:
                        handle.write(energy_fields(mol.GetConformers()[index]))
                    for name in fields:
                        handle.write(f"> <{tags[name]}>\n{field_value(values[name][i])}\n\n")
                    handle.write("$$$$\n")
            if progress is not None:
                progress(min(start + step, len(slots)), len(slots))


def _with(mol: Chem.Mol, hydrogens: str) -> Chem.Mol:
    """*mol* with its hydrogens as the export asks."""
    if hydrogens == ADD_H:
        return with_hydrogens(mol)
    if hydrogens == REMOVE_H:
        return without_hydrogens(mol)
    return mol


def first_structure_column(table: Table) -> str:
    for name in table.column_names:
        if isinstance(table.column(name), StructureColumn):
            return name
    raise ValueError("the table has no structure column")


def write_mol2(
    table: Table,
    path: str | Path,
    *,
    oids: Sequence[int] | np.ndarray | None = None,
    structure: str | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> None:
    """Write rows as a mol2 file, one record per row; a ``Title`` column names each record.
    A cell with no molecule (blank or invalid) is skipped: mol2 has no empty record."""
    structure = structure or first_structure_column(table)
    column = table.column(structure)
    if not isinstance(column, StructureColumn):
        raise ValueError(f"{structure!r} is not a structure column")
    slots = np.arange(len(table)) if oids is None else table.slots_of(oids)
    titles = table.column(TITLE) if TITLE in table else None
    with atomic_write(path, "w", encoding="utf-8", newline="\n") as handle:
        for start in range(0, len(slots), 512):
            check(cancel)
            for slot in slots[start : start + 512].tolist():
                mol = column.mol(slot)
                if mol is None or not mol.GetNumAtoms():
                    continue
                title = titles.display(slot) if titles is not None else ""
                handle.write(mol2_block(mol, title))
            if progress is not None:
                progress(min(start + 512, len(slots)), len(slots))


def write_molecules(
    table: Table,
    path: str | Path,
    *,
    oids: Sequence[int] | None = None,
    structure: str | None = None,
    columns: Sequence[str] | None = None,
    cancel: CancelToken | None = None,
) -> None:
    """Write rows as a Maestro, XYZ, InChI, CDXML or MRV file (chosen by *path*'s suffix).

    Rows without a valid structure are left out: these formats cannot hold one. A ``Title``
    column names each molecule; for Maestro the other columns (all by default) become
    properties, numbers as real-valued ones.
    """
    fmt, _ = split_suffix(path)
    if fmt not in WRITE_FORMATS:
        raise ValueError(f"chemsuite does not write {fmt.upper()} files")
    structure = structure or first_structure_column(table)
    column = table.column(structure)
    if not isinstance(column, StructureColumn):
        raise ValueError(f"{structure!r} is not a structure column")
    slots = range(len(table)) if oids is None else table.slots_of(oids).tolist()
    titles = table.column(TITLE) if TITLE in table else None
    rows = [(slot, column.mol(slot)) for slot in slots]
    rows = [(slot, mol) for slot, mol in rows if mol is not None and mol.GetNumAtoms()]
    if not rows:
        raise ValueError("no row has a valid structure to write")
    if fmt in _ONE_MOLECULE and len(rows) != 1:
        raise ValueError(
            f"a {fmt.upper()} file holds one molecule: export one row, or use an SD file"
        )
    if fmt == XYZ:
        flat = sum(1 for _, mol in rows if not _has_3d(mol))
        if flat:
            raise ValueError(
                f"XYZ needs 3D coordinates and {flat} of the rows have none: "
                "generate conformers first"
            )
    named = []
    for slot, mol in rows:
        check(cancel)
        mol = Chem.Mol(mol)  # the column's molecule is shared
        mol.SetProp("_Name", titles.display(slot) if titles is not None else "")
        named.append((slot, mol))
    if fmt == MAE:
        _write_maestro(table, path, named, structure, columns)
        return
    with atomic_write(path, "w", encoding="utf-8", newline="\n") as handle:
        if fmt == XYZ:  # every atom, hydrogens included, as quantum chemistry programs expect
            for _, mol in named:
                handle.write(Chem.MolToXYZBlock(Chem.AddHs(mol, addCoords=True)))
        elif fmt == INCHI:
            for _, mol in named:
                name = mol.GetProp("_Name")
                handle.write(Chem.MolToInchi(as_drawn(mol)) + (f"\t{name}" if name else "") + "\n")
        elif fmt == MRV:
            handle.write(Chem.MolToMrvBlock(named[0][1]))
        else:
            handle.write(Chem.MolToCDXMLBlock(named[0][1]))


def _has_3d(mol: Chem.Mol) -> bool:
    return mol.GetNumConformers() > 0 and mol.GetConformer().Is3D()


def _write_maestro(
    table: Table,
    path: str | Path,
    rows: list[tuple[int, Chem.Mol]],
    structure: str,
    columns: Sequence[str] | None,
) -> None:
    names = [c for c in (columns or table.column_names) if c not in (structure, TITLE)]
    names = [n for n in names if not isinstance(table.column(n), StructureColumn)]
    with atomic_write(path, "w", encoding="utf-8", newline="\n") as handle:
        writer = Chem.MaeWriter(handle)
        for slot, mol in rows:
            for name in names:
                values = table.column(name)
                if isinstance(values, NumberColumn):
                    number = values.value(slot)
                    if number is not None:
                        mol.SetDoubleProp(name, number)
                elif text := values.display(slot):
                    mol.SetProp(name, text)
            writer.write(mol)
        writer.close()


def write_rdf(
    table: Table,
    path: str | Path,
    *,
    oids: Sequence[int] | np.ndarray | None = None,
    reaction: str | None = None,
    columns: Sequence[str] | None = None,
    executor: Executor | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> None:
    """Write rows as an RD file: one ``$RFMT`` record per row with the reaction as an RXN block
    and the other columns (all by default) as ``$DTYPE`` / ``$DATUM`` data.

    *reaction* defaults to the first reaction column. Reactions with no coordinates are laid
    out as the sketcher lays them out, in worker processes with *executor*. Blank data are
    left out of a record.
    """
    reaction = reaction or first_reaction_column(table)
    column = table.column(reaction)
    if not isinstance(column, ReactionColumn):
        raise ValueError(f"{reaction!r} is not a reaction column")
    fields = [c for c in (columns or table.column_names) if c != reaction]
    slots = np.arange(len(table)) if oids is None else table.slots_of(oids)
    stamp = dt.datetime.now().strftime("%m/%d/%y %H:%M")
    with atomic_write(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(f"$RDFILE 1\n$DATM    {stamp}\n")
        chunks = [slots[i : i + WRITE_CHUNK] for i in range(0, len(slots), WRITE_CHUNK)]
        cells = ((column.blobs(c), column.displays(c)) for c in chunks)
        done = 0
        for chunk, blocks in zip(
            chunks, ordered_map(rxn_blocks, cells, executor, cancel=cancel), strict=False
        ):
            check(cancel)
            values = {name: table.column(name).displays(chunk) for name in fields}
            for i, block in enumerate(blocks):
                handle.write(f"$RFMT\n{block}\n")
                for name in fields:
                    value = values[name][i]
                    if value:
                        handle.write(f"$DTYPE {_one_line(name)}\n$DATUM {_datum(value)}\n")
            done += len(chunk)
            if progress is not None:
                progress(done, len(slots))


def _one_line(name: str) -> str:
    return " ".join(name.splitlines())


def _datum(value: str) -> str:
    """*value* as a datum, which the next line starting with ``$`` ends: such lines of the
    value itself are indented."""
    if "\n$" not in value and "\r" not in value:
        return value
    lines = value.splitlines()
    return "\n".join([lines[0], *(f" {x}" if x.startswith("$") else x for x in lines[1:])])


def write_rxn(table: Table, path: str | Path, oid: int, reaction: str | None = None) -> None:
    """Write one row's reaction as an RXN file."""
    reaction = reaction or first_reaction_column(table)
    column = table.column(reaction)
    if not isinstance(column, ReactionColumn):
        raise ValueError(f"{reaction!r} is not a reaction column")
    with atomic_write(path, "w", encoding="utf-8", newline="\n") as handle:
        slots = table.slots_of([oid])
        handle.write(rxn_blocks((column.blobs(slots), column.displays(slots)))[0] + "\n")


def first_reaction_column(table: Table) -> str:
    for name in table.column_names:
        if isinstance(table.column(name), ReactionColumn):
            return name
    raise ValueError("the table has no reaction column")
