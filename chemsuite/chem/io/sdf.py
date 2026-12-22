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

"""SD files: parallel, lossless reading and streaming writing.

Reading splits the file into blocks of whole records (no parsing on the main process) and
parses blocks in worker processes. Unlike RDKit's supplier, a record whose molecule does not
parse is **kept**: its data fields load normally and its structure cell holds the original
molfile, flagged invalid, so nothing in the user's file silently disappears.
"""

from __future__ import annotations

import re
from collections.abc import Iterator, Sequence
from concurrent.futures import Executor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor

from chemsuite.chem.conformers import energies
from chemsuite.core.jobs import CancelToken, Progress, check
from chemsuite.core.jobs.parallel import ordered_map
from chemsuite.core.mols import (
    as_read,
    looks_like_molblock,
    mol_to_blob,
    smiles_of,
    with_hydrogens,
    without_hydrogens,
)
from chemsuite.core.table import Table
from chemsuite.core.table.columns import StructureColumn

from .formats import Batch, atomic_write, decode, file_size, open_binary

STRUCTURE = "Structure"
TITLE = "Title"
BLOCK_BYTES = 1 << 20  # ~300 drug-like records per worker task

_RECORD_END = re.compile(r"^\$\$\$\$[^\n]*(?:\n|\Z)", re.MULTILINE)
_FIELD_NAME = re.compile(r"<([^>]*)>")
_EMPTY_MOLBLOCK = "\n  chemsuite\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END"
#: what an export does to hydrogens: writes them as stored, adds every one, or removes them
AS_STORED, ADD_H, REMOVE_H = "stored", "add", "remove"
HYDROGENS = (AS_STORED, ADD_H, REMOVE_H)


# -- reading ------------------------------------------------------------------------------------


@dataclass
class SdfBlock:
    """Parsed records from one block (picklable; built in a worker process)."""

    titles: list[str] = field(default_factory=list)
    blobs: list[bytes] = field(default_factory=list)
    texts: list[str] = field(default_factory=list)
    fields: dict[str, list[str]] = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.titles)


def iter_blocks(stream, block_bytes: int | None = None) -> Iterator[bytes]:
    """Split a binary SDF stream into chunks that each end exactly after a ``$$$$`` line."""
    block_bytes = block_bytes or BLOCK_BYTES
    buffer = b""
    while chunk := stream.read(block_bytes):
        buffer += chunk
        cut = _last_record_end(buffer)
        if cut:
            yield buffer[:cut]
            buffer = buffer[cut:]
    if buffer.strip():
        yield buffer


def _last_record_end(buffer: bytes) -> int:
    marker = buffer.rfind(b"\n$$$$")
    start = marker + 1 if marker >= 0 else (0 if buffer.startswith(b"$$$$") else -1)
    if start < 0:
        return 0
    newline = buffer.find(b"\n", start)
    return newline + 1 if newline >= 0 else 0  # wait until the $$$$ line is complete


def parse_block(data: bytes) -> SdfBlock:
    """Parse every record in *data* (worker-process entry point)."""
    text = decode(data).replace("\r\n", "\n")
    out = SdfBlock()
    with rdBase.BlockLogs():
        for record in _RECORD_END.split(text):
            if record.strip():
                _parse_record(record, out)
    return out


def _parse_record(record: str, out: SdfBlock) -> None:
    end = record.find("\nM  END")
    if end >= 0:
        molblock, rest = record[: end + 7], record[end + 7 :]
    else:
        molblock, rest = record, ""
    index = len(out.titles)
    out.titles.append(molblock.split("\n", 1)[0].strip())
    mol = as_read(Chem.MolFromMolBlock(molblock, removeHs=False)) if end >= 0 else None
    if mol is not None and mol.GetNumAtoms() == 0:
        out.blobs.append(b"")  # an empty connection table is a blank structure cell
        out.texts.append("")
    elif mol is None:
        out.blobs.append(b"")
        out.texts.append(molblock.rstrip("\n"))
    else:
        out.blobs.append(mol_to_blob(mol))
        out.texts.append(smiles_of(without_hydrogens(mol)) or molblock.rstrip("\n"))
    for name, value in _parse_fields(rest):
        column = out.fields.get(name)
        if column is None:
            column = out.fields[name] = [""] * index
        if len(column) == index:
            column.append(value)
        else:  # repeated field name within one record: keep the first
            continue
    for column in out.fields.values():
        if len(column) == index:
            column.append("")


def _parse_fields(text: str) -> Iterator[tuple[str, str]]:
    lines = text.split("\n")
    i = 0
    while i < len(lines):
        line = lines[i]
        i += 1
        if not line.startswith(">"):
            continue
        match = _FIELD_NAME.search(line)
        name = (match.group(1) if match else line[1:]).strip()
        value_lines: list[str] = []
        while i < len(lines) and lines[i].strip() != "":
            value_lines.append(lines[i].rstrip())
            i += 1
        if name:
            yield name, "\n".join(value_lines)


def read_sdf(
    path: str | Path,
    *,
    executor: Executor | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> Iterator[Batch]:
    """Yield table batches from an SD file (optionally gzipped)."""
    total = file_size(path)
    with open_binary(path) as (stream, raw):
        for block in ordered_map(parse_block, iter_blocks(stream), executor, cancel=cancel):
            check(cancel)
            if len(block):
                yield _batch(block)
            if progress is not None:
                progress(raw.tell(), total)


def _batch(block: SdfBlock) -> Batch:
    batch: dict[str, object] = {STRUCTURE: StructureColumn.from_parsed(block.blobs, block.texts)}
    if any(block.titles):
        batch[TITLE] = block.titles
    for name, values in block.fields.items():
        batch[f"{name} (SD)" if name in (STRUCTURE, TITLE) else name] = values
    return batch  # type: ignore[return-value]


# -- writing ------------------------------------------------------------------------------------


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
                    blocks = _conformer_blocks(mol, title)
                else:
                    text = column.display(slot) if mol is None else ""
                    blocks = [_molblock(mol, text, title)]
                for index, block in enumerate(blocks):
                    conformer = index if conformers > 1 else None
                    handle.write(block)
                    handle.write("\n")
                    if conformer is not None:
                        handle.write(f"> <Conformer>\n{index + 1}\n\n")
                    if conformers:
                        handle.write(_energy_fields(mol.GetConformers()[index]))
                    for name in fields:
                        handle.write(f"> <{tags[name]}>\n{field_value(values[name][i])}\n\n")
                    handle.write("$$$$\n")
            if progress is not None:
                progress(min(start + step, len(slots)), len(slots))


def _energy_fields(conformer: Chem.Conformer) -> str:
    """The conformer's stored energies as SD fields ("" when it has none)."""
    row = energies.row_of(conformer, 0)
    if row is None:
        return ""
    fields = [
        ("Energy (kcal/mol)", f"{row.energy:.4f}"),
        ("Relative Energy (kcal/mol)", f"{row.delta:.4f}"),
        ("Population (%)", f"{100 * row.population:.2f}"),
    ]
    if conformer.HasProp(energies.FORCE_FIELD):
        fields.append(("Force Field", conformer.GetProp(energies.FORCE_FIELD)))
    return "".join(f"> <{name}>\n{value}\n\n" for name, value in fields)


_NAME_UNSAFE = str.maketrans({"<": "(", ">": ")", "\n": " ", "\r": " "})


def field_name(name: str) -> str:
    """*name* as an SD field name: the format has no way to write ``<``, ``>`` or a line
    break inside one."""
    return name.translate(_NAME_UNSAFE)


def field_value(text: str) -> str:
    """*text* as an SD field's value, which a blank line ends and a ``$$$$`` line would end
    the record with: blank lines are left out and a line starting ``$$$$`` is indented, so
    every other line reads back as written."""
    if "\n" not in text and "\r" not in text and not text.startswith("$$$$"):
        return text
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    lines = [line for line in lines if line.strip()]
    return "\n".join(f" {line}" if line.startswith("$$$$") else line for line in lines)


def _with(mol: Chem.Mol, hydrogens: str) -> Chem.Mol:
    """*mol* with its hydrogens as the export asks."""
    if hydrogens == ADD_H:
        return with_hydrogens(mol)
    if hydrogens == REMOVE_H:
        return without_hydrogens(mol)
    return mol


def _molblock(mol: Chem.Mol | None, text: str, title: str, conformer: int | None = None) -> str:
    """One molfile of *mol*, or of the cell's *text* when it holds no valid molecule;
    *conformer* picks a conformer by position (default: the first)."""
    if mol is not None:
        with rdBase.BlockLogs():
            if not mol.GetNumConformers():
                mol = Chem.Mol(mol)
                rdDepictor.Compute2DCoords(mol)
            conf_id = mol.GetConformers()[conformer].GetId() if conformer is not None else -1
            block = _writes(mol, conf_id)
    else:
        block = text if looks_like_molblock(text) else _EMPTY_MOLBLOCK
    return _titled(block, title)


def _writes(mol: Chem.Mol, conf_id: int = -1) -> str:
    """RDKit's molfile for one conformer (not kekulized where it cannot be)."""
    with rdBase.BlockLogs():
        try:
            return Chem.MolToMolBlock(mol, confId=conf_id)
        except (RuntimeError, ValueError):
            return Chem.MolToMolBlock(mol, kekulize=False, confId=conf_id)


def _titled(block: str, title: str) -> str:
    """*block* with *title* as its first line."""
    _, _, rest = block.partition("\n")
    return f"{title.splitlines()[0] if title else ''}\n{rest}".rstrip("\n")


def _conformer_blocks(mol: Chem.Mol, title: str) -> list[str]:
    """A molfile per conformer of *mol*, in order, the same text
    RDKit writes for each. RDKit copies the whole ensemble for every molfile, which made
    hundreds of conformers slow, so a V2000 molfile is written once and each conformer's
    coordinates put in its atom lines. Wedge flags follow each conformer's geometry, so a
    molecule with any is written one conformer at a time from a one-conformer copy."""
    first = _molblock(mol, "", title, 0)
    lines = first.split("\n")
    atoms = mol.GetNumAtoms()
    bonds = lines[4 + atoms : 4 + atoms + mol.GetNumBonds()] if len(lines) > 3 else []
    wedged = any(line[9:12].strip() not in ("", "0") for line in bonds)
    rest = list(mol.GetConformers())[1:]
    if len(lines) < 4 + atoms or "V2000" not in lines[3] or wedged:
        one = Chem.Mol(mol)
        out = [first]
        for conformer in rest:
            one.RemoveAllConformers()
            one.AddConformer(Chem.Conformer(conformer), assignId=True)
            out.append(_titled(_writes(one), title))
        return out
    out = [first]
    for conformer in rest:
        xyz = conformer.GetPositions()
        block = lines[:]
        for k in range(atoms):
            x, y, z = xyz[k]
            block[4 + k] = f"{x:10.4f}{y:10.4f}{z:10.4f}{lines[4 + k][30:]}"
        out.append("\n".join(block))
    return out


def first_structure_column(table: Table) -> str:
    for name in table.column_names:
        if isinstance(table.column(name), StructureColumn):
            return name
    raise ValueError("the table has no structure column")
