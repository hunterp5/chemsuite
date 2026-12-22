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

"""Molecule files RDKit reads whole: ChemDraw (CDXML, CDX), Marvin (MRV), Maestro (MAE,
MAEGZ), XYZ and InChI.

Like the SD reader, a record RDKit cannot parse is **kept** with its text, flagged invalid, so
nothing in the user's file silently disappears. Maestro properties become columns.

Writing covers the formats RDKit writes: Maestro (with the other columns as properties), XYZ
(3D coordinates only), InChI lists, and one molecule as CDXML or MRV (RDKit merges several
molecules written to one CDXML or MRV file into a single structure).
"""

from __future__ import annotations

import io
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import rdDetermineBonds

from chemsuite.core.jobs import CancelToken, check
from chemsuite.core.mols import as_read, mol_to_blob, smiles_of, without_hydrogens

from .formats import (
    CDX,
    CDXML,
    INCHI,
    MAE,
    MRV,
    XYZ,
    Batch,
    ParsedCells,
    Structures,
    decode,
    open_binary,
    split_suffix,
)
from .sdf import STRUCTURE, TITLE

BATCH_ROWS = 2_000


@dataclass
class _Records:
    titles: list[str] = field(default_factory=list)
    blobs: list[bytes] = field(default_factory=list)
    texts: list[str] = field(default_factory=list)
    fields: dict[str, list[object]] = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.titles)

    def add(
        self, mol: Chem.Mol | None, text: str, title: str = "", props: dict | None = None
    ) -> None:
        index = len(self.titles)
        self.titles.append(title)
        if mol is None or mol.GetNumAtoms() == 0:
            self.blobs.append(b"")
            self.texts.append(text if mol is None else "")
        else:
            self.blobs.append(mol_to_blob(mol))
            self.texts.append(smiles_of(without_hydrogens(mol)) or text or "?")
        for name, value in (props or {}).items():
            column = self.fields.setdefault(name, [None] * index)
            column.append(value)
        for column in self.fields.values():
            if len(column) == index:
                column.append(None)

    def batch(self) -> Batch:
        out: dict[str, Sequence[object] | ParsedCells] = {
            STRUCTURE: Structures(self.texts, self.blobs)
        }
        if any(self.titles):
            out[TITLE] = self.titles
        out.update({name: values for name, values in self.fields.items() if name not in out})
        return out


def read_molecules(path: str | Path, *, cancel: CancelToken | None = None) -> Iterator[Batch]:
    """Yield table batches from a CDXML, CDX, MRV, MAE, XYZ or InChI file."""
    fmt, _ = split_suffix(path)
    records = _Records()
    with rdBase.BlockLogs():
        for mol, text, title, props in _guarded(_RECORDS[fmt](path)):
            check(cancel)
            records.add(mol, text, title, props)
            if len(records) >= BATCH_ROWS:
                yield records.batch()
                records = _Records()
    if len(records):
        yield records.batch()


Record = tuple[Chem.Mol | None, str, str, dict]


def _guarded(records: Iterator[Record]) -> Iterator[Record]:
    """*records*, until RDKit gives up on the file: the molecules read so far are kept and
    the rest of the file becomes one invalid row that says why."""
    while True:
        try:
            record = next(records)
        except StopIteration:
            return
        except (RuntimeError, ValueError) as err:
            reason = str(err).strip().splitlines()
            yield None, f"unreadable: {reason[0] if reason else type(err).__name__}", "", {}
            return
        yield record


def _read_text(path: str | Path) -> str:
    with open_binary(path) as (stream, _raw):
        return decode(stream.read()).replace("\r\n", "\n")


def _title(mol: Chem.Mol) -> str:
    return mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""


def _chemdraw(path: str | Path) -> Iterator[Record]:
    params = Chem.CDXMLParserParams()
    if split_suffix(path)[0] == CDX:
        params.format = Chem.CDXMLFormat.CDX
        mols = Chem.MolsFromCDXMLFile(str(path), params)  # binary: read from the path
    else:
        mols = Chem.MolsFromCDXML(_read_text(path), params)
    found = False
    for mol in mols:
        found = True
        yield mol, "", _title(mol), {}
    if not found:
        yield None, Path(path).name, "", {}


def _marvin(path: str | Path) -> Iterator[Record]:
    text = _read_text(path)
    mol = Chem.MolFromMrvBlock(text)
    yield mol, Path(path).name, _title(mol) if mol is not None else "", {}


def _maestro(path: str | Path) -> Iterator[Record]:
    with open_binary(path) as (stream, _raw):
        data = stream.read()
    supplier = Chem.MaeMolSupplier(io.BytesIO(data), removeHs=False)
    for read in supplier:
        mol = as_read(read)
        if mol is None:
            yield None, "unreadable Maestro record", "", {}
            continue
        yield mol, "", _title(mol), mol.GetPropsAsDict(includePrivate=False, includeComputed=False)


def split_xyz(text: str) -> Iterator[tuple[str, str]]:
    """``(title, block)`` for each frame of an XYZ file (atom count, comment, atom lines)."""
    lines = text.split("\n")
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        try:
            count = int(lines[i].split()[0])
        except ValueError:
            yield "", "\n".join(lines[i:]).strip()  # not a frame: keep the rest as one record
            return
        frame = lines[i : i + count + 2]
        yield (frame[1].strip() if len(frame) > 1 else ""), "\n".join(frame)
        i += count + 2


def _xyz(path: str | Path) -> Iterator[Record]:
    for title, block in split_xyz(_read_text(path)):
        mol = Chem.MolFromXYZBlock(block)
        if mol is not None:
            try:
                rdDetermineBonds.DetermineBonds(mol, charge=0)
            except (RuntimeError, ValueError):
                mol = None  # no sensible bond orders for a neutral molecule
        yield mol, block, title, {}


def _inchi(path: str | Path) -> Iterator[Record]:
    """One InChI per line, with a name before or after it; a line without one is kept."""
    for line in _read_text(path).split("\n"):
        line = line.strip()
        if not line or line.startswith(("#", "AuxInfo=")):
            continue
        tokens = line.split()
        inchi = next((t for t in tokens if t.startswith("InChI=")), None)
        if inchi is None:
            yield None, line, "", {}
            continue
        name = " ".join(t for t in tokens if t is not inchi)
        yield Chem.MolFromInchi(inchi), inchi, name, {}


_RECORDS = {CDXML: _chemdraw, CDX: _chemdraw, MRV: _marvin, MAE: _maestro, XYZ: _xyz, INCHI: _inchi}
FORMATS = frozenset(_RECORDS)


# -- writing ------------------------------------------------------------------------------------
