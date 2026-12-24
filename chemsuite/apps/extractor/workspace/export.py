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


"""The compounds of a document for other programs: a row each, with its number, what the tables say
of it, where it is and how far it was reviewed; written as SD, CSV and Excel files.

A row is a whole compound. Scaffolds, R-groups and other drawings with an open end are what
compounds are made of, and no rows of their own.
"""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass, replace
from pathlib import Path

from rdkit import Chem, rdBase

from chemsuite.apps.extractor.compounds.links import Links, same
from chemsuite.apps.extractor.pages.source import PDF
from chemsuite.apps.extractor.tables.table import Table
from chemsuite.chem.io.formats import atomic_write, unique_headers
from chemsuite.chem.io.sdf import field_name, field_value, molblock
from chemsuite.chem.io.xlsx import text_cell
from chemsuite.chem.sketch import convert
from chemsuite.chem.sketch.model import Sketch
from chemsuite.core.jobs import CancelToken, check

from .assembly import SURE, Assembly, low_confidence
from .review import UNTOUCHED, Contents, Flag, State, drawing_of, flags_of, key_of

SDF, CSV, XLSX = ".sdf", ".csv", ".xlsx"
_NUMBERED = re.compile(r"table\s+([A-Z]?[\dIVX]+(?:[.\-]\d+)*)", re.IGNORECASE)
_NUMBER = re.compile(r"[-\u2212]?\d{1,15}(?:\.(\d{1,10}))?$")
#: whether it is one of a patent's tables, which are counted apart from its drawings; and its place
Where = tuple[bool, int]
#: what a column is known by: its head, its table, and which it is of those there with that head
Head = tuple[str, str, int]


@dataclass(frozen=True)
class Compound:
    label: str
    smiles: str
    places: tuple[Where, ...]
    state: State
    #: put together from a scaffold and a table's groups, not drawn whole
    joined: bool
    notes: tuple[str, ...]
    #: as it is drawn; None when it was joined
    drawing: Sketch | None = None


@dataclass(frozen=True)
class Sheet:
    """The rows as text, the structures aside."""

    compounds: tuple[Compound, ...]
    columns: tuple[str, ...]
    rows: tuple[tuple[str, ...], ...]
    #: the columns that hold what the tables say
    data: frozenset[int]


class Exporter:
    """What a document has to export, as it is reviewed. It keeps the SMILES it worked out."""

    def __init__(self, contents: Contents) -> None:
        self.findings = contents.findings
        self._links = Links(contents.findings)
        self._assembly = Assembly(contents, self._links)
        self._smiles: dict[int, tuple[Sketch | None, str]] = {}

    def compounds(self, contents: Contents, accepted: bool = True) -> list[Compound]:
        """Those that are accepted, or else all that are not rejected. One that is found several
        times under the same number is one. *contents* are the same findings, reviewed further."""
        wanted = {State.ACCEPTED} if accepted else {State.ACCEPTED, State.UNREVIEWED}
        found = [*self._drawn(contents, wanted), *self._joined(contents, wanted)]
        return _named_alike(_once(sorted(found, key=lambda one: one.places)))

    def sheet(self, contents: Contents, accepted: bool = True) -> Sheet:
        compounds = self.compounds(contents, accepted)
        article = contents.source is None or contents.source.kind == PDF
        heads = _heads(contents.findings.tables, article)
        values, notes = [], []
        for one in compounds:
            held: dict[Head, list[str]] = defaultdict(list)
            doubted = []
            for value in self._links.values(one.label):
                place, number, _, column = value.key
                head = heads[place, number, column]
                text = contents.texts.get(value.key, value.text)
                if text and text not in held[head]:
                    held[head].append(text)
                if value.sure < SURE and value.key not in contents.texts:
                    doubted.append(value.head or "a value")
            values.append({head: "; ".join(texts) for head, texts in held.items()})
            said = [note for note in one.notes if note not in map(low_confidence, doubted)]
            if doubted:
                said.append(f"Read with low confidence: {', '.join(dict.fromkeys(doubted))}")
            notes.append("; ".join(said))
        used = [head for head in dict.fromkeys(heads.values()) if any(map(_has(head), values))]
        name = "" if contents.source is None else contents.source.name
        rows = [
            (one.label, *(row.get(head, "") for head in used), name,
             ", ".join(_place(where, article) for where in one.places),
             "Joined" if one.joined else "Drawn", one.state.value.capitalize(), note)
            for one, row, note in zip(compounds, values, notes, strict=True)
        ]  # fmt: skip
        columns = ["Compound", *_titles(used), "Document", "Page" if article else "Place",
                   "Origin", "Review", "Notes"]  # fmt: skip
        return Sheet(tuple(compounds), tuple(unique_headers(columns)), tuple(rows),
                     frozenset(range(1, 1 + len(used))))  # fmt: skip

    def _drawn(self, contents: Contents, wanted: set[State]) -> Iterable[Compound]:
        for at, one in enumerate(contents.findings.structures):
            review = contents.reviews.get(key_of(one), UNTOUCHED)
            if review.state not in wanted or (self._links.part(at) and review.label is None):
                continue
            if at not in self._smiles or self._smiles[at][0] is not review.drawing:
                self._smiles[at] = review.drawing, _whole(drawing_of(one, review))
            if smiles := self._smiles[at][1]:
                flags = () if review.state is State.ACCEPTED else flags_of(one, review)
                notes = tuple(flag.value for flag in flags if flag is not Flag.ATTACHMENT)
                label = self._links.name(at) if review.label is None else review.label
                yield Compound(label, smiles, ((False, one.place),), review.state, False, notes,
                               drawing_of(one, review))  # fmt: skip

    def _joined(self, contents: Contents, wanted: set[State]) -> Iterable[Compound]:
        filed = contents.source is not None and contents.source.kind != PDF
        for one in self._assembly.compounds(contents):
            joined = one.joined
            if joined.smiles and one.state in wanted:
                where = filed, joined.key.place
                yield Compound(joined.label, joined.smiles, (where,), one.state, True, one.notes)


def _has(head: Head):
    return lambda row: bool(row.get(head))


def _whole(drawing: Sketch) -> str:
    """Its SMILES, or "" when it is no molecule or has an open end."""
    if drawing.is_empty():
        return ""
    try:
        mol = convert.to_mol(drawing)
    except convert.SketchError:
        return ""
    if any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        return ""
    return Chem.MolToSmiles(mol)


def _once(found: list[Compound]) -> list[Compound]:
    kept: dict[tuple[str, str], Compound] = {}
    for one in found:
        key = same(one.label), one.smiles
        first = kept.setdefault(key, one)
        if first is not one:
            # the one that was accepted, and then the one that was drawn
            best = min(first, one, key=lambda c: (c.state is not State.ACCEPTED, c.joined))
            kept[key] = replace(best, places=tuple(sorted({*first.places, *one.places})))
    return list(kept.values())


def _named_alike(found: list[Compound]) -> list[Compound]:
    """The same, with a note on each number that more than one structure has."""
    count: dict[str, int] = defaultdict(int)
    for one in found:
        count[same(one.label)] += 1
    return [replace(one, notes=(*one.notes, "Another structure has this number"))
            if one.label and count[same(one.label)] > 1 else one for one in found]  # fmt: skip


def _place(where: Where, article: bool) -> str:
    is_table, place = where
    return str(place + 1) if article else f"{'Table' if is_table else 'Drawing'} {place + 1}"


def _heads(tables: Iterable[Table], article: bool) -> dict[tuple[int, int, int], Head]:
    """What each column is known by, by its table's place and number there, as a cell's key has
    them. The parts of a table that goes on share theirs."""
    found: dict[tuple[int, int, int], Head] = {}
    count: dict[int, int] = defaultdict(int)
    for table in tables:
        number = count[table.place]
        count[table.place] += 1
        match = _NUMBERED.match(table.title)
        if match:
            name = f"Table {match[1]}"
        elif article:
            name = f"table {number + 1} on page {table.place + 1}"
        else:  # by its place, which need not be the number of any titled one
            name = f"untitled table, place {table.place + 1}"
        for column, head in enumerate(table.columns):
            nth = table.columns[:column].count(head)
            found[table.place, number, column] = head, name, nth
    return found


def _titles(heads: list[Head]) -> list[str]:
    """Each column's title: its head, and its table where another one has the same head. What two
    tables say under one head need not be the same measurement."""
    where: dict[str, set[str]] = defaultdict(set)
    for head, table, _ in heads:
        where[head].add(table)
    return [f"{head} ({table})".strip() if len(where[head]) > 1 or not head else head
            for head, table, _ in heads]  # fmt: skip


# -- the files ---------------------------------------------------------------------------------


def write(
    path: Path, sheet: Sheet, cancel: CancelToken | None = None, *, title: bool = True
) -> None:
    """In the format its suffix names. *title*: an SD file's records begin with the number."""
    kind = path.suffix.lower()
    if kind == SDF:
        _write_sdf(path, sheet, cancel, title)
    elif kind == CSV:
        with atomic_write(path, "w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["SMILES", *sheet.columns])
            for one, row in zip(sheet.compounds, sheet.rows, strict=True):
                writer.writerow([one.smiles, *row])
    elif kind == XLSX:
        _write_xlsx(path, sheet)
    else:
        raise ValueError(f"no format is named {path.suffix!r}")


def _write_sdf(path: Path, sheet: Sheet, cancel: CancelToken | None, title: bool) -> None:
    tags = [field_name(name) for name in sheet.columns]
    with atomic_write(path, "w", encoding="utf-8", newline="\n") as handle:
        for one, row in zip(sheet.compounds, sheet.rows, strict=True):
            check(cancel)
            handle.write(_molfile(one, one.label if title else "") + "\n")
            for tag, text in zip(tags, row, strict=True):
                handle.write(f"> <{tag}>\n{field_value(text)}\n\n")
            handle.write("$$$$\n")


def _molfile(one: Compound, title: str) -> str:
    """As it is drawn; one that was joined is laid out."""
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(one.smiles) if one.drawing is None else convert.to_mol(one.drawing)
    return molblock(mol, "", title)


def _write_xlsx(path: Path, sheet: Sheet) -> None:
    """A value that is only a number is written as one, with its decimals as printed."""
    import openpyxl
    from openpyxl.cell import WriteOnlyCell

    workbook = openpyxl.Workbook(write_only=True)
    page = workbook.create_sheet("Compounds")
    page.append([text_cell(page, name) for name in ("SMILES", *sheet.columns)])

    def cell(column: int, text: str) -> object:
        number = _NUMBER.match(text) if column in sheet.data else None
        if number is None:
            return text_cell(page, text)
        made = WriteOnlyCell(page, value=float(text.replace("\u2212", "-")))
        made.number_format = f"0.{'0' * len(number[1])}" if number[1] else "0"
        return made

    for one, row in zip(sheet.compounds, sheet.rows, strict=True):
        page.append([text_cell(page, one.smiles), *(cell(i, text) for i, text in enumerate(row))])
    with atomic_write(path, "wb") as handle:
        workbook.save(handle)
