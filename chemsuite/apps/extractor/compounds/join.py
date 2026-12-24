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


"""The compounds a table describes by their parts: a scaffold over it, and what each row has for its
R, X and fragment columns, put together into whole molecules.

What is not clear is not joined, and says why. A scaffold belongs to a row when its open positions
are the very ones the row fills in; a table can have several.
"""

from __future__ import annotations

import re
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field, replace
from itertools import count
from typing import NamedTuple

from rdkit import Chem, rdBase

from chemsuite.apps.extractor.tables.table import Cell, Table
from chemsuite.chem.sketch import convert
from chemsuite.chem.sketch.model import ATOM_LIST, RGROUP, Sketch

from . import substituents
from .links import CellKey, Links

_NAME = r"(?:R|X|Y|Z|W|V|Q|L|A|B|HetAr|Het|Ar)(?:\d{1,2}[a-z]?|[a-d]|['′]{1,2})?"
_HEAD = re.compile(rf"-?({_NAME})(?:\s*(?:groups?|substituents?))?$|.*\(({_NAME})\)$")
#: how often a part of the scaffold is repeated, which is not drawn as an atom
_NUMBERED = re.compile(r"R\d{1,2}")
_REPEATS = re.compile(r"[mnpq]\d?$")
#: names of positions that are also elements no compound of a table has
_ELEMENTS = frozenset({"V", "W", "Y", "U"})


class RowKey(NamedTuple):
    """A row of a table: the table's place, its number among those there, and the row."""

    place: int
    table: int
    row: int


@dataclass(frozen=True)
class Drawing:
    """A structure as it stands now."""

    sketch: Sketch
    #: what is printed for its atoms, where the sketch cannot say it: X, HetAr
    names: Mapping[int, str] = field(default_factory=dict)


@dataclass(frozen=True)
class Part:
    """What a row has at one position of the scaffold."""

    head: str
    text: str
    key: CellKey
    cell: Cell
    #: the structure drawn there, or None
    drawn: int | None = None


@dataclass(frozen=True)
class Joined:
    key: RowKey
    label: str
    title: str
    #: the structure it is built on; None when that is not clear
    scaffold: int | None
    parts: tuple[Part, ...]
    #: the whole compound; "" when it was not put together
    smiles: str = ""
    #: why it was not
    problem: str = ""
    #: which isomer the table says it is, which is not worked into the structure
    isomer: str = ""
    #: the position the scaffold was read with and the column it was taken for: R7, R1
    taken: tuple[str, str] | None = None
    #: it comes from a figure's scaffold and fragments, not from a table of the document
    figure: bool = False

    @property
    def structures(self) -> tuple[int, ...]:
        """The drawings it is made of."""
        drawn = tuple(part.drawn for part in self.parts if part.drawn is not None)
        return drawn if self.scaffold is None else (self.scaffold, *drawn)


class NotJoined(ValueError):
    """Why a compound cannot be put together."""


#: gives a structure's drawing, or None for one that was rejected
Drawings = Callable[[int], Drawing | None]


@dataclass(frozen=True)
class _End:
    atom: int  # its index in the molecule
    name: str  # "" when nothing says
    bonds: int  # the orders of its bonds summed
    neighbors: int


class _Open:
    """A drawing with open positions, as a molecule whose stereochemistry is worked out."""

    def __init__(self, drawing: Drawing) -> None:
        sketch = drawing.sketch.copy()
        order = convert.atom_order(sketch)
        names: dict[int, str] = {}
        number = count(1)
        for at, atom_id in enumerate(order):
            atom = sketch.atoms[atom_id]
            said = drawing.names.get(atom_id, "")
            if (atom.is_query and atom.symbol != ATOM_LIST) or (
                said in _ELEMENTS and atom.symbol == said
            ):
                names[at] = said or atom.label.replace("*", "")
                # each its own number, or RDKit finds two of them alike and drops a stereocenter
                sketch.atoms[atom_id] = type(atom)(
                    atom.x, atom.y, RGROUP, rgroup=min(next(number), 99)
                )
        try:
            self.mol = convert.to_rdkit(sketch)
        except convert.SketchError:
            raise NotJoined("it is not a molecule") from None
        with rdBase.BlockLogs():
            Chem.Kekulize(self.mol, clearAromaticFlags=True)
        self.whole = len(Chem.GetMolFrags(self.mol)) == 1
        self.ends = [_End(at, name, *_bonds(self.mol.GetAtomWithIdx(at)))
                     for at, name in names.items()]  # fmt: skip


def _bonds(atom: Chem.Atom) -> tuple[int, int]:
    return int(sum(b.GetBondTypeAsDouble() for b in atom.GetBonds())), atom.GetDegree()


def named(head: str) -> str:
    """The position a column's head names: R1 for "R¹", HetAr for "Structure (HetAr)", or ""."""
    match = _HEAD.match(substituents.plain(head))
    return (match[1] or match[2]) if match else ""


class Joiner:
    """Puts together the compounds of a document's tables. It keeps what it made, and makes anew
    only what is made of something else since."""

    def __init__(self, links: Links) -> None:
        self._links = links
        self._tables: list[tuple[int, Table, bool]] = []
        self._made: dict[RowKey, tuple[object, Joined]] = {}
        seen: dict[int, int] = {}
        for at, table in enumerate(links.tables):
            number = seen[table.place] = seen.get(table.place, -1) + 1
            last = self._tables[-1][1] if self._tables else table
            if not table.over and _is_rest(table, last):
                table = replace(table, over=last.over)
            # the figures read as tables come after the document's own
            self._tables.append((number, table, at >= links.own))

    def joined(self, drawings: Drawings, texts: Mapping[CellKey, str]) -> list[Joined]:
        """Every row that is given by its parts, in the document's order. *texts* are the cells
        that were corrected."""
        held: dict[int, tuple[_Open | None, str]] = {}

        def opened(at: int) -> _Open:
            if at not in held:
                drawing = drawings(at)
                try:
                    held[at] = (
                        (None, "it was rejected") if drawing is None else (_Open(drawing), "")
                    )
                except NotJoined as error:
                    held[at] = None, str(error)
            made, problem = held[at]
            if made is None:
                raise NotJoined(problem)
            return made

        found = []
        for number, table, figure in self._tables:
            found += self._of(number, table, drawings, opened, texts, figure)
        return found

    def _of(
        self, number: int, table: Table, drawings: Drawings, opened: Callable[[int], _Open],
        texts: Mapping[CellKey, str], figure: bool = False,
    ) -> list[Joined]:  # fmt: skip
        over = self._links.found(table.over)
        columns = [i for i, head in enumerate(table.columns) if named(head) or any(
            self._links.part(s) for row in table.rows
            for s in self._links.found(row.cells[i].drawn))]  # fmt: skip
        drawn = any(row.cells[i].drawn for row in table.rows for i in columns)
        if not columns or not (over or drawn):
            return []
        scaffolds = [at for at in over if _has_ends(drawings(at))]
        if not scaffolds and not drawn:
            return []
        taken = _misread(scaffolds, table.columns, drawings)
        made = []
        for at, row in enumerate(table.rows):
            key = RowKey(table.place, number, at)
            parts = tuple(_part(table, key, i, row.cells[i], self._links, texts) for i in columns)
            inside = [s for cell in row.cells for s in self._links.found(cell.drawn)]
            if any(self._links.name(s) == row.label for s in inside):
                continue  # the row has the whole compound drawn
            used = (*over, *(p.drawn for p in parts if p.drawn is not None))
            state = [drawings(s) for s in used], [(p.text, p.drawn) for p in parts]
            if key in self._made and self._made[key][0] == state:
                made.append(self._made[key][1])
                continue
            isomer = next((cell.text for cell in row.cells
                           if substituents.is_stereo(cell.text)), "")  # fmt: skip
            repeats = [head for head in table.columns if _REPEATS.match(head)]
            begun = Joined(key, row.label, table.title, None, parts, isomer=isomer,
                           taken=taken, figure=figure)  # fmt: skip
            one = _join(begun, scaffolds, repeats, opened)
            self._made[key] = state, one
            made.append(one)
        return made


def _misread(
    scaffolds: list[int], columns: tuple[str, ...], drawings: Drawings
) -> tuple[str, str] | None:
    """The one numbered R of a table's only scaffold that has no column, and the one column that has
    no position: the same R, with its number misread."""
    if len(scaffolds) != 1 or (drawing := drawings(scaffolds[0])) is None:
        return None
    try:
        there = {end.name for end in _Open(drawing).ends}
    except NotJoined:
        return None
    heads = {name for head in columns if (name := named(head))}
    lone, free = there - heads, heads - there
    if len(lone) == len(free) == 1:
        (name,), (head,) = lone, free
        if _NUMBERED.fullmatch(name) and _NUMBERED.fullmatch(head):
            return name, head
    return None


def _is_rest(table: Table, last: Table) -> bool:
    """Whether *table* is more of *last*, printed beside it under the same scaffold."""
    here = table.place, table.title, table.columns
    return bool(table.title) and here == (last.place, last.title, last.columns)


def _has_ends(drawing: Drawing | None) -> bool:
    if drawing is None:
        return False
    return any(a.is_query for a in drawing.sketch.atoms.values()) or any(
        name in _ELEMENTS for name in drawing.names.values()
    )


def _part(
    table: Table, key: RowKey, column: int, cell: Cell, links: Links, texts: Mapping[CellKey, str]
) -> Part:
    at = (*key, column)
    there = links.found(cell.drawn)
    return Part(table.columns[column], texts.get(at, cell.text), at, cell,
                there[0] if len(there) == 1 else None)  # fmt: skip


def _join(
    one: Joined, scaffolds: list[int], repeats: list[str], opened: Callable[[int], _Open]
) -> Joined:
    fits: list[tuple[int, _Open, list[tuple[Part, str]]]] = []
    problems = []
    for at in scaffolds:
        try:
            scaffold = opened(at)
            if not scaffold.whole:
                raise NotJoined("it is several molecules")
        except NotJoined as error:
            problems.append(f"Scaffold: {error}")
            continue
        try:
            fits.append((at, scaffold, _matched(scaffold.ends, one.parts, one.taken)))
        except NotJoined as error:
            problems.append(str(error))
    if not scaffolds:
        return replace(one, problem="No scaffold over the table")
    if len(fits) > 1:
        return replace(one, problem="More than one scaffold fits")
    if not fits:
        few = len(scaffolds) == 1
        return replace(one, problem=problems[0] if few else "No scaffold has just these positions",
                       scaffold=scaffolds[0] if few else None)  # fmt: skip
    at, scaffold, matched = fits[0]
    one = replace(one, scaffold=at, parts=tuple(part for part, _ in matched))
    if repeats:
        return replace(one, problem=f"{repeats[0]} repeats a part of the scaffold")
    try:
        return replace(one, smiles=_put_together(scaffold, matched, opened))
    except NotJoined as error:
        return replace(one, problem=str(error))


def _matched(
    ends: list[_End], parts: tuple[Part, ...], taken: tuple[str, str] | None = None
) -> list[tuple[Part, str]]:
    """Each part that the row has with the name of its position on the scaffold."""
    left = {end.name for end in ends}
    filled = [p for p in parts if p.drawn is not None or p.cell.drawn
              or not substituents.is_nothing(p.text)]  # fmt: skip
    pairs, over = [], []
    for part in filled:
        name = named(part.head)
        if taken and name == taken[1]:
            name = taken[0]
        if name and name in left:
            left.discard(name)
            pairs.append((part, name))
        else:
            over.append(part)
    if len(over) == len(left) == 1:
        (part,), (name,) = over, left
        head = named(part.head)
        if not name or not head or {name, head} == {"R", "R1"}:
            return [*pairs, (part, name)]
    if over:
        raise NotJoined(f"The scaffold has no {named(over[0].head) or over[0].head or 'position'}")
    if left:
        raise NotJoined(f"Nothing is given for {min(left) or 'an open end'}")
    return pairs


def _put_together(
    scaffold: _Open, matched: list[tuple[Part, str]], opened: Callable[[int], _Open]
) -> str:
    base = Chem.RWMol(scaffold.mol)
    pieces: list[Chem.Mol] = []
    number = count(1)
    rings: dict[str, list[tuple[Part, _End]]] = {}
    for part, name in matched:
        for end in (e for e in scaffold.ends if e.name == name):
            single = end.neighbors == end.bonds == 1
            if part.drawn is None and part.cell.drawn:
                raise NotJoined(f"{_called(part)} has several drawings")
            if part.drawn is not None:
                if not single:
                    raise NotJoined(f"{_called(part)} is drawn, but has more than one bond")
                pieces.append(_fragment(part, opened, _mark(base, end, next(number))))
            elif substituents.is_ring(part.text) and single:
                rings.setdefault(substituents.plain(part.text), []).append((part, end))
            elif single:
                smiles = substituents.group(part.text)
                if not smiles:
                    raise NotJoined(f"{_called(part)}: “{part.text}” is not understood")
                inner = "[H]" if smiles == "H" else smiles
                pieces.append(_read(f"[*:{_mark(base, end, next(number))}]{inner}"))
            else:
                _fill(base, part, end)
    turned = _closed(base, rings, number)
    results = {_zipped(base, [*pieces, *more]) for more in turned}
    if len(results) > 1:
        raise NotJoined("It is not said which way round the ring goes")
    return results.pop()


def _called(part: Part) -> str:
    return named(part.head) or part.head or "A part"


def _mark(base: Chem.RWMol, end: _End, number: int) -> int:
    """Number an open end, so that the piece with the same number is joined there."""
    atom = base.GetAtomWithIdx(end.atom)
    atom.SetIsotope(0)
    atom.SetAtomMapNum(number)
    return number


def _read(smiles: str) -> Chem.Mol:
    made = Chem.MolFromSmiles(smiles, _KEEP_HS)
    Chem.Kekulize(made, clearAromaticFlags=True)
    return made


_KEEP_HS = Chem.SmilesParserParams()
_KEEP_HS.removeHs = False


def _fragment(part: Part, opened: Callable[[int], _Open], number: int) -> Chem.Mol:
    try:
        piece = opened(part.drawn)
    except NotJoined as error:
        raise NotJoined(f"{_called(part)}: {error}") from None
    if len(piece.ends) != 1 or piece.ends[0].neighbors != 1 or not piece.whole:
        ends = len(piece.ends)
        why = "has no open end" if not ends else "is not one piece with one open end"
        raise NotJoined(f"{_called(part)} {why}")
    made = Chem.RWMol(piece.mol)
    _mark(made, piece.ends[0], number)
    return made.GetMol()


def _fill(base: Chem.RWMol, part: Part, end: _End) -> None:
    """Put what the table has for an X in its place in a ring or chain."""
    found = substituents.between(part.text)
    if found is None:
        raise NotJoined(f"{_called(part)}: “{part.text}” is not understood")
    smiles, bonds = found
    if bonds != end.bonds:
        raise NotJoined(f"{_called(part)}: “{part.text}” does not fit its bonds")
    # the first atom takes the X's place, so the bonds beside it, and their stereochemistry, stay
    piece = _read(smiles)
    first = piece.GetAtomWithIdx(0)
    atom = base.GetAtomWithIdx(end.atom)
    for name in ("_MolFileRLabel", "dummyLabel", "molFileAlias"):
        atom.ClearProp(name)
    atom.SetIsotope(0)
    atom.SetAtomicNum(first.GetAtomicNum())
    atom.SetNoImplicit(False)
    new = {0: end.atom}
    for other in list(piece.GetAtoms())[1:]:
        new[other.GetIdx()] = base.AddAtom(other)
    for bond in piece.GetBonds():
        base.AddBond(new[bond.GetBeginAtomIdx()], new[bond.GetEndAtomIdx()], bond.GetBondType())


def _closed(
    base: Chem.RWMol, rings: Mapping[str, list[tuple[Part, _End]]], number: count
) -> list[list[Chem.Mol]]:
    """The chains between two positions, both ways round."""
    ways: list[list[Chem.Mol]] = [[]]
    for text, held in rings.items():
        links = substituents.chain(text)
        if not links:
            raise NotJoined(f"{_called(held[0][0])}: “{held[0][0].text}” is not understood")
        if len(held) != 2:
            raise NotJoined(f"“{held[0][0].text}” needs two positions")
        first, second = (_mark(base, end, next(number)) for _, end in held)
        chain = "".join(links)
        pair = [_read(f"[*:{a}]{chain}[*:{b}]") for a, b in ((first, second), (second, first))]
        ways = [[*way, one] for way in ways for one in pair]
    return ways


def _zipped(base: Chem.RWMol, pieces: list[Chem.Mol]) -> str:
    whole = base.GetMol()
    for piece in pieces:
        whole = Chem.CombineMols(whole, piece)
    with rdBase.BlockLogs():
        try:
            made = Chem.molzip(whole) if pieces else whole
            Chem.SanitizeMol(made)
            mol = Chem.MolFromSmiles(Chem.MolToSmiles(made))
        except (ValueError, RuntimeError):
            mol = None
    if mol is None or any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        raise NotJoined("What it makes is not a molecule")
    return Chem.MolToSmiles(mol)
