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

"""Tables in a patent's text, read from its XML.

One table is several groups of columns: often its title in one, the header in another and the values
in a third whose columns are not the header's, as a number and its unit have one each. Their widths
are given, so each entry has its place across, and goes to the column of the header it is under.
"""

from __future__ import annotations

import re
from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from xml.etree.ElementTree import Element

from chemsuite.apps.extractor.pages.words import raised

from .table import NAMES, WHOLE, Cell, Drawn, Row, Table, label_in

_WIDTH = re.compile(r"\d+(\.\d+)?")
_NAMED = re.compile(r"(compound|example|ex\.?)\s+\S*\d", re.IGNORECASE)
#: columns a table may have; the standard's own limit is far under it
MOST = 200


@dataclass(frozen=True)
class _Entry:
    text: str
    drawn: tuple[Drawn, ...]
    left: float
    right: float

    def __bool__(self) -> bool:
        return bool(self.text or self.drawn)


_Line = list[_Entry]


def tables_in(text: Element, placed: Mapping[str, int]) -> list[Table]:
    """The tables of compounds in a patent's *text*, with ``Table.place`` counting all its tables.
    *placed* gives the index of a drawing by its element's id."""
    found = []
    for place, table in enumerate(text.iter("table")):
        lines = [line for group in table.iter("tgroup") for line in _lines(group, placed)]
        found += _tables(place, lines)
    return found


def said(element: Element) -> str:
    """The text of *element*, digits raised as they are and the letters of footnotes left out."""
    return " ".join("".join(_pieces(element)).split())


def _pieces(element: Element) -> Iterator[str]:
    if element.tag in ("chemistry", "maths", "img"):
        return
    if element.tag == "sup":
        inner = "".join(element.itertext())
        yield raised(inner) if any(c.isdigit() for c in inner) else ""
        return
    yield element.text or ""
    for part in element:
        yield from _pieces(part)
        yield part.tail or ""


def _lines(group: Element, placed: Mapping[str, int]) -> Iterator[_Line]:
    """Its rows, each entry with its place across; a rule is a row of nothing."""
    names, edges = {}, [0.0]
    for number, column in enumerate(group.findall("colspec")[:MOST]):
        width = _WIDTH.match(column.get("colwidth", ""))
        names[column.get("colname", str(number + 1))] = number
        edges.append(edges[-1] + (float(width[0]) if width else 1.0))
    if len(edges) < 2:
        return
    for row in group.iter("row"):
        line, at = [], 0
        for entry in row.findall("entry"):
            first = names.get(entry.get("namest") or entry.get("colname") or "", at)
            last = max(first, names.get(entry.get("nameend") or "", first))
            if first >= len(edges) - 1:
                break
            ids = [chemistry.get("id", "") for chemistry in entry.iter("chemistry")]
            drawn = tuple((placed[i], WHOLE) for i in ids if i in placed)
            line.append(_Entry(said(entry), drawn, edges[first], edges[last + 1]))
            at = last + 1
        yield line


def _tables(place: int, lines: list[_Line]) -> list[Table]:
    title, over, start = _title(lines)
    header = _header(lines, start)
    if header is None:
        return []
    columns, heads, start = header
    names = [i for i, head in enumerate(heads) if NAMES.match(head)]
    if not names:
        names = [i for i in range(len(columns)) if _names_things(lines[start:], columns, i)][:1]
    if not names:
        return []
    ends = [*names[1:], len(columns)]
    found = []
    for name, end in zip(names, ends, strict=True):
        first = 0 if name == names[0] else name
        if len(names) == 1 or _names_things(lines[start:], columns, name, 0.5):
            rows = _rows(lines[start:], columns, name, range(first, end))
            if len(rows) > 1:
                found.append(Table(place, title, tuple(heads[first:end]), tuple(rows), over))
    return found


def _title(lines: list[_Line]) -> tuple[str, tuple[Drawn, ...], int]:
    """The title, the drawings over the header and where that begins."""
    words: list[str] = []
    over: list[Drawn] = []
    at = 0
    scaffold = _scaffold(lines)
    for at, line in enumerate(lines):
        held = [entry for entry in line if entry]
        if at <= scaffold:
            words += [entry.text for entry in held if entry.text]
            over += [i for entry in held for i in entry.drawn]
            continue
        wide = max((entry.right for entry in line), default=0.0)
        if len(held) > 1 and not any(e.drawn for e in held):
            break
        if not held:
            continue
        if any(entry.drawn for entry in held):
            if any(label_in(entry.text) for entry in held):
                break
            over += [i for entry in held for i in entry.drawn]
        elif held[0].right - held[0].left < 0.6 * wide:
            break
        else:
            words.append(held[0].text)
    return " ".join(words), tuple(over), at


def _scaffold(lines: list[_Line]) -> int:
    """The last line with a drawing before the header, or -1."""
    last = -1
    for at, line in enumerate(lines):
        texts = [entry.text for entry in line if entry.text]
        drawn = any(entry.drawn for entry in line)
        if len(texts) > 1 or (drawn and any(NAMES.match(text) for text in texts)):
            break
        if at > 0 and any(label_in(text) for text in texts):
            break
        if drawn:
            last = at
    return last


def _header(
    lines: list[_Line], start: int
) -> tuple[list[tuple[float, float]], list[str], int] | None:
    """The columns, what heads them, and the first line of the values."""
    rows = []
    at = start
    while at < len(lines) and any(lines[at]):
        if rows and any(entry.drawn for entry in lines[at]):
            break
        rows.append(lines[at])
        at += 1
    if not rows:
        return None
    if any(e.drawn or _NAMED.match(e.text) for e in rows[0]):  # it has no header
        return [(e.left, e.right) for e in rows[0]], [""] * len(rows[0]), start
    finest = max(rows, key=lambda row: sum(map(bool, row)))
    columns = [(entry.left, entry.right) for entry in finest]
    heads = [""] * len(columns)
    for row in rows:
        for entry in row:
            if entry.text:
                for i in _spans(columns, entry):
                    heads[i] = _run_on(heads[i], entry.text)
    return columns, heads, at


def _run_on(text: str, more: str) -> str:
    if text.endswith("-") and more[:1].islower():
        return text[:-1] + more
    return f"{text} {more}".strip()


def _spans(columns: list[tuple[float, float]], entry: _Entry) -> list[int]:
    """The columns *entry* is over: those it covers more than half of, or the one it is most in."""
    shared = [min(entry.right, right) - max(entry.left, left) for left, right in columns]
    over = [i for i, (left, right) in enumerate(columns) if shared[i] > 0.5 * (right - left)]
    return over if len(over) > 1 else [max(range(len(columns)), key=shared.__getitem__)]


def _names_things(
    lines: list[_Line], columns: list[tuple[float, float]], at: int, share: float = 0.8
) -> bool:
    """Whether what stands in a column without a head, or with one of several, are names."""
    held = [e.text for line in lines for e in line if e.text and _spans(columns, e)[0] == at]
    if share < 0.8:
        return sum(bool(label_in(text)) for text in held) >= share * max(1, len(held))
    return len(held) > 1 and sum(bool(_NAMED.match(t) and label_in(t)) for t in held) >= (
        share * len(held)
    )


def _rows(
    lines: list[_Line], columns: list[tuple[float, float]], name: int, part: range
) -> list[Row]:
    rows: list[Row] = []
    going_on = False
    for line in lines:
        texts = [""] * len(columns)
        drawn: list[tuple[Drawn, ...]] = [()] * len(columns)
        for entry in line:
            for i in _spans(columns, entry):
                texts[i] = f"{texts[i]} {entry.text}".strip()
                drawn[i] = (*drawn[i], *entry.drawn)
        label = label_in(texts[name])
        cells = [Cell(texts[i], drawn=drawn[i]) for i in part]
        if label:
            rows.append(Row(label, tuple(cells)))
            going_on = True
        elif not any(line) or texts[name]:
            going_on = False
        elif going_on:  # the row's text runs on in a line of its own
            rows[-1] = Row(rows[-1].label, tuple(
                Cell(f"{old.text} {new.text}".strip(), drawn=old.drawn + new.drawn)
                for old, new in zip(rows[-1].cells, cells, strict=True)))  # fmt: skip
    return rows
