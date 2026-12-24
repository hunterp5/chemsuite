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

"""Tables on an article's page, from where the text, the drawings and the rules stand.

A table begins under its caption. The column headed *Compound* (or the like) names the compounds;
each name makes a row, bounded by the rules between them or else halfway to its neighbors. The
columns are where the cells of most rows stand. A table without such a column is not of compounds,
and is left out, as is one that lists a single compound's properties downwards; one with the
compounds along its top is turned over.
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass, replace

import numpy as np

from chemsuite.apps.extractor.pages.words import Box, Run

from .table import NAMES, Cell, Drawn, Row, Table, label_in

CAPTION = re.compile(r"Table\s+(S?\d+|[IVX]+)\s*[.:]\s*\S", re.IGNORECASE)
_OTHER = re.compile(r"(Figure|Scheme|Chart|Table)\s+S?\d+\s*[.:]\s*\S")
_WORD = re.compile(r"[A-Za-z][A-Za-z0-9\- ]{3,30}")
#: text this wide a share of the table is a footnote or the article going on
PROSE = 0.6
#: a column stands where more than this share of the rows leave no gap
FILLED = 0.45


@dataclass(frozen=True)
class _Area:
    top: float
    left: float
    low: float
    right: float

    def holds(self, box: Box) -> bool:
        down, across = (box[0] + box[2]) / 2, (box[1] + box[3]) / 2
        return self.top <= down < self.low and self.left <= across < self.right


@dataclass(frozen=True)
class Page:
    """What is on a page, but the text inside its drawings."""

    place: int
    size: tuple[int, int]  # height, width
    runs: Sequence[Run]
    drawings: Sequence[Box]
    #: where the straight lines are, as a picture
    rules: np.ndarray


def tables_on(page: Page) -> list[Table]:
    runs = [run for run in page.runs if not any(_inside(run.box, box) for box in page.drawings)]
    found = []
    for caption in runs:
        if CAPTION.match(caption.text) is None:
            continue
        area, title = _area(page, runs, caption)
        inside = [run for run in runs if area.holds(run.box)]
        blocks = _blocks(inside, area)
        sideways = None if blocks else _sideways(inside, page.place, title)
        if sideways is not None:
            found.append(sideways)
        for block in blocks:
            table = _table(page, runs, block, title)
            if table is not None:
                found.append(table)
    return found


def _inside(box: Box, other: Box) -> bool:
    down, across = (box[0] + box[2]) / 2, (box[1] + box[3]) / 2
    return other[0] <= down < other[2] and other[1] <= across < other[3]


def _area(page: Page, runs: list[Run], caption: Run) -> tuple[_Area, str]:
    """Where the caption's table is, and the whole caption."""
    high, wide = page.size
    middle = wide / 2
    left, right = 0.0, float(wide)
    if caption.box[1] > middle - 20:
        left = middle
    elif caption.box[3] < middle + 20 and (
        _runs_on(runs, caption, middle) or _has_text_beside(runs, caption, middle)
    ):
        right = middle
    inside = [run for run in runs if left <= run.middle[1] < right and run.box[0] > caption.box[0]]
    held = [run.box for run in runs if left <= run.middle[1] < right]
    width = max(b[3] for b in held) - min(b[1] for b in held)
    title, last = [caption.text], caption
    for run in sorted(inside, key=lambda r: (r.box[0], r.box[1])):
        near = run.box[0] - last.box[2] < 0.35 * (last.box[2] - last.box[0])
        alone = not any(abs(o.middle[0] - run.middle[0]) < 12 for o in inside if o is not run)
        if near and abs(run.box[1] - caption.box[1]) < 12 and alone:
            title.append(run.text)
            last = run
    low = float(high)
    for box, text in _sentences([run for run in inside if run.box[0] >= last.box[2]]):
        share = (box[3] - box[1]) / width
        if _OTHER.match(text) or share > PROSE or (share > 0.42 and len(text.split()) > 5):
            low = min(low, box[0])
    return _Area(last.box[2], left, low, right), " ".join(title)


def _lines(runs: list[Run]) -> list[list[Run]]:
    """The runs of each line, left to right."""
    lines: list[list[Run]] = []
    for run in sorted(runs, key=lambda r: r.middle[0]):
        if lines and run.middle[0] - lines[-1][0].middle[0] < 12:
            lines[-1].append(run)
        else:
            lines.append([run])
    return [sorted(line, key=lambda r: r.box[1]) for line in lines]


def _sentences(runs: list[Run]) -> list[tuple[Box, str]]:
    """The runs, those of one line joined where only a justified line's wide spaces part them."""
    joined: list[tuple[Box, str]] = []
    for line in _lines(runs):
        box, text = line[0].box, line[0].text
        for run in line[1:]:
            top, left, low, right = box
            if run.box[1] - right < 0.9 * (low - top):
                box = (min(top, run.box[0]), left, max(low, run.box[2]), max(right, run.box[3]))
                text = f"{text} {run.text}"
            else:
                joined.append((box, text))
                box, text = run.box, run.text
        joined.append((box, text))
    return joined


def _runs_on(runs: list[Run], caption: Run, middle: float) -> bool:
    """Whether the caption fills its half of the page and goes on in the next line."""
    high = caption.box[2] - caption.box[0]
    under = [run for run in runs if 0.6 * high < run.middle[0] - caption.middle[0] < 1.6 * high
             and run.box[1] < middle]  # fmt: skip
    return (
        caption.box[3] > 0.8 * middle
        and len(under) == 1
        and abs(under[0].box[1] - caption.box[1]) < 12
        and under[0].box[3] < middle + 20
    )


def _has_text_beside(runs: list[Run], caption: Run, middle: float) -> bool:
    """Whether the article goes on in the other half of the page beside the caption."""
    top = caption.box[0] - 40
    beside = [run for run in runs if run.box[1] > middle - 20 and top < run.middle[0] < top + 700]
    across = [run for run in runs if run.box[1] < middle - 30 and run.box[3] > middle + 30
              and caption.box[2] < run.middle[0] < top + 700]  # fmt: skip
    lines = [run for run in beside if run.box[3] - run.box[1] > 0.6 * middle * 0.8]
    return not across and len(lines) >= 3


def _blocks(runs: list[Run], area: _Area) -> list[tuple[Run, _Area]]:
    """The heads of the columns of names, each with its part of the table: some print two halves
    side by side."""
    heads = sorted((r for r in runs if NAMES.match(r.text) and len(r.text) < 40),
                   key=lambda r: r.box[0])  # fmt: skip
    if not heads:
        return []
    first = heads[0]
    level = [h for h in heads if abs(h.middle[0] - first.middle[0]) < 40]
    level.sort(key=lambda h: h.box[1])
    kept = [level[0]]
    for head in level[1:]:  # "Compound" and "ID" in one table are not two halves
        if _names_under(runs, head) >= 2 and head.box[1] - kept[-1].box[1] > 0.3 * (
            area.right - area.left
        ):
            kept.append(head)
    ends = [head.box[1] - 15 for head in kept[1:]] + [area.right]
    starts = [area.left, *ends[:-1]]
    return [(head, _Area(area.top, start, area.low, end))
            for head, start, end in zip(kept, starts, ends, strict=True)]  # fmt: skip


def _under(run: Run, head: Run) -> bool:
    """Whether *run* stands in the column *head* is over."""
    return run.box[0] > head.middle[0] and (
        run.box[1] - 25 < head.middle[1] < run.box[3] + 25
        or head.box[1] - 10 <= run.middle[1] <= head.box[3] + 10
    )


def _names_under(runs: list[Run], head: Run) -> int:
    return sum(_under(run, head) and bool(label_in(run.text)) for run in runs)


def _table(page: Page, runs: list[Run], block: tuple[Run, _Area], title: str) -> Table | None:
    head, area = block
    inside = [run for run in runs if area.holds(run.box)]
    drawn = [i for i, box in enumerate(page.drawings) if area.holds(box)]
    names = _names(inside, head)
    if len(names) < 2:
        return None
    edges = _edges(page, names, area, head)
    header = _header(inside, head, edges[0], [page.drawings[i] for i in drawn])
    body = [run for run in inside if edges[0] <= run.middle[0] < edges[-1]]
    boxes = [r.box for r in body] + [
        page.drawings[i] for i in drawn if edges[0] <= _middle(page.drawings[i]) < edges[-1]
    ]
    columns = _columns(boxes, edges, area, page.rules)
    if len(columns) < 2:
        return None
    rows = []
    for top, low, name in zip(edges[:-1], edges[1:], names, strict=True):
        cells = []
        for left, right in columns:
            spot = _Area(top, left, low, right)
            held = [i for i in drawn if spot.holds(page.drawings[i])]
            cells.append(_cell([r for r in body if spot.holds(r.box)], held, page))
        rows.append(Row(label_in(name.text) or name.text, tuple(cells)))
    header = [part for run in header for part in _split(run, columns)]
    heads = [_joined([r for r in header if _best(columns, r) == i]) for i in range(len(columns))]
    over = tuple((page.place, i) for i in drawn if page.drawings[i][2] <= head.box[0] + 10)
    return Table(page.place, title, tuple(heads), tuple(rows), over)


def _sideways(inside: list[Run], place: int, title: str) -> Table | None:
    """A table with its compounds along the top, turned over."""
    lines = _lines(inside)
    if not lines:
        return None
    names = lines[0]
    if sum(bool(label_in(name.text)) for name in names) < max(3, len(names) - 1):
        return None
    middles = [name.middle[1] for name in names]
    half = min(b - a for a, b in zip(middles, middles[1:], strict=False)) / 2
    heads: list[str] = []
    cells: list[list[Cell]] = [[] for _ in names]
    for line in lines[1:]:
        said = _joined([run for run in line if run.middle[1] < middles[0] - half])
        spots = [[r for r in line if abs(r.middle[1] - middle) < half] for middle in middles]
        if sum(map(len, spots)) != sum(run.middle[1] >= middles[0] - half for run in line):
            return None  # a compound has several columns
        if any(spots):
            heads.append(said)
            for held, spot in zip(cells, spots, strict=True):
                held.append(_cell(spot))
        elif heads:
            heads[-1] = f"{heads[-1]} {said}".strip()
    if not heads:
        return None
    rows = [Row(label_in(name.text) or name.text, (_cell([name]), *held))
            for name, held in zip(names, cells, strict=True)]  # fmt: skip
    return Table(place, title, ("Compound", *heads), tuple(rows))


def _names(inside: list[Run], head: Run) -> list[Run]:
    """The runs that name the rows: compounds' numbers, or a drug's name with values beside it."""
    names: list[Run] = []
    last = head
    for run in sorted((r for r in inside if _under(r, head)), key=lambda r: r.box[0]):
        apart = run.box[0] - last.box[2] > 0.5 * (last.box[2] - last.box[0])
        beside = any(abs(o.middle[0] - run.middle[0]) < 12 and any(c.isdigit() for c in o.text)
                     for o in inside if o is not run)  # fmt: skip
        if label_in(run.text) or (apart and beside and _WORD.fullmatch(run.text)):
            names.append(run)
        last = run
    if not names:
        return []
    # a head that spans two columns: the names are in the first
    left, right = min((name.box[1], name.box[3]) for name in names)
    for name in sorted(names, key=lambda n: n.box[1]):
        if name.box[1] < right:
            right = max(right, name.box[3])
    return [name for name in names if name.box[1] < right]


def _middle(box: Box) -> float:
    return (box[0] + box[2]) / 2


def _edges(page: Page, names: list[Run], area: _Area, head: Run) -> list[float]:
    """The heights between the rows, above the first and under the last."""
    left, right = min(n.box[1] for n in names), max(n.box[3] for n in names)
    column = page.rules[:, max(0, left) : right].mean(axis=1) > 0.8
    edges = []
    for one, other in zip(names, names[1:], strict=False):
        between = np.flatnonzero(column[one.box[2] : other.box[0]])
        halfway = (one.middle[0] + other.middle[0]) / 2
        edges.append(float(one.box[2] + between[0]) if len(between) else halfway)
    first, last = names[0], names[-1]
    half = max(edges[0] - first.middle[0], first.box[2] - first.middle[0])
    top = max(first.middle[0] - half, head.box[2] - 2.0)
    over = np.flatnonzero(column[head.box[2] - 5 : first.box[0]])
    if len(over):
        top = float(head.box[2] - 5 + over[-1])
    half = max(last.middle[0] - edges[-1], last.box[2] - last.middle[0])
    low = min(last.middle[0] + half, area.low)
    reach = int(min(last.box[2] + max(3 * half, 150), area.low, len(column)))
    under = np.flatnonzero(column[last.box[2] : reach])
    if len(under):
        low = float(last.box[2] + under[0])
    return [top, *edges, low]


def _header(inside: list[Run], head: Run, low: float, drawings: list[Box]) -> list[Run]:
    """The runs of the header: the lines that go on upwards from the first row without a gap."""
    ceiling = max((b[2] for b in drawings if b[2] < head.box[0] + 10), default=0)
    over = sorted((r for r in inside if ceiling <= r.box[0] and r.middle[0] < low),
                  key=lambda r: -r.box[2])  # fmt: skip
    kept: list[Run] = []
    top = min(head.box[0], low)
    for run in over:
        if run.box[2] >= top - 0.9 * (run.box[2] - run.box[0]):
            kept.append(run)
            top = min(top, run.box[0])
    return kept


def _columns(
    boxes: list[Box], edges: list[float], area: _Area, rules: np.ndarray
) -> list[tuple[float, float]]:
    """Where the columns are: between the gaps that nearly every row leaves."""
    left, right = int(area.left), int(area.right)
    filled = np.zeros((len(edges) - 1, right - left), bool)
    for top, start, low, end in boxes:
        row = int(np.searchsorted(edges, (top + low) / 2, side="right")) - 1
        if 0 <= row < len(filled):
            filled[row, max(0, start - left) : max(0, end - left)] = True
    full = filled.mean(axis=0) > (FILLED if len(filled) > 4 else 0)
    upright = rules[int(edges[0]) : int(edges[-1]), left:right].mean(axis=0) > 0.8
    full &= ~upright
    change = np.flatnonzero(np.diff(np.concatenate([[0], full.astype(np.int8), [0]])))
    spans = [[left + int(a), left + int(b)] for a, b in zip(change[::2], change[1::2], strict=True)]
    lines = left + np.flatnonzero(upright)
    joined: list[list[int]] = []
    for span in spans:
        ruled = joined and ((lines > joined[-1][0]) & (lines < span[1])).any()
        if joined and span[0] - joined[-1][1] < 9 and not ruled:
            joined[-1][1] = span[1]
        elif span[1] - span[0] > 5:
            joined.append(span)
    cuts = [area.left, *((a[1] + b[0]) / 2 for a, b in zip(joined, joined[1:], strict=False)),
            area.right]  # fmt: skip
    return list(zip(cuts, cuts[1:], strict=False)) if joined else []


def _split(run: Run, columns: list[tuple[float, float]]) -> list[Run]:
    """A header read as one though its words stand over different columns."""
    words = run.text.split()
    top, left, low, right = run.box
    step = (right - left) / max(1, len(run.text))
    parts, at = [], 0
    for word in words:
        at = run.text.index(word, at)
        end = at + len(word)
        parts.append(replace(run, text=word, box=(top, round(left + at * step), low,
                                                  round(left + end * step))))  # fmt: skip
        at = end
    over = {_best(columns, part) for part in parts}
    whole = all(right - left > end - start for start, end in (columns[i] for i in over))
    return parts if len(over) == len(words) == 2 and not whole else [run]


def _best(columns: list[tuple[float, float]], run: Run) -> int:
    _, left, _, right = run.box
    shared = [min(right, end) - max(left, start) for start, end in columns]
    return int(np.argmax(shared))


def _cell(runs: list[Run], drawn: Sequence[int] = (), page: Page | None = None) -> Cell:
    if drawn:  # crumbs of the drawing
        runs = [run for run in runs if any(c.isalnum() for c in run.text)]
    boxes = [run.box for run in runs]
    held: tuple[Drawn, ...] = ()
    if page is not None:
        boxes += [page.drawings[i] for i in drawn]
        held = tuple((page.place, i) for i in drawn)
    if not boxes:
        return Cell()
    box = (min(b[0] for b in boxes), min(b[1] for b in boxes),
           max(b[2] for b in boxes), max(b[3] for b in boxes))  # fmt: skip
    return Cell(_joined(runs), box, min((r.sure for r in runs), default=1.0), held)


def _joined(runs: list[Run]) -> str:
    """Their text, line by line."""
    lines: list[list[Run]] = []
    for run in sorted(runs, key=lambda r: r.middle[0]):
        if lines and run.middle[0] - lines[-1][0].middle[0] < 0.5 * (run.box[2] - run.box[0]):
            lines[-1].append(run)
        else:
            lines.append([run])
    return " ".join(r.text for line in lines for r in sorted(line, key=lambda r: r.box[1]))
