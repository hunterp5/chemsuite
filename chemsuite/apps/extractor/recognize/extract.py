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

"""A whole document: every place searched for drawings, then every drawing read.

The two halves come one after the other because their networks are large (1.6 and 1.0 GB at work):
those of the first are let go before those of the second are opened.
"""

from __future__ import annotations

import logging
from collections.abc import Callable, Sequence
from dataclasses import replace

import numpy as np

from chemsuite.apps.extractor.pages.patent import Patent
from chemsuite.apps.extractor.pages.pdf import Pdf
from chemsuite.apps.extractor.pages.source import PDF, Source, SourceError
from chemsuite.apps.extractor.pages.words import Run
from chemsuite.apps.extractor.tables.filed_tables import tables_in
from chemsuite.apps.extractor.tables.layout import Page, tables_on
from chemsuite.apps.extractor.tables.table import Table
from chemsuite.core.jobs import Canceled, CancelToken, Progress, check

from .cutout import cut_out, molecule
from .detect import Detector
from .filed import molecules
from .found import Findings, Structure, packed
from .letters import INK, Letters, rules
from .marks import Marks, opened, without_doubles, without_specks
from .models import Networks
from .names import beneath, headed, in_scheme
from .pictures import inked
from .read import Reader

log = logging.getLogger(__name__)

#: smaller drawings (pixels at 300 dpi) are specks
SMALLEST = 20
#: cleared around what is already read, and the ink that is too little to hold text (pixels)
AROUND = 10
LITTLE = 300
#: gives the drawings at a place
Search = Callable[[int], list[Structure]]


def extract(
    source: Source,
    networks: Networks,
    before: Findings | None = None,
    *,
    cancel: CancelToken | None = None,
    progress: Progress | None = None,
) -> Findings:
    """Everything in *source*, going on from *before*. Canceled, it raises ``Canceled`` with what
    it has; given back as *before*, that is not done again."""
    work = _Work(before or Findings(), cancel, progress)
    try:
        if source.kind == PDF:
            with Pdf(source.data) as pdf:
                if len(work.searched) < pdf.pages:
                    detector = Detector(networks)
                    work.search(pdf.pages, lambda page: _on_page(pdf, detector, page))
                    del detector
                if len(work.told) < pdf.pages:
                    work.tell(pdf, Letters(networks))
        else:
            patent = Patent(source.data)
            work.search(len(patent.drawings), lambda at: _in_drawing(patent, at))
            work.tell_patent(patent, networks)
        if work.findings().unread:
            work.read(Reader(networks), Marks(networks))
    except Canceled:
        raise Canceled(work.findings()) from None
    return work.findings()


class _Work:
    def __init__(
        self, before: Findings, cancel: CancelToken | None, progress: Progress | None
    ) -> None:
        self.structures = list(before.structures)
        self.searched = set(before.searched)
        self.tables = list(before.tables)
        self.told = set(before.told)
        self.cancel, self.progress = cancel, progress

    def findings(self) -> Findings:
        order = sorted(self.structures, key=lambda one: one.place)  # stable: reading order kept
        tables = sorted(self.tables, key=lambda one: one.place)
        return Findings(tuple(order), frozenset(self.searched), tuple(tables), frozenset(self.told))

    def search(self, places: int, drawings_at: Search) -> None:
        todo = [place for place in range(places) if place not in self.searched]
        for number, place in enumerate(todo):
            check(self.cancel)
            self._report(0, number, len(todo))
            try:
                self.structures += drawings_at(place)
            except SourceError as error:  # one bad page does not lose the others
                log.warning("skipped: %s", error)
            self.searched.add(place)

    def read(self, reader: Reader, marks: Marks) -> None:
        todo = [i for i, one in enumerate(self.structures) if one.reading is None]
        for number, i in enumerate(todo):
            check(self.cancel)
            self._report(2, number, len(todo))
            one = self.structures[i]
            picture = one.pixels()
            reading = reader.read(picture, self.cancel)
            spots = marks.find(picture, reading)
            shape = picture.shape[1] / picture.shape[0]
            reading = opened(without_doubles(reading, shape), spots, shape)
            if one.filed:  # it was cut out as one molecule
                reading = without_specks(reading, shape)
            self.structures[i] = replace(one, reading=reading, marks=len(spots))

    def tell(self, pdf: Pdf, letters: Letters) -> None:
        """Read each page's names and tables."""
        todo = [place for place in range(pdf.pages) if place not in self.told]
        for number, place in enumerate(todo):
            check(self.cancel)
            self._report(1, number, len(todo))
            here = [i for i, one in enumerate(self.structures) if one.place == place]
            drawn = [self.structures[i] for i in here]
            boxes = [one.box for one in drawn]
            try:
                page = _printed(pdf, letters, place, drawn, self.cancel)
            except SourceError as error:
                log.warning("skipped: %s", error)
                self.told.add(place)
                continue
            tables = tables_on(page)
            self.tables += tables
            for i, name in zip(here, beneath(boxes, _outside(page.runs, tables)), strict=True):
                self.structures[i] = replace(self.structures[i], name=name)
            self.told.add(place)

    def tell_patent(self, patent: Patent, networks: Networks) -> None:
        """Name each drawing by the heading over it, or its molecules by what is printed there."""
        todo = [place for place in range(len(patent.drawings)) if place not in self.told]
        if not todo:
            return
        self.tables = tables_in(patent.text, patent.placed)
        heads = headed(patent.text, patent.placed)
        letters: Letters | None = None
        for number, place in enumerate(todo):
            check(self.cancel)
            self._report(1, number, len(todo))
            here = [i for i, one in enumerate(self.structures) if one.place == place]
            over = heads.get(place)
            head = "" if over is None else over.name
            boxes = [self.structures[i].box for i in here]
            names = [""] * len(here)
            drawn = [self.structures[i] for i in here]
            rest = _cleared(patent.picture(patent.drawings[place]), drawn, ()) if here else None
            if rest is not None and _has_text(rest):
                letters = letters or Letters(networks)
                names = [
                    in_scheme(n, head) for n in beneath(boxes, letters.find(rest, self.cancel))
                ]
            if len(names) == 1 and not names[0] and over is not None and over.first:
                names = [head]
            for i, name in zip(here, names, strict=True):
                self.structures[i] = replace(self.structures[i], name=name)
            self.told.add(place)

    def _report(self, part: int, done: int, count: int) -> None:
        """The job is three parts: the drawings, the text and the reading."""
        if self.progress is not None:
            self.progress(part * count + done, 3 * count)


def _printed(
    pdf: Pdf, letters: Letters, place: int, drawn: list[Structure], cancel: CancelToken | None
) -> Page:
    """What is on a page: the PDF's own text, and what is only ink."""
    picture = pdf.picture(place)
    own = pdf.text(place)
    rest = _cleared(picture, drawn, own)
    read = letters.find(rest, cancel) if _has_text(rest) else []
    boxes = [one.box for one in drawn]
    return Page(place, picture.shape[:2], [*own, *read], boxes, rules(picture.min(axis=2) < INK))


def _has_text(rest: np.ndarray) -> bool:
    return int((rest.min(axis=2) < INK).sum()) > LITTLE


def _cleared(picture: np.ndarray, drawn: Sequence[Structure], own: Sequence[Run]) -> np.ndarray:
    """*picture* without the drawings and the text that is known. A number that stands by itself
    within a drawing's box stays."""
    rest = picture.copy()
    for run in own:
        top, left, low, right = run.box
        rest[max(0, top - AROUND) : low + AROUND, max(0, left - AROUND) : right + AROUND] = 255
    for one in drawn:
        top, left, low, right = one.box
        up, before = min(AROUND, top), min(AROUND, left)
        spot = rest[top - up : low + AROUND, left - before : right + AROUND]
        ink = np.zeros(spot.shape[:2], bool)
        ink[up : up + low - top, before : before + right - left] = one.pixels().min(axis=2) < INK
        spot[molecule(ink)] = 255
    return rest


def _outside(runs: Sequence[Run], tables: list[Table]) -> list[Run]:
    """The runs that are not in the rows of a table: a value there is not a drawing's name."""
    cells = {cell.box for table in tables for row in table.rows for cell in row.cells if cell.box}
    return [run for run in runs
            if not any(c[0] <= run.middle[0] <= c[2] and c[1] <= run.middle[1] <= c[3]
                       for c in cells)]  # fmt: skip


def _on_page(pdf: Pdf, detector: Detector, page: int) -> list[Structure]:
    picture = pdf.picture(page)
    return [Structure(page, one.box, packed(one.picture))
            for one in cut_out(picture, detector.find(picture))
            if min(one.picture.shape[:2]) >= SMALLEST]  # fmt: skip


def _in_drawing(patent: Patent, at: int) -> list[Structure]:
    """Each molecule its ChemDraw file has; the whole drawing when that is no help."""
    drawing = patent.drawings[at]
    picture = patent.picture(drawing)
    if drawing.chemdraw_file:
        try:
            found = molecules(picture, patent.read(drawing.chemdraw_file))
        except SourceError as error:
            log.warning("%s", error)
            found = []
        if found:
            return [Structure(at, one.cutout.box, packed(one.cutout.picture), filed=one.smiles)
                    for one in found]  # fmt: skip
    box = inked(picture)
    if box is None:
        return []
    whole = picture[box[0] : box[2], box[1] : box[3]]
    return [Structure(at, box, packed(whole))] if min(whole.shape[:2]) >= SMALLEST else []
