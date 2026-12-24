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
from collections.abc import Callable
from dataclasses import replace

from chemsuite.apps.extractor.pages.patent import Patent
from chemsuite.apps.extractor.pages.pdf import Pdf
from chemsuite.apps.extractor.pages.source import PDF, Source, SourceError
from chemsuite.core.jobs import Canceled, CancelToken, Progress, check

from .cutout import cut_out
from .detect import Detector
from .filed import molecules
from .found import Findings, Structure, packed
from .marks import Marks, opened, without_specks
from .models import Networks
from .pictures import inked
from .read import Reader

log = logging.getLogger(__name__)

#: smaller drawings (pixels at 300 dpi) are specks
SMALLEST = 20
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
        else:
            patent = Patent(source.data)
            work.search(len(patent.drawings), lambda at: _in_drawing(patent, at))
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
        self.cancel, self.progress = cancel, progress

    def findings(self) -> Findings:
        order = sorted(self.structures, key=lambda one: one.place)  # stable: reading order kept
        return Findings(tuple(order), frozenset(self.searched))

    def search(self, places: int, drawings_at: Search) -> None:
        todo = [place for place in range(places) if place not in self.searched]
        for number, place in enumerate(todo):
            check(self.cancel)
            self._tell(number, 2 * len(todo))
            try:
                self.structures += drawings_at(place)
            except SourceError as error:  # one bad page does not lose the others
                log.warning("skipped: %s", error)
            self.searched.add(place)

    def read(self, reader: Reader, marks: Marks) -> None:
        todo = [i for i, one in enumerate(self.structures) if one.reading is None]
        for number, i in enumerate(todo):
            check(self.cancel)
            self._tell(len(todo) + number, 2 * len(todo))
            one = self.structures[i]
            picture = one.pixels()
            reading = reader.read(picture, self.cancel)
            spots = marks.find(picture, reading)
            shape = picture.shape[1] / picture.shape[0]
            reading = opened(reading, spots, shape)
            if one.filed:  # it was cut out as one molecule
                reading = without_specks(reading, shape)
            self.structures[i] = replace(one, reading=reading, marks=len(spots))

    def _tell(self, done: int, total: int) -> None:
        if self.progress is not None:
            self.progress(done, total)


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
