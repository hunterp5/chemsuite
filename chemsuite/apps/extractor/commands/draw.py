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

"""The page or patent drawing that is looked at, drawn beside the window's work."""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

import numpy as np

from chemsuite.apps.extractor.pages.patent import Patent
from chemsuite.apps.extractor.pages.pdf import Pdf
from chemsuite.apps.extractor.pages.source import PDF, Source, SourceError
from chemsuite.ui.shell.jobs import QUICK

if TYPE_CHECKING:
    from .host import ExtractorHost


def draw(host: ExtractorHost, place: int, then: Callable[[np.ndarray, int], None]) -> None:
    """Draw *place*, instead of the last one asked for if that is not done yet, and give *then*
    its picture and how many there are."""
    source, document, of = host.document.source, host.document, host.document.generation
    if source is None:
        return
    if host.drawing is not None:
        host.drawing.cancel()

    def work(job) -> tuple[np.ndarray, int] | str:
        job.cancel_token.raise_if_canceled()
        try:
            return picture_of(source, place)
        except SourceError as error:
            return str(error)

    def done(drawn: tuple[np.ndarray, int] | str) -> None:
        if document.generation != of:
            return
        if isinstance(drawn, str):
            host.say(f"The page cannot be shown: {drawn}")
        else:
            then(*drawn)

    host.drawing = host.program.run(f"Drawing page {place + 1}…", work, done, lane=QUICK,
                                    background=True)  # fmt: skip


def picture_of(source: Source, place: int) -> tuple[np.ndarray, int]:
    """As it was when structures were looked for in it: their boxes are in its pixels."""
    if source.kind == PDF:
        with Pdf(source.data) as pdf:
            return pdf.picture(place), pdf.pages
    patent = Patent(source.data)
    return patent.picture(patent.drawings[place]), len(patent.drawings)
