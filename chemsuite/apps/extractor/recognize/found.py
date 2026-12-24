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

"""What was found in a document. Plain values that never change, so a job can hand them over and
the document can keep and undo them."""

from __future__ import annotations

import io
from dataclasses import dataclass

import numpy as np
from PIL import Image

from chemsuite.apps.extractor.pages.words import Box
from chemsuite.apps.extractor.tables.table import Table

from .read import Reading


@dataclass(frozen=True)
class Structure:
    """One drawing of a molecule: where it is, how it looks and what it was read as."""

    #: the page (from 0), or the patent's drawing in the order of its text
    place: int
    box: Box  # on the page or drawing as it is rendered for reading
    picture: bytes  # PNG
    reading: Reading | None = None  # None until it is read
    #: how many attachment points were marked on it
    marks: int = 0
    #: what the patent's own ChemDraw file says it is; "" when nothing does
    filed: str = ""
    #: the number or name printed by it, or ""
    name: str = ""

    def pixels(self) -> np.ndarray:
        with Image.open(io.BytesIO(self.picture), formats=["PNG"]) as held:
            return np.asarray(held.convert("RGB"))


@dataclass(frozen=True)
class Findings:
    """What is known so far. *searched* are the places whose drawings are all here."""

    structures: tuple[Structure, ...] = ()
    searched: frozenset[int] = frozenset()
    tables: tuple[Table, ...] = ()
    #: the places whose text was read for names and tables
    told: frozenset[int] = frozenset()

    @property
    def unread(self) -> int:
        return sum(one.reading is None for one in self.structures)


def packed(picture: np.ndarray) -> bytes:
    held = io.BytesIO()
    Image.fromarray(picture).save(held, "PNG")
    return held.getvalue()
