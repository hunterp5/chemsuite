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

"""A patent's own zip: its chemical drawings in the order of its text, each a picture and, nearly
always, the ChemDraw file it was drawn in."""

from __future__ import annotations

import io
import zipfile
import zlib
from dataclasses import dataclass
from pathlib import PurePosixPath
from xml.etree import ElementTree

import numpy as np
from PIL import Image

from .source import SourceError

#: of one file in the zip, and of one picture
MAX_FILE = 64 * 1024**2
MAX_PIXELS = 60_000_000
SECTIONS = {"abstract": "Abstract", "description": "Description", "claims": "Claims"}


@dataclass(frozen=True)
class Drawing:
    name: str  # the picture's, without its suffix
    section: str  # one of SECTIONS' values, or ""
    picture_file: str
    chemdraw_file: str  # "" when there is none


class Patent:
    """Raises :class:`SourceError` for a zip that cannot be read."""

    def __init__(self, data: bytes) -> None:
        try:
            self._zip = zipfile.ZipFile(io.BytesIO(data))
        except (zipfile.BadZipFile, NotImplementedError) as error:
            raise SourceError("the zip is damaged") from error
        #: each file by its own name: a zip's folders mean nothing here
        self._files = {PurePosixPath(f.filename).name.upper(): f for f in self._zip.infolist()}
        texts = [n for n in self._files if n.startswith("US") and n.endswith(".XML")]
        if not texts:
            raise SourceError("the zip is not a patent's from the USPTO")
        self.text = self._parsed(self.read(min(texts)))
        #: the index in ``drawings`` of each drawing's element, by its id in the text
        self.placed: dict[str, int] = {}
        self.drawings = self._drawings(self.text)

    def read(self, name: str) -> bytes:
        found = self._files.get(name.upper())
        if found is None:
            raise SourceError(f"{name} is missing from the zip")
        if found.file_size > MAX_FILE:
            raise SourceError(f"{name} is too large")
        try:
            return self._zip.read(found)
        except (zipfile.BadZipFile, NotImplementedError, RuntimeError, zlib.error) as error:
            raise SourceError(f"{name} is damaged") from error

    def picture(self, drawing: Drawing) -> np.ndarray:
        """The drawing, rows x columns x RGB."""
        try:
            with Image.open(io.BytesIO(self.read(drawing.picture_file)), formats=["TIFF"]) as held:
                if held.width * held.height > MAX_PIXELS:
                    raise SourceError(f"{drawing.picture_file} is too large")
                return np.asarray(held.convert("RGB"))
        except (OSError, ValueError, SyntaxError) as error:
            if isinstance(error, SourceError):
                raise
            raise SourceError(f"{drawing.picture_file} cannot be read") from error

    @staticmethod
    def _parsed(text: bytes) -> ElementTree.Element:
        if b"<!ENTITY" in text:  # none are needed, and they can be made to fill the memory
            raise SourceError("its text defines entities, which are not read")
        try:
            return ElementTree.fromstring(text)
        except ElementTree.ParseError as error:
            raise SourceError("its text is damaged") from error

    def _drawings(self, root: ElementTree.Element) -> list[Drawing]:
        files = {
            found.get("idref"): found.get("cdx-file", "") for found in root.iter("us-chemistry")
        }
        drawings = []
        for part in root:
            section = SECTIONS.get(part.tag, "")
            for place in part.iter("chemistry"):
                picture = place.find("img")
                name = "" if picture is None else picture.get("file", "")
                if name:
                    chemdraw = files.get(place.get("id")) or ""
                    if chemdraw.upper() not in self._files:
                        chemdraw = ""
                    stem = PurePosixPath(name).stem
                    self.placed.setdefault(place.get("id", ""), len(drawings))
                    drawings.append(Drawing(stem, section, name, chemdraw))
        return drawings
