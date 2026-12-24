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

"""An article's pages as pictures, through PDFium.

PDFium is not thread-safe, so one call into it runs at a time in the whole program.
"""

from __future__ import annotations

import threading

import numpy as np
import pypdfium2
import pypdfium2.raw as raw

from .source import SourceError
from .words import Letter, Run, runs_of

#: what the recognizers were measured at
DPI = 300
MAX_PAGES = 2000
#: a page is drawn smaller rather than larger than this (a normal one is 8.4 million)
MAX_PIXELS = 40_000_000
#: of a page's text; a dense one has ten thousand
MAX_LETTERS = 200_000
_lock = threading.Lock()


class Pdf:
    def __init__(self, data: bytes) -> None:
        with _lock:
            try:
                self._document = pypdfium2.PdfDocument(data)
            except pypdfium2.PdfiumError as error:
                raise SourceError("the PDF is damaged or needs a password") from error
            self.pages = len(self._document)
        if self.pages > MAX_PAGES:
            self.close()
            raise SourceError(f"it has more than {MAX_PAGES} pages")

    def picture(self, page: int) -> np.ndarray:
        """Page *page* (from 0), rows x columns x RGB. Raises :class:`SourceError`."""
        with _lock:
            try:
                drawn = self._document[page]
                picture = drawn.render(scale=self._scale(drawn)).to_numpy()[..., :3]
            except pypdfium2.PdfiumError as error:
                raise SourceError(f"page {page + 1} cannot be drawn") from error
            return picture[..., ::-1].copy()  # PDFium's is BGR, in memory it will reuse

    def text(self, page: int) -> list[Run]:
        """What is printed on *page* as text, in the pixels of its picture."""
        with _lock:
            try:
                drawn = self._document[page]
                _, high = drawn.get_size()
                scale = self._scale(drawn)
                text = drawn.get_textpage()
                left, low, _, _ = drawn.get_cropbox()
                letters = []
                for i in range(min(text.count_chars(), MAX_LETTERS)):
                    code = raw.FPDFText_GetUnicode(text.raw, i)
                    if code <= 32 or 0xD800 <= code < 0xE000 or code == 0xFFFE:
                        continue
                    x0, y0, x1, y1 = text.get_charbox(i, loose=True)
                    top = high - (y1 - low)
                    letters.append(Letter(chr(code), top * scale, (x0 - left) * scale,
                                          (high - (y0 - low)) * scale,
                                          (x1 - left) * scale))  # fmt: skip
            except pypdfium2.PdfiumError as error:
                raise SourceError(f"page {page + 1} has text that cannot be read") from error
        return runs_of(letters)

    @staticmethod
    def _scale(drawn: pypdfium2.PdfPage) -> float:
        wide, high = drawn.get_size()
        return min(DPI / 72, (MAX_PIXELS / max(wide * high, 1.0)) ** 0.5)

    def close(self) -> None:
        with _lock:
            self._document.close()

    def __enter__(self) -> Pdf:
        return self

    def __exit__(self, *_error: object) -> None:
        self.close()
