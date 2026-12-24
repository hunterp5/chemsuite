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

"""Text that is only a picture: most tables of journals and the numbers under their drawings.

PaddleOCR's two small networks do it: one finds lines of text, the other reads them. A line is cut
at wide gaps first, since the reader joins what stands side by side. What it gets wrong is in
``docs/extractor/m4-review.md``.
"""

from __future__ import annotations

import re

import numpy as np
from PIL import Image
from scipy import ndimage

from chemsuite.apps.extractor.pages.words import GAP, Box, Run
from chemsuite.core.jobs import CancelToken, check

from .models import Networks

#: where the finder is this sure there is text, and on average over a line
SEEN, SURE = 0.3, 0.5
#: the finder's lines are this much narrower than the text (its training shrank them)
GROWN = 1.6
#: the reader's lines are this high
HIGH = 48
NARROWEST = 320
AT_ONCE = 8
#: how sure a dash is that was found by its shape
DASH = 0.9
INK = 150
#: text is higher than this (pixels at 300 dpi)
SMALLEST = 13
#: what wavy lines are read as
_NOISE = re.compile(r"[wvmnu~]{4,}|[.,'`|_~ ]+")
#: what chemistry prints besides ASCII; the reader knows 18,000 characters, most of them Chinese
MORE = set("±×·°µμ≤≥≈~−–—•†‡§′″→∼®™αβγδεζηθικλνξπρστφχψωΔΣΩΦΨÅåéèüöäßñç")


class Letters:
    def __init__(self, networks: Networks) -> None:
        self._finder = networks.session("text_lines")
        self._reader = networks.session("text")
        held = self._reader.get_modelmeta().custom_metadata_map["character"]
        letters = ["", *held.split("\n"), " "]
        count = self._reader.get_outputs()[0].shape[2]
        self._letters = (letters + [""] * count)[:count]
        self._wanted = np.array([i == 0 or _is_wanted(c) for i, c in enumerate(self._letters)])

    def find(self, picture: np.ndarray, cancel: CancelToken | None = None) -> list[Run]:
        """What is written in *picture* (RGB), in reading order."""
        dark = picture.min(axis=2) < INK
        if not dark.any():
            return []
        dark &= ~rules(dark)
        spots = [spot for line in self._lines(picture) for spot in _pieces(dark, line)]
        said = self._read(picture, spots, cancel)
        runs = []
        for box, (text, sure) in zip(spots, said, strict=True):
            if text and not _NOISE.fullmatch(text):
                kept, note = _without_note(text, dark, box)
                runs.append(Run(kept, box, note, sure))
        return sorted(runs + _dashes(dark, spots), key=lambda run: run.box[:2])

    def _lines(self, picture: np.ndarray) -> list[Box]:
        high, wide = picture.shape[:2]
        rows, columns = (max(32, round(side / 32) * 32) for side in (high, wide))
        small = Image.fromarray(picture).resize((columns, rows), Image.Resampling.BILINEAR)
        (said,) = self._finder.run(None, {"x": _given(small)[None]})
        chance = said[0, 0]
        parts, _ = ndimage.label(chance > SEEN, np.ones((3, 3)))
        found = []
        for number, (down, across) in enumerate(ndimage.find_objects(parts), 1):
            tall, long = down.stop - down.start, across.stop - across.start
            here = parts[down, across] == number
            if min(tall, long) < 3 or chance[down, across][here].mean() < SURE:
                continue
            grow = tall * long * GROWN / (2 * (tall + long))
            found.append((max(0, round((down.start - grow) * high / rows)),
                          max(0, round((across.start - grow) * wide / columns)),
                          min(high, round((down.stop + grow) * high / rows)),
                          min(wide, round((across.stop + grow) * wide / columns))))  # fmt: skip
        return found

    def _read(
        self, picture: np.ndarray, spots: list[Box], cancel: CancelToken | None
    ) -> list[tuple[str, float]]:
        """Each spot's text and how sure its worst letter is."""
        said = [("", 0.0)] * len(spots)
        order = sorted(range(len(spots)), key=lambda i: _length(spots[i]))
        for start in range(0, len(order), AT_ONCE):
            check(cancel)
            these = order[start : start + AT_ONCE]
            lines = []
            for i in these:
                top, left, low, right = spots[i]
                cut = Image.fromarray(picture[top:low, left:right])
                size = (max(8, int(np.ceil(HIGH * _length(spots[i])))), HIGH)
                lines.append(_given(cut.resize(size, Image.Resampling.BILINEAR)))
            wide = max(NARROWEST, *(line.shape[2] for line in lines))
            given = np.zeros((len(lines), 3, HIGH, wide), np.float32)
            for line, room in zip(lines, given, strict=True):
                room[:, :, : line.shape[2]] = line
            (chances,) = self._reader.run(None, {"x": given})
            chances = np.where(self._wanted, chances, 0)
            for i, best, sure in zip(these, chances.argmax(2), chances.max(2), strict=True):
                new = (best != 0) & (best != np.concatenate([[0], best[:-1]]))
                if new.any():
                    text = "".join(self._letters[n] for n in best[new]).strip()
                    said[i] = text, float(sure[new].min())
        return said


def _is_wanted(letter: str) -> bool:
    return len(letter) == 1 and (" " <= letter <= "~" or letter in MORE)


def _given(picture: Image.Image) -> np.ndarray:
    return (np.asarray(picture, np.float32) / 127.5 - 1).transpose(2, 0, 1)


def _length(box: Box) -> float:
    top, left, low, right = box
    return (right - left) / (low - top)


def rules(dark: np.ndarray, least: int = 90) -> np.ndarray:
    """The straight level and upright lines in *dark*, at least *least* pixels long."""
    level = ndimage.binary_opening(dark, np.ones((1, least)))
    upright = ndimage.binary_opening(dark, np.ones((least, 1)))
    return ndimage.binary_dilation(level | upright, np.ones((3, 3)))


def _pieces(dark: np.ndarray, line: Box) -> list[Box]:
    """The parts of a line of text with wide gaps between them."""
    top, left, low, right = line
    ink = dark[top:low, left:right]
    columns = np.flatnonzero(ink.any(axis=0))
    if not len(columns):
        return []
    rows = np.flatnonzero(ink.any(axis=1))
    if rows[-1] - rows[0] < SMALLEST:  # a dash, which _dashes finds, or a crumb of a drawing
        return []
    gap = 1.4 * GAP * (rows[-1] - rows[0] + 1)  # of the ink's height, less than a line's
    wide = np.flatnonzero(np.diff(columns) > gap)
    starts, ends = [columns[0], *columns[wide + 1]], [*columns[wide], columns[-1]]
    return [(top, max(0, left + int(start) - 6), low, min(dark.shape[1], left + int(end) + 7))
            for start, end in zip(starts, ends, strict=True)]  # fmt: skip


def _without_note(text: str, dark: np.ndarray, box: Box) -> tuple[str, str]:
    """*text* and the letters raised after it, which point to a footnote: 14 and e, not 14e."""
    top, left, low, right = box
    parts, count = ndimage.label(dark[top:low, left:right], np.ones((3, 3)))
    glyphs = sorted((s for s in ndimage.find_objects(parts) if s[0].stop - s[0].start > 4),
                    key=lambda s: s[1].start)  # fmt: skip
    if count < 2 or len(glyphs) < 2:
        return text, ""
    first, foot = min(g[0].start for g in glyphs), max(g[0].stop for g in glyphs)
    end = len(text)
    for down, _ in reversed(glyphs[1:]):
        while text[:end][-1:] in (" ", ","):  # their glyphs are too small to be among these
            end -= 1
        if down.stop > first + 0.66 * (foot - first) or not text[:end][-1:].islower():
            break
        end -= 1
    kept, note = text[:end].rstrip(" ,"), text[end:].strip(" ,")
    return (kept, note) if kept and note else (text, "")


def _dashes(dark: np.ndarray, spots: list[Box]) -> list[Run]:
    """The dashes that stand alone, for *no value*: too little for the finder."""
    left_over = dark.copy()
    for top, left, low, right in spots:
        left_over[top:low, left:right] = False
    parts, _ = ndimage.label(left_over, np.ones((3, 3)))
    found = []
    for down, across in ndimage.find_objects(parts):
        tall, long = down.stop - down.start, across.stop - across.start
        if not (2 <= tall <= 6 and 7 <= long <= 40 and long >= 2 * tall):
            continue
        around = dark[max(0, down.start - 16) : down.stop + 16,
                      max(0, across.start - 24) : across.stop + 24]  # fmt: skip
        if around.sum() <= tall * long:
            found.append(Run("-", (down.start - 12, across.start, down.stop + 12, across.stop),
                             "", DASH))  # fmt: skip
    return found
