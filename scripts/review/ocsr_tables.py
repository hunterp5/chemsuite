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
"""OCR of the tables that articles print as pictures (docs/EXTRACTOR_PLAN.md, M0).

Five tables were copied out by eye, with where their columns and rows are. RapidOCR reads the page
at 300 dpi; what it finds inside a cell is joined and compared with the copy, blanks aside. A
footnote letter after a number is ignored on both sides::

    samples/ocsr/env-ocr/bin/python scripts/review/ocsr_tables.py [--dpi 300] [--cells]
"""

from __future__ import annotations

import argparse
import json
import re
import resource
import sys
import time
import unicodedata
from pathlib import Path

import numpy as np
import pypdfium2

DATA = Path(__file__).resolve().parents[2] / "samples" / "ocsr"
#: positions below are in pixels at this resolution
COPIED_AT = 110

#: article, page, columns (left, right), then rows: the height of the middle and the cells
TABLES = json.loads((DATA / "out" / "tables_by_eye.json").read_text())


def plain(text: str) -> str:
    text = unicodedata.normalize("NFKC", text)
    text = text.replace("−", "-").replace("–", "-").replace("—", "-").replace("µ", "μ")
    text = re.sub(r"\s+", "", text)
    return re.sub(r"(?<=\d)[a-h]$", "", text)


def read_page(engine, image: np.ndarray) -> list[tuple[float, float, str]]:
    found = engine(image)
    if found.boxes is None:
        return []
    return [(float(box[:, 0].mean()), float(box[:, 1].mean()), text)
            for box, text in zip(found.boxes, found.txts, strict=True)]  # fmt: skip


def joined(parts: list[tuple[float, float, str]], line: float) -> str:
    """The parts in reading order: by line, then from left to right."""
    parts = sorted(parts, key=lambda p: p[1])
    lines: list[list[tuple[float, float, str]]] = []
    for part in parts:
        if lines and part[1] - lines[-1][0][1] < line:
            lines[-1].append(part)
        else:
            lines.append([part])
    return "".join(p[2] for one in lines for p in sorted(one))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("--cells", action="store_true", help="read each cell on its own")
    args = parser.parse_args()
    from rapidocr import RapidOCR

    engine = RapidOCR(params={"Global.log_level": "error"})
    scale = args.dpi / COPIED_AT
    right = total = said_nothing = 0
    for table in TABLES:
        page = pypdfium2.PdfDocument(DATA / "journals" / f"{table['pdf']}.pdf")[table["page"] - 1]
        image = page.render(scale=args.dpi / 72).to_numpy()[..., :3]
        start = time.perf_counter()
        parts = [] if args.cells else read_page(engine, np.ascontiguousarray(image))
        good = 0
        count = 0
        wrong = []
        for block in table["blocks"]:
            for top, bottom, *cells in block["rows"]:
                for (left, end), expected in zip(block["columns"], cells, strict=True):
                    if expected is None:
                        continue
                    box = [v * scale for v in (left, end, top, bottom)]
                    if args.cells:
                        cut = image[int(box[2]) + 5 : int(box[3]) - 4,
                                    int(box[0]) + 5 : int(box[1]) - 4]  # fmt: skip
                        cell = np.pad(cut, ((20, 20), (20, 20), (0, 0)), constant_values=255)
                        here = read_page(engine, np.ascontiguousarray(cell))
                    else:
                        here = [p for p in parts if box[0] <= p[0] < box[1]
                                and box[2] <= p[1] < box[3]]  # fmt: skip
                    said = joined(here, 0.07 * args.dpi)
                    count += 1
                    said_nothing += not here
                    if plain(said) == plain(expected):
                        good += 1
                    else:
                        wrong.append(f"{cells[0]}: {expected!r} read {said!r}")
        spent = time.perf_counter() - start
        print(f"{table['pdf']} page {table['page']}: {good} of {count} cells ({spent:.1f} s)")
        for line in wrong[:14]:
            print("   ", line)
        right, total = right + good, total + count
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    peak = peak if sys.platform == "darwin" else peak * 1000
    print(f"all: {right} of {total} ({100 * right / total:.1f}%), {said_nothing} unread; "
          f"peak memory {peak:.0f} MB")  # fmt: skip


if __name__ == "__main__":
    main()
