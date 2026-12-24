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

"""Documents made here, and networks that stand in for the real ones."""

from __future__ import annotations

import io
import zipfile
from xml.etree import ElementTree as ET

import numpy as np
from PIL import Image, ImageDraw

from chemsuite.apps.extractor.recognize.detect import Region
from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.recognize.read import Reading
from chemsuite.apps.extractor.tables.table import Cell, Row, Table
from chemsuite.chem.sketch import cdx

#: pixels in a point, at 300 dpi
POINT = 300 / 72


def zigzag(left: float, top: float, atoms: int) -> list[tuple[float, float]]:
    """A chain's places, in points, with bonds of 14.4."""
    return [(left + 12.47 * i, top + 7.2 * (i % 2)) for i in range(atoms)]


def pdf(*pages: str) -> bytes:
    """A PDF of 200 x 100 points a page, with these drawing commands on each."""
    kids = " ".join(f"{3 + 2 * i} 0 R" for i in range(len(pages)))
    bodies = ["<</Type/Catalog/Pages 2 0 R>>", f"<</Type/Pages/Kids[{kids}]/Count {len(pages)}>>"]
    for i, page in enumerate(pages):
        bodies.append(f"<</Type/Page/Parent 2 0 R/MediaBox[0 0 200 100]/Contents {4 + 2 * i} 0 R>>")
        bodies.append(f"<</Length {len(page)}>>stream\n{page}\nendstream")
    out, places = b"%PDF-1.4\n", []
    for number, body in enumerate(bodies, 1):
        places.append(len(out))
        out += f"{number} 0 obj{body}endobj\n".encode()
    table = "".join(f"{at:010} 00000 n \n" for at in places)
    size = len(bodies) + 1
    table = f"xref\n0 {size}\n0000000000 65535 f \n{table}trailer<</Size {size}/Root 1 0 R>>"
    return out + f"{table}\nstartxref\n{len(out)}\n%%EOF\n".encode()


def chemdraw(*chains: list[tuple[float, float]], waves: tuple = ()) -> bytes:
    """A ChemDraw file of carbon chains; wavy bonds join the first one's start to *waves*."""
    root = ET.Element("CDXML")
    page = ET.SubElement(root, "page", id="1")
    number = 10
    for chain in chains:
        fragment = ET.SubElement(page, "fragment", id=str(number))
        ids = []
        for x, y in chain:
            number += 1
            ids.append(str(number))
            ET.SubElement(fragment, "n", id=str(number), p=f"{x} {y}")
        for one, other in zip(ids, ids[1:], strict=False):
            number += 1
            ET.SubElement(fragment, "b", id=str(number), B=one, E=other)
        for x, y in waves if chain is chains[0] else ():
            number += 2
            ET.SubElement(fragment, "n", id=str(number), p=f"{x} {y}")
            ET.SubElement(fragment, "b", id=str(number + 1), B=ids[0], E=str(number),
                          Display="Wavy")  # fmt: skip
            number += 1
        number += 1
    return cdx.encode(root)


def drawn(*chains: list[tuple[float, float]], size: tuple[int, int] = (900, 500)) -> Image.Image:
    picture = Image.new("RGB", size, "white")
    pen = ImageDraw.Draw(picture)
    for chain in chains:
        pen.line([(x * POINT, y * POINT) for x, y in chain], fill="black", width=4)
    return picture


def patent(*drawings: tuple[Image.Image, bytes], heading: str = "") -> bytes:
    """A patent's zip with these pictures and ChemDraw files (b"" for none) in its claims, under
    *heading*."""
    held, places, files = io.BytesIO(), "", ""
    with zipfile.ZipFile(held, "w") as archive:
        for i, (picture, chemistry) in enumerate(drawings):
            name = f"US1-20261208-C{i + 1:05}"
            saved = io.BytesIO()
            picture.save(saved, "TIFF")
            archive.writestr(f"US1/{name}/{name}.TIF", saved.getvalue())
            places += f'<chemistry id="C{i}"><img file="{name}.TIF"/></chemistry>'
            if chemistry:
                archive.writestr(f"US1/{name}/{name}.CDX", chemistry)
                files += f'<us-chemistry idref="C{i}" cdx-file="{name}.CDX"/>'
        over = f"<heading>{heading}</heading>" if heading else ""
        text = f"<us-patent-grant>{files}<claims>{over}{places}</claims></us-patent-grant>"
        archive.writestr("US1/US1-20261208.XML", text)
    return held.getvalue()


def png(wide: int = 90, high: int = 60) -> bytes:
    held = io.BytesIO()
    Image.new("RGB", (wide, high), "white").save(held, "PNG")
    return held.getvalue()


ETHANOL = Reading(("C", "C", "O"), ((0.0, 0.0), (0.5, 1.0), (1.0, 0.0)),
                  ((0, 1, 1), (1, 2, 1)), "CCO", 0.9)  # fmt: skip


class Detects:
    """Finds one drawing on a page: all of its ink."""

    def __init__(self, _networks: object) -> None:
        pass

    def find(self, picture: np.ndarray) -> list[Region]:
        rows, columns = np.nonzero(picture.min(axis=2) < 100)
        if not len(rows):
            return []
        box = (int(rows.min()), int(columns.min()), int(rows.max()) + 1, int(columns.max()) + 1)
        return [Region(box, np.ones((box[2] - box[0], box[3] - box[1]), bool))]


class Reads:
    def __init__(self, _networks: object) -> None:
        pass

    def read(self, _picture: np.ndarray, _cancel: object = None) -> Reading:
        return ETHANOL


class MarksNone:
    def __init__(self, _networks: object) -> None:
        pass

    def find(self, _picture: np.ndarray, _reading: Reading) -> list:
        return []


class LettersNone:
    def __init__(self, _networks: object) -> None:
        pass

    def find(self, _picture: np.ndarray, _cancel: object = None) -> list:
        return []


def stand_in(monkeypatch) -> None:
    """Put these in place of the networks."""
    from chemsuite.apps.extractor.recognize import extract

    monkeypatch.setattr(extract, "Detector", Detects)
    monkeypatch.setattr(extract, "Reader", Reads)
    monkeypatch.setattr(extract, "Marks", MarksNone)
    monkeypatch.setattr(extract, "Letters", LettersNone)


def joinable() -> Findings:
    """An ethyl with an X on it over a table of four compounds: a whole one, two that are the
    same though one is said to be (S), and one with words for its X."""
    scaffold = Reading(("C", "C", "[X]"), ETHANOL.places, ETHANOL.bonds, "*CC", 0.9)
    rows = (("1", "Cl", "", 1.0), ("2", "F", "(S)", 1.0), ("3", "F", "", 0.5),
            ("4", "see text", "", 1.0))  # fmt: skip
    table = Table(0, "Table 1. Made here", ("Compound", "X", "Isomer", "IC50 (nM)"),
                  tuple(Row(name, (Cell(name, (0, 0, 9, 9)), Cell(text, (20, 20, 29, 29), sure),
                                   Cell(isomer), Cell("5", (20, 40, 29, 49))))
                        for name, text, isomer, sure in rows), ((0, 0),))  # fmt: skip
    ones = (Structure(0, (10, 10, 70, 100), png(), scaffold),
            Structure(0, (90, 10, 150, 100), png(), ETHANOL))  # fmt: skip
    return Findings(ones, frozenset({0, 1, 2}), (table,), frozenset({0, 1, 2}))


def fragment(label: str) -> Reading:
    """A one-atom part with an open end, as a figure draws it."""
    return Reading(("*", label), ((0.0, 0.0), (1.0, 0.0)), ((0, 1, 1),), f"*{label}", 0.9)


def figured() -> Findings:
    """A scaffold drawn over two fragments, each named by the number of the compound it makes,
    with the values of both in a table of the page: what an article draws instead of an R column."""
    scaffold = Reading(("C", "C", "*"), ETHANOL.places, ETHANOL.bonds, "*CC", 0.9)
    table = Table(0, "Table 1. Made here", ("Compound", "IC50 (nM)"),
                  (Row("1", (Cell("1", (0, 0, 9, 9)), Cell("5", (0, 20, 9, 29)))),
                   Row("2", (Cell("2", (20, 0, 29, 9)), Cell("7", (20, 20, 29, 29))))))  # fmt: skip
    ones = (Structure(0, (10, 10, 70, 100), png(), scaffold),
            Structure(0, (90, 10, 150, 100), png(), fragment("Cl"), name="1"),
            Structure(0, (90, 110, 150, 200), png(), fragment("F"), name="2"))  # fmt: skip
    return Findings(ones, frozenset({0}), (table,), frozenset({0}))
