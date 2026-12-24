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

"""Tables in a patent's XML."""

from __future__ import annotations

from xml.etree import ElementTree as ET

from chemsuite.apps.extractor.tables.filed_tables import tables_in
from chemsuite.apps.extractor.tables.table import WHOLE


def group(widths: tuple[int, ...], *rows: tuple) -> str:
    """A tgroup; an entry is its text, (text, last column) when it spans, or None for a rule."""
    specs = "".join(f'<colspec colname="{i}" colwidth="{w}pt"/>' for i, w in enumerate(widths, 1))
    lines = ""
    for row in rows:
        lines += "<row>"
        for i, entry in enumerate(row, 1):
            text, last = entry if isinstance(entry, tuple) else (entry, i)
            lines += f'<entry namest="{i}" nameend="{last}">{text}</entry>'
        lines += "</row>"
    return f"<tgroup>{specs}<tbody>{lines}</tbody></tgroup>"


def tables(*groups: str):
    text = ET.fromstring(f"<description><table>{''.join(groups)}</table></description>")
    return tables_in(text, {"C1": 7, "C2": 8})


def test_a_number_and_its_unit_are_one_value() -> None:
    (table,) = tables(
        group((300,), ("TABLE 1",), ("",)),
        group(
            (60, 120, 120), ("Com-", "CMV", "VZV"), ("pound", "(IC<sub>50</sub>)", ""), ("", "", "")
        ),
        group((60, 60, 60, 60, 60), ("1", "53", "nM", "&gt;10", "μM"), ("2", "9", "nM", "", "")),
    )
    assert table.title == "TABLE 1" and table.columns == ("Compound", "CMV (IC50)", "VZV")
    assert [[cell.text for cell in row.cells] for row in table.rows] == [
        ["1", "53 nM", ">10 μM"],
        ["2", "9 nM", ""],
    ]


def test_drawings_and_a_scaffold() -> None:
    (table,) = tables(
        group((300,), ("TABLE 2",), ('<chemistry id="C1"/>',)),
        group(
            (60, 60, 180),
            ("Ex. N°", "R<sup>1</sup>", "Z"),
            ("", "", ""),
            ("II.1", "Cl", '<chemistry id="C2"/>'),
            ("II.2", "Br<sup>a</sup>", ""),
        ),
    )
    assert table.over == ((7, WHOLE),) and table.columns == ("Ex. N°", "R¹", "Z")
    assert table.rows[0].cells[2].drawn == ((8, WHOLE),)
    assert [row.cells[1].text for row in table.rows] == ["Cl", "Br"]  # the note is left out


def test_no_header_but_named_rows() -> None:
    (table,) = tables(
        group(
            (200, 100), ('<chemistry id="C1"/>', "Example 1"), ('<chemistry id="C2"/>', "Example 2")
        )
    )
    assert [row.label for row in table.rows] == ["1", "2"]


def test_two_halves_side_by_side() -> None:
    found = tables(
        group(
            (50, 50, 50, 50),
            ("Compound", "IC50", "Compound", "IC50"),
            ("",) * 4,
            ("1", "5", "3", "7"),
            ("2", "6", "4", "8"),
        )
    )
    assert [[row.label for row in table.rows] for table in found] == [["1", "2"], ["3", "4"]]


def test_a_table_of_no_compounds() -> None:
    assert tables(group((50, 50), ("Time (min)", "% A"), ("", ""), ("0", "95"), ("1.1", "5"))) == []
