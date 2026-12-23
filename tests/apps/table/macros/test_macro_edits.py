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
"""The table edits a macro holds: read from the undo history, made again on another table."""

from __future__ import annotations

import pytest

from chemsuite.apps.table.macros import edits
from chemsuite.apps.table.macros.columns import needed
from chemsuite.apps.table.macros.model import ANY, Macro, MacroError, Step
from chemsuite.apps.table.model.table import ColourRule, Table
from chemsuite.apps.table.model.table.filters import RangeFilter
from chemsuite.apps.table.model.table.search import parse_terms, rename_columns


def a_table(number: str = "IC50", text: str = "Series") -> Table:
    table = Table.from_values({number: [10.0, 100.0, 1000.0], text: ["b", "a", "7"]})
    table.history.clear()
    return table


def last(table: Table, shown=None) -> Step | None:
    return edits.step_of(table.history.commands()[-1], table, shown)


def restyle(table: Table, name: str, **changes) -> None:
    table.set_style(name, table.column(name).style.with_(**changes))


EDITS = {
    "rename": lambda t: t.rename_column("IC50", "Potency"),
    "delete": lambda t: t.remove_columns(["Series"]),
    "delete-both": lambda t: t.remove_columns(["Series", "IC50"]),
    "duplicate": lambda t: t.duplicate_column("IC50"),
    "to-text": lambda t: t.convert_column("IC50", "text"),
    "to-number": lambda t: t.convert_column("Series", "number", force=True),
    "log10": lambda t: t.set_log10("IC50", True),
    "precision": lambda t: restyle(t, "IC50", precision=1, number_format="scientific"),
    "color": lambda t: restyle(t, "IC50", colour=ColourRule(minimum=1.5)),
    "categories": lambda t: restyle(t, "Series", colour=ColourRule(mode="categories")),
}


def state(table: Table) -> list:
    slots = table.slots_of(table.oids)
    return [
        (table.kind(n), list(table.column(n).displays(slots)), table.column(n).style)
        for n in table.column_names
    ]


@pytest.mark.parametrize("case", EDITS)
def test_an_edit_is_made_again_on_a_table_with_other_names(case) -> None:
    first = a_table()
    EDITS[case](first)
    step = last(first)
    assert step is not None
    (step,) = Macro.from_json(Macro("m", (step,)).to_json()).steps
    other = a_table("Value", "Group")
    made = edits.apply(other, step, {"IC50": "Value", "Series": "Group"})
    assert state(other) == state(first)
    assert set(made) == set(step.outputs) and all(name in other for name in made.values())
    assert len(other.history.commands()) == 1


def test_edits_of_one_table_are_no_steps() -> None:
    table = a_table()
    table.set_cells("IC50", [int(table.oids[0])], ["9"])
    assert last(table) is None
    table.move_column("IC50", 1)
    assert last(table) is None
    table.add_column("Notes")
    assert last(table) is None
    table.remove_rows(table.oids[:1])
    assert last(table) is None


def test_a_taken_name_is_numbered() -> None:
    first = a_table()
    first.rename_column("IC50", "Potency")
    other = a_table()
    other.add_column("Potency")
    assert edits.apply(other, last(first), {}) == {"Potency": "Potency (2)"}


def test_a_conversion_that_lost_nothing_is_never_forced() -> None:
    first = Table.from_values({"Series": ["1", "2"]})
    first.convert_column("Series", "text") if first.kind("Series") != "text" else None
    first.convert_column("Series", "number")
    step = last(first)
    other = a_table()
    with pytest.raises(MacroError, match="not plain numbers"):
        edits.apply(other, step, {})
    assert other.kind("Series") == "text"


def test_a_converted_column_may_be_of_any_kind_before() -> None:
    first = a_table()
    first.convert_column("Series", "number", force=True)
    convert = last(first)
    use = Step("tool.x", "Use", {}, {"Series": "number"})
    assert needed([convert, use]) == {"Series": ANY}
    delete = Step(edits.DELETE_SHOWN, "Any", {}, {"Series": ANY})
    assert needed([delete, use]) == {"Series": "number"}


def test_log10_of_a_zero_is_refused() -> None:
    first = a_table()
    first.set_log10("IC50", True)
    other = Table.from_values({"IC50": [0.0, 1.0]})
    with pytest.raises(MacroError, match="above zero"):
        edits.apply(other, last(first), {})


def test_shown_rows_are_deleted_only_under_a_filter() -> None:
    first = a_table()
    first.set_filter("f", RangeFilter("IC50", low=50.0))
    shown = first.visible_oids()
    first.remove_rows(shown)
    step = last(first, shown)
    assert step.kind == edits.DELETE_SHOWN
    other = a_table()
    with pytest.raises(MacroError, match="every row"):
        edits.apply(other, step, {})
    assert len(other) == 3
    other.set_filter("f", RangeFilter("IC50", high=50.0))
    edits.apply(other, step, {})
    assert len(other) == 2


@pytest.mark.parametrize(
    "step",
    [
        Step("column.unknown", "x", {}, {}),
        Step(edits.RENAME, "x", {"column": "IC50"}, {}),
        Step(edits.RENAME, "x", {"column": "IC50", "name": 3}, {}),
        Step(edits.PRECISION, "x", {"column": "IC50", "precision": 99, "format": "fixed"}, {}),
        Step(edits.COLOR, "x", {"column": "IC50", "color": {"mode": "rainbow"}}, {}),
        Step(edits.SORT, "x", {"keys": [["IC50"]]}, {}),
    ],
)
def test_damaged_settings_change_nothing(step) -> None:
    table = a_table()
    with pytest.raises(MacroError):
        edits.apply(table, step, {})
    assert not table.history.commands()


def test_a_search_names_its_columns_as_they_are_called_here() -> None:
    names = {"pIC50": "Mol Wt", "Series": "-Group"}
    text = 'kinase pIC50>7|<3 -Series:"a b"|c http://x'
    new = rename_columns(text, names)
    assert new == 'kinase "Mol Wt">7|<3 -"-Group":"a b"|c http://x'
    here = parse_terms(new, list(names.values()))
    there = parse_terms(text, list(names))
    for old, name in names.items():
        there = tuple(term.renamed(old, name) for term in there)
    assert here == there
    with pytest.raises(ValueError):
        rename_columns("pIC50>7", {"pIC50": 'a"b'})
