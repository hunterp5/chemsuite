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
"""The macro itself: its file, the columns it needs, and names in a formula."""

from __future__ import annotations

import json

import pytest

from chemsuite.apps.table.analysis.formula import bracket_names, bracketed, rename_columns
from chemsuite.apps.table.macros.columns import follow, needed
from chemsuite.apps.table.macros.model import Macro, MacroError, Step

ONE = Step("tool.a", "A", {"x": [1, None, "é"]}, {"Structure": "structure"}, ("pKa",))
TWO = Step("tool.b", "B", {}, {"pKa": "number", "IC50": "number"}, ("Score",))


def test_a_macro_reads_back_as_it_was() -> None:
    macro = Macro("Mine", (ONE, TWO))
    assert Macro.from_json(macro.to_json()) == macro


@pytest.mark.parametrize(
    "change",
    [
        {"format": "other"},
        {"version": 99},
        {"version": "1"},
        {"name": " "},
        {"steps": {}},
        {"steps": [3]},
        {"steps": [{"kind": "tool.a", "title": "A"}]},
        {"steps": [{"kind": "tool.a", "title": "A", "settings": {}, "inputs": ["x"]}]},
        {"steps": [{"kind": "tool.a", "title": "A", "settings": {}, "outputs": [1]}]},
        {"steps": [{"kind": "tool.a", "title": "A", "settings": {}, "enabled": 1}]},
    ],
)
def test_a_damaged_or_newer_file_is_refused(change) -> None:
    raw = json.loads(Macro("Mine", (ONE,)).to_json())
    with pytest.raises(MacroError):
        Macro.from_json(json.dumps(raw | change))


@pytest.mark.parametrize("text", ["", "[]", "{", "[" * 100_000])
def test_what_is_not_a_macro_is_refused(text) -> None:
    with pytest.raises(MacroError):
        Macro.from_json(text)


def test_only_columns_no_earlier_step_writes_are_needed() -> None:
    assert needed([ONE, TWO]) == {"Structure": "structure", "IC50": "number"}
    assert needed([TWO, ONE]) == {"pKa": "number", "IC50": "number", "Structure": "structure"}
    off = Step(ONE.kind, ONE.title, {}, ONE.inputs, ONE.outputs, enabled=False)
    assert needed([off, TWO]) == {"pKa": "number", "IC50": "number"}


def test_columns_are_followed_by_name_never_by_position() -> None:
    names, lost = follow(["R1", "R2", "R3"], ["Core", "R1 (2)", "R3 (2)"])
    assert names == {"R1": "R1 (2)", "R3": "R3 (2)"}
    assert lost == {"R2"}
    assert follow(["A (2)", "A (3)"], ["A", "A (2)"])[0] == {"A (2)": "A", "A (3)": "A (2)"}


def test_a_formulas_columns_are_named_and_renamed() -> None:
    columns = ["MW", "IC50 (nM)", "e"]
    text = "if(mw > 300, [ic50 (nM)], 0) & 'MW [MW]' + MW([Other]) + pi"
    exact = bracketed(text, columns)
    assert exact == "if([MW] > 300, [IC50 (nM)], 0) & 'MW [MW]' + MW([Other]) + pi"
    assert bracketed(exact, columns) == exact
    assert bracket_names(exact) == ["MW", "IC50 (nM)", "Other"]
    swapped = rename_columns("[A] + [B] + '[A]'", {"A": "B", "B": "A"})
    assert swapped == "[B] + [A] + '[A]'"
