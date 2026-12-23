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

from chemsuite.apps.table.column_math.formula import bracket_names, bracketed, rename_columns
from chemsuite.apps.table.macros.columns import follow, misplaced, needed, renamed_outputs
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


def test_a_step_before_its_columns_maker_is_found() -> None:
    assert not misplaced([ONE, TWO])
    assert misplaced([TWO, ONE]) == {0: {"pKa": 1}}
    off = Step(ONE.kind, ONE.title, {}, ONE.inputs, ONE.outputs, enabled=False)
    assert misplaced([off, TWO]) == {1: {"pKa": 0}}
    convert = Step("column.convert", "C", {}, {"IC50": "any"}, ("IC50",))
    assert not misplaced([ONE, TWO, convert])  # it changes the column, and does not make it


def test_an_outputs_new_name_is_kept_beside_the_recorded_one() -> None:
    step = Step("tool.a", "A", {"name": "Score", "out": {"name": "pKa"}, "note": "x"}, {},
                ("Score (2)", "pKa"))  # fmt: skip
    assert renamed_outputs(step, step.settings) == {}
    changed = {"name": "Rank", "out": {"name": "Acid"}, "note": "y"}
    called = renamed_outputs(step, changed)
    assert called == {"Score (2)": "Rank", "pKa": "Acid"}
    assert follow(step.outputs, ["Acid", "Rank (3)"], called) == (
        {"Score (2)": "Rank (3)", "pKa": "Acid"}, set(),
    )  # fmt: skip
    kept = Step("tool.a", "A", changed, {}, step.outputs, True, called)
    assert Macro.from_json(Macro("m", (kept,)).to_json()).steps == (kept,)


def test_columns_are_followed_by_name_never_by_position() -> None:
    names, lost = follow(["R1", "R2", "R3"], ["Core", "R1 (2)", "R3 (2)"])
    assert names == {"R1": "R1 (2)", "R3": "R3 (2)"}
    assert lost == {"R2"}
    out, here = ["Structure (Standardized)", "Notes"], ["SMILES (Standardized) (2)", "Notes"]
    assert follow(out, here)[1] == {"Structure (Standardized)"}
    assert follow(out, here, None, {"Structure": "SMILES"}) == (
        dict(zip(out, here, strict=True)),
        set(),
    )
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
