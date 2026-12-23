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
"""The files of a macro: found in its settings, asked for, and left out of what is shared."""

from __future__ import annotations

import json

import pytest

from chemsuite.apps.table.macros.files import (
    APPEND,
    EXPORT,
    MARK,
    answered,
    file_name,
    files_of,
    questions,
    without_folders,
)
from chemsuite.apps.table.macros.library import read_shared, write_shared
from chemsuite.apps.table.macros.model import MAX_BYTES, Macro, MacroError, Step


def export(path, **more) -> Step:
    return Step(EXPORT, "Export CSV", {"file": str(path), "rows": "all"}, {}, **more)


def append(path) -> Step:
    return Step(APPEND, "Append File", {"file": str(path)}, {})


def test_every_kind_of_path_is_found() -> None:
    settings = {"file": "/a/b.csv", "library": "", "r1": f"{MARK}/c/d.sdf", "r2": "Amine", "n": 3}
    assert files_of(Step("tool.x", "X", settings, {})) == {
        "file": "/a/b.csv", "library": "", "r1": "/c/d.sdf",
    }  # fmt: skip


@pytest.mark.parametrize("path", ["/Users/me/secret/b.csv", r"C:\Users\me\secret\b.csv"])
def test_a_shared_macro_carries_no_folders(tmp_path, path) -> None:
    step = Step("tool.x", "X", {"library": path, "r1": f"{MARK}{path}"}, {})
    out = tmp_path / "m.csmacro"
    write_shared(out, Macro("Mine", (step, export(path))))
    assert "secret" not in out.read_text(encoding="utf-8")
    macro = read_shared(out)
    assert files_of(macro.steps[0]) == {"library": "b.csv", "r1": "b.csv"}
    assert [(q.step, q.key) for q in questions(macro)] == [(0, "library"), (0, "r1"), (1, "file")]


def test_a_path_in_someone_elses_file_is_never_used(tmp_path) -> None:
    """Not even one a program other than chemsuite put there."""
    out = tmp_path / "m.csmacro"
    conformers = Step("tool.export_conformers", "C", {"file": "/etc/x.sdf"}, {})
    out.write_text(Macro("Theirs", (export("/etc/x.csv"), conformers)).to_json(), encoding="utf-8")
    macro = read_shared(out)
    assert [files_of(step)["file"] for step in macro.steps] == ["x.csv", "x.sdf"]
    assert len(questions(macro)) == 2


def test_only_files_that_are_not_settled_are_asked_for(tmp_path) -> None:
    here, gone, new = tmp_path / "a.csv", tmp_path / "gone.csv", tmp_path / "new.csv"
    here.write_text("ID\n1\n")
    assert not questions(Macro("m", (append(here), export(new), append(new), export(new))))
    asked = questions(Macro("m", (append(gone), export(here), export(gone, enabled=False))))
    assert [(q.step, q.writes) for q in asked] == [(0, False), (1, True)]


def test_a_chosen_file_must_fit(tmp_path) -> None:
    (question,) = questions(Macro("m", (export("out.csv"),)))
    assert not question.problem(str(tmp_path / "x.csv"))
    assert ".csv" in question.problem(str(tmp_path / "x.sdf"))
    assert "Choose" in question.problem("x.csv") and "Choose" in question.problem("")
    assert "folder" in question.problem(str(tmp_path / "none" / "x.csv"))
    macro = Macro("m", (export("out.csv"),))
    assert files_of(answered(macro, {(0, "file"): "/x/y.csv"}).steps[0]) == {"file": "/x/y.csv"}
    marked = Macro("m", (Step("tool.x", "X", {"r1": f"{MARK}a.sdf"}, {}),))
    assert answered(marked, {(0, "r1"): "/a.sdf"}).steps[0].settings == {"r1": f"{MARK}/a.sdf"}
    assert without_folders(macro) == macro and file_name("") == ""


@pytest.mark.parametrize("data", [b"", b"\xff\xfe\x00", b"[]", b" " * (MAX_BYTES + 1)])
def test_what_is_not_a_macro_is_not_read(tmp_path, data) -> None:
    path = tmp_path / "m.csmacro"
    path.write_bytes(data)
    with pytest.raises(MacroError):
        read_shared(path)
    path.write_text(json.dumps({"format": "chemsuite-macro", "version": 99}), encoding="utf-8")
    with pytest.raises(MacroError, match="newer"):
        read_shared(path)
