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
"""Plot templates as files, and what of one applies when a column is missing."""

from __future__ import annotations

import pytest

from chemsuite.apps.table.plotdata.templates import (
    MAX_BYTES,
    Template,
    TemplateFolder,
    for_columns_found,
)


def test_saved_renamed_replaced_and_deleted(tmp_path) -> None:
    folder = TemplateFolder(tmp_path / "plot_templates")
    assert folder.templates() == {}
    b = folder.save(Template("beta", {"x": "X", "axes": {"x": {"low": 1.5}}}))
    a = folder.save(Template("Alpha", {}))
    assert [t.name for t in folder.templates().values()] == ["Alpha", "beta"]
    assert folder.templates()[b].settings == {"x": "X", "axes": {"x": {"low": 1.5}}}
    assert folder.named("BETA") == b and folder.named("gamma") is None
    folder.save(Template("Gamma", {"y": "µ"}), b)
    assert folder.templates()[b] == Template("Gamma", {"y": "µ"})
    folder.delete(a)
    folder.delete(a)  # already gone, in another window
    assert list(folder.templates()) == [b]


@pytest.mark.parametrize(
    "data",
    [
        b"{",
        b"[1]",
        b"\xff\xfe",
        b'{"name": " ", "settings": {}}',
        b'{"name": "a", "settings": []}',
        b"[" * 200_000,
        b" " * (MAX_BYTES + 1),
    ],
)
def test_a_damaged_file_is_skipped_and_left_alone(tmp_path, data, caplog) -> None:
    folder = TemplateFolder(tmp_path)
    kept = folder.save(Template("Good", {}))
    (tmp_path / "bad.json").write_bytes(data)
    assert list(folder.templates()) == [kept]
    assert "bad.json" in caplog.text
    assert (tmp_path / "bad.json").read_bytes() == data


def test_what_describes_a_missing_column_stays_as_it_was() -> None:
    settings = {
        "kind": "scatter",
        "x_label": "Dose",
        "y_label": "Effect",
        "log_x": True,
        "color_range": [0, 1],
        "axes": {"x": {"low": 1}, "y": {"low": 2}},
        "references": [{"axis": "x", "low": 3}, {"axis": "y", "low": 4}],
    }
    current = {"references": [{"axis": "x", "low": 30}, {"axis": "y", "low": 40}]}
    assert for_columns_found(settings, current, set()) == settings
    assert for_columns_found(settings, current, {"x", "color"}) == {
        "kind": "scatter",
        "y_label": "Effect",
        "axes": {"y": {"low": 2}},
        "references": [{"axis": "x", "low": 30}, {"axis": "y", "low": 4}],
    }
