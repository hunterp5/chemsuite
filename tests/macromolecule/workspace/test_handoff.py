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
"""Hand-off files: rows and the structures they name, written, read back and merged."""

from __future__ import annotations

import os
import time
from dataclasses import replace

import pytest

from chemsuite.core.assets import AssetStore
from chemsuite.macromolecule.workspace import file as session_file
from chemsuite.macromolecule.workspace import handoff

from .test_session import _add


@pytest.fixture
def rows() -> handoff.Rows:
    store = AssetStore()
    asset = _add(store)
    cells = {"Protein": ["1ATP", "1ATP"], "Ligand ID": ["ATP A:1", "MG A:2"],
             "Ligand": ["C", "[Mg+2]"]}  # fmt: skip
    return handoff.Rows(cells, "Ligands of 1ATP", ("Ligand",), "Protein", (asset,))


def test_rows_come_back_with_their_structures(rows, tmp_path) -> None:
    path = tmp_path / f"x{handoff.SUFFIX}"
    handoff.write(path, rows)
    back = handoff.read(path)
    assert back.cells == rows.cells and back.label == rows.label
    assert back.structures == ("Ligand",) and back.link == "Protein" and len(back) == 2
    assert [a.id for a in back.assets] == ["1ATP"]
    assert back.assets[0].data() == rows.assets[0].data()


def test_a_session_file_is_not_a_handoff(rows, tmp_path) -> None:
    path = tmp_path / "s.cspx"
    session_file.save(path, list(rows.assets), None)
    with pytest.raises(handoff.HandoffError):
        handoff.read(path)


def test_a_structure_the_document_holds_is_reused(rows) -> None:
    store = AssetStore()
    _add(store, "Kinase")  # the same bytes as 1ATP, under another id
    held = {"Kinase": replace(store.assets["Kinase"])}
    merged = handoff.merge(rows, held, store.unique_asset_id)
    assert merged.added == () and merged.reused == ("Kinase",)
    assert merged.cells["Protein"] == ["Kinase", "Kinase"]


def test_a_clashing_id_is_renamed_in_the_rows_too(rows) -> None:
    store = AssetStore()
    _add(store, "1ATP", "1crn.cif.gz")  # another structure under the same id
    merged = handoff.merge(rows, store.assets, store.unique_asset_id)
    assert [a.id for a in merged.added] == ["1ATP-2"]
    assert merged.cells["Protein"] == ["1ATP-2", "1ATP-2"]
    assert merged.renamed == {"1ATP": "1ATP-2"}


def test_old_handoffs_are_swept(tmp_path) -> None:
    old, new, other = (tmp_path / f"a{handoff.SUFFIX}", tmp_path / "b.cspx", tmp_path / "c.txt")
    for path in (old, new, other):
        path.write_bytes(b"x")
    past = time.time() - 2 * handoff.MAX_AGE_S
    os.utime(old, (past, past))
    os.utime(other, (past, past))
    assert handoff.sweep(tmp_path) == 1
    assert not old.exists() and new.exists() and other.exists()


def test_new_paths_are_fresh_and_owned(tmp_path) -> None:
    folder = tmp_path / handoff.FOLDER
    a, b = handoff.new_path(folder), handoff.new_path(folder, session_file.SUFFIX)
    assert a != b and folder.is_dir() and b.suffix == ".cspx"
    assert handoff.owned(a, folder) and not handoff.owned(tmp_path / "x", folder)
