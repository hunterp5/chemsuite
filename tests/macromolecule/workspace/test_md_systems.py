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

"""The solvated systems a document keeps: their records, saved and read back."""

from __future__ import annotations

import pytest

from chemsuite.core.assets import AssetStore
from chemsuite.macromolecule.workspace.md_systems import (
    BUILD,
    BUILDING,
    FAILED,
    READY,
    MdSystemRecord,
    MdSystems,
)
from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

from .test_session import _add


def _record(tmp_path, key: str = "s1", protein: str = "1ATP", **kwargs) -> MdSystemRecord:
    return MdSystemRecord(key, protein, str(tmp_path / key), **kwargs)


def test_a_record_round_trips_every_field(tmp_path) -> None:
    record = _record(tmp_path, status=READY, spec={"solvation": {"padding": 12.0}},
                     built={"complex_atoms": 5}, source="abc",
                     made="2026-12-10T09:00:00")  # fmt: skip
    assert MdSystemRecord.from_json(record.to_json()) == record
    failed = _record(tmp_path, status=FAILED, error="The worker died")
    assert MdSystemRecord.from_json(failed.to_json()) == failed


def test_a_system_saved_while_building_reads_back_as_failed(tmp_path) -> None:
    saved = _record(tmp_path).to_json()
    assert saved["status"] == BUILDING
    assert MdSystemRecord.from_json(saved).status == FAILED
    assert MdSystemRecord.from_json({**saved, "status": "odd"}).status == FAILED
    with pytest.raises(ValueError, match="its folder"):
        MdSystemRecord.from_json({"key": "k", "protein": "P"})


def test_ready_needs_its_files_here(tmp_path) -> None:
    record = _record(tmp_path, status=READY)
    assert record.missing and not record.ready
    (tmp_path / "s1").mkdir()
    (tmp_path / "s1" / BUILD).write_text("{}", encoding="utf-8")
    assert record.ready and not _record(tmp_path, status=FAILED).ready


def test_systems_are_kept_changed_and_forgotten_and_damaged_ones_left_out(tmp_path) -> None:
    systems = MdSystems()
    seen: list[str] = []
    systems.changed.connect(seen.append)
    record = systems.add(_record(tmp_path))
    with pytest.raises(ValueError, match="built system"):
        systems.add(record)
    assert systems.put(record.ended_as(READY, built={"complex_atoms": 5}))
    assert systems.of("1ATP")[0].status == READY and systems.of("2XYZ") == ()
    assert systems.forget(record.key) and seen == ["s1"] * 3
    systems.load([{"key": "x"}, "nonsense", _record(tmp_path, "s2").to_json()])
    assert [s.key for s in systems] == ["s2"]


def test_the_workspace_saves_systems_of_proteins_still_here(tmp_path) -> None:
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store)
    workspace.md_systems.add(_record(tmp_path, status=READY))
    workspace.md_systems.add(_record(tmp_path, "gone", "GONE", status=READY))
    assert workspace.revision == 2
    saved = workspace.capture()
    assert [s["key"] for s in saved["md_systems"]] == ["s1"]
    reopened = MacromoleculeWorkspace(store, saved)
    assert [s.status for s in reopened.md_systems] == [READY] and reopened.revision == 0
    # a session file's systems join those here, unless their key is taken; replacing the
    # session takes its systems instead
    other = MacromoleculeWorkspace(store)
    other.md_systems.add(_record(tmp_path, "s0", status=READY))
    other.take(saved, replace=False)
    assert [s.key for s in other.md_systems] == ["s0", "s1"]
    other.take(saved, replace=True)
    assert [s.key for s in other.md_systems] == ["s1"]
