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

"""The MD runs a document keeps: their records, saved and read back."""

from __future__ import annotations

import pytest

from chemsuite.core.assets import AssetStore
from chemsuite.macromolecule.workspace.md_runs import (
    DONE,
    FAILED,
    RUNNING,
    STOPPED,
    TRAJECTORY,
    MdRunRecord,
    MdRuns,
)
from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

from .test_session import _add


def _record(tmp_path, key: str = "20261207-101500", protein: str = "1ATP") -> MdRunRecord:
    return MdRunRecord(key, protein, str(tmp_path / key), spec={"protocol": {"produce_ps": 10000}},
                       started="2026-12-07T10:15:00")  # fmt: skip


def test_a_record_round_trips_every_field(tmp_path) -> None:
    record = MdRunRecord(
        "k1", "1ATP", str(tmp_path), DONE, {"protocol": {"produce_ps": 100.0}},
        {"result": {"phases": []}}, ("Production ran at 310 K, not 300 K",), "",
        "2026-12-07T10:15:00", "2026-12-07T10:45:00",
    )  # fmt: skip
    assert MdRunRecord.from_json(record.to_json()) == record
    failed = MdRunRecord("k2", "1ATP", str(tmp_path), FAILED, error="The worker died")
    assert MdRunRecord.from_json(failed.to_json()) == failed


def test_a_run_saved_while_running_reads_back_as_stopped(tmp_path) -> None:
    saved = _record(tmp_path).to_json()
    assert saved["status"] == RUNNING
    assert MdRunRecord.from_json(saved).status == STOPPED


def test_damaged_records_are_left_out(tmp_path) -> None:
    runs = MdRuns()
    runs.load([{"key": "x"}, "nonsense", _record(tmp_path).to_json()])
    assert [run.key for run in runs] == ["20261207-101500"]
    with pytest.raises(ValueError):
        MdRunRecord.from_json({"key": "k", "protein": "", "folder": "f"})


def test_missing_says_whether_the_frames_are_here(tmp_path) -> None:
    record = _record(tmp_path)
    assert record.missing
    record.trajectory.parent.mkdir(parents=True)
    record.trajectory.write_bytes(b"")
    assert not record.missing and record.trajectory.name == TRAJECTORY


def test_runs_are_kept_ended_and_forgotten_with_their_files_left(tmp_path) -> None:
    runs = MdRuns()
    seen: list[str] = []
    runs.changed.connect(seen.append)
    record = runs.add(_record(tmp_path))
    with pytest.raises(ValueError):
        runs.add(record)
    assert runs.put(record.ended_as(DONE, ended="2026-12-07T11:00:00"))
    assert not runs.put(runs.get(record.key))  # unchanged
    assert runs.of("1ATP")[0].status == DONE and runs.of("2XYZ") == ()
    assert runs.forget(record.key) and not runs.forget(record.key)
    assert seen == [record.key] * 3


def test_the_workspace_saves_runs_of_proteins_still_here(tmp_path) -> None:
    store = AssetStore()
    _add(store)
    workspace = MacromoleculeWorkspace(store)
    workspace.md_runs.add(_record(tmp_path))
    workspace.md_runs.add(_record(tmp_path, "gone-run", "GONE"))
    assert workspace.revision == 2
    saved = workspace.capture()
    assert [run["key"] for run in saved["md_runs"]] == ["20261207-101500"]
    reopened = MacromoleculeWorkspace(store, saved)
    assert [run.status for run in reopened.md_runs] == [STOPPED]
    assert reopened.revision == 0
