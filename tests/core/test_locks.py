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

"""Locks between programs."""

import subprocess
import sys

import pytest

from chemsuite.core.locks import FileLock, free, lock_for


@pytest.fixture(autouse=True)
def own_folder(tmp_path, monkeypatch):
    monkeypatch.setenv("CHEMSUITE_LOCK_DIR", str(tmp_path / "locks"))


def test_one_holder_at_a_time_even_in_one_program(tmp_path) -> None:
    first, second = FileLock(tmp_path / "a.lock"), FileLock(tmp_path / "a.lock")
    assert first.acquire() and first.acquire() and not second.acquire()
    first.release()
    assert second.acquire()
    second.release()


def test_a_file_is_the_same_one_however_it_is_named(tmp_path) -> None:
    (tmp_path / "sub").mkdir()
    lock = lock_for(tmp_path / "a.cspx")
    assert lock.acquire()
    assert not free(tmp_path / "sub" / ".." / "a.cspx") and free(tmp_path / "b.cspx")
    lock.release()
    assert free(tmp_path / "a.cspx") and not (tmp_path / "a.cspx").exists()


def test_a_program_that_dies_lets_go(tmp_path) -> None:
    code = (
        "import sys, time\nfrom pathlib import Path\n"
        "from chemsuite.core.locks import lock_for\n"
        "lock = lock_for(Path(sys.argv[1]))\nprint(lock.acquire(), flush=True)\ntime.sleep(60)"
    )
    path = tmp_path / "a.cspx"
    process = subprocess.Popen([sys.executable, "-c", code, str(path)], stdout=subprocess.PIPE)
    try:
        assert process.stdout is not None
        assert process.stdout.readline().strip() == b"True"
        assert not free(path)
    finally:
        process.kill()
        process.communicate()
    assert free(path)


def test_locks_never_lie_with_the_logs(tmp_path, monkeypatch) -> None:
    """The log folder may be a shared one, and the folder holds passwords."""
    from chemsuite.core.locks import lock_folder

    monkeypatch.delenv("CHEMSUITE_LOCK_DIR")
    monkeypatch.setenv("CHEMSUITE_LOG_DIR", str(tmp_path / "shared" / "logs"))
    assert not lock_folder().is_relative_to(tmp_path / "shared")
    assert "chemsuite" in lock_folder().parts
