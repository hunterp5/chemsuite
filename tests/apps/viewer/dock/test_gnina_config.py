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
"""Where gnina is, read from Settings ▸ External. Nothing here starts gnina.

Each test says which platform it stands on: gnina runs natively on Linux, inside WSL on
Windows, and is not offered on macOS at all.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

from chemsuite.apps.viewer.dock import gnina_config as config
from chemsuite.core.external_tools import BY_ID
from chemsuite.core.settings import Settings
from chemsuite.core.suite import VIEWER


@pytest.fixture
def linux(monkeypatch):
    monkeypatch.setattr(config.sys, "platform", "linux")


@pytest.fixture
def windows(monkeypatch):
    monkeypatch.setattr(config.sys, "platform", "win32")


@pytest.fixture
def macos(monkeypatch):
    monkeypatch.setattr(config.sys, "platform", "darwin")


def settings(**paths: str) -> Settings:
    made = Settings()
    made.tool_paths.update(paths)
    return made


# -- the two entries ------------------------------------------------------------------------
def test_both_entries_are_the_viewers_and_never_offered_on_macos() -> None:
    """G2 configures two things, not a path alone: the binary and its libraries folder."""
    assert sorted(config.TOOLS) == ["gnina", "gnina_libraries"]
    assert not config.TOOLS - set(VIEWER.external)
    for tool_id in config.TOOLS:
        tool = BY_ID[tool_id]
        assert tool.offered("linux") and tool.offered("win32")
        assert not tool.offered("darwin")
    assert BY_ID["gnina_libraries"].kind == "folder"


def test_gnina_is_not_offered_on_macos(macos) -> None:
    """There is no macOS build, so nothing is read and the problem says so."""
    assert not config.offered()
    where = settings(gnina="/usr/local/bin/gnina", gnina_libraries="/opt/cuda/lib")
    assert config.binary(where) == "" and config.libraries(where) == ""
    assert config.program(where) is None
    assert "macOS" in config.ready_problem(where)


@pytest.mark.parametrize("platform", ["linux", "win32"])
def test_gnina_is_offered_where_it_has_a_build(platform) -> None:
    assert config.offered(platform)


# -- reading the paths ----------------------------------------------------------------------
def test_a_linux_path_is_taken_as_it_stands(linux, tmp_path) -> None:
    binary = tmp_path / "gnina"
    binary.write_text("")
    found = config.program(settings(gnina=str(binary), gnina_libraries="/opt/cuda/lib"))
    assert found is not None
    assert found.path == str(binary) and found.libraries == "/opt/cuda/lib"
    assert not found.through_wsl


def test_a_linux_path_that_is_not_a_file_falls_back_to_the_path(linux, monkeypatch) -> None:
    monkeypatch.setattr(config.shutil, "which", lambda name: "/usr/bin/" + name)
    assert config.binary(settings(gnina="gnina")) == "/usr/bin/gnina"
    assert config.binary(Settings()) == "/usr/bin/gnina"  # nothing set: looked up by name


def test_nothing_configured_and_nothing_on_the_path(linux, monkeypatch) -> None:
    monkeypatch.setattr(config.shutil, "which", lambda name: None)
    where = Settings()
    assert config.program(where) is None
    assert "Settings" in config.ready_problem(where)


def test_on_windows_the_paths_are_inside_wsl(windows) -> None:
    """Both are Linux paths, and Browse…'s UNC spelling is turned back into one. Nothing on
    disk is checked: the files are on the other side of the boundary."""
    where = settings(
        gnina="/usr/local/bin/gnina",
        gnina_libraries=r"\\wsl.localhost\Ubuntu\home\hp\miniconda3\envs\gnina-cuda\lib",
    )
    found = config.program(where)
    assert found is not None
    assert found.through_wsl
    assert found.path == "/usr/local/bin/gnina"
    assert found.libraries == "/home/hp/miniconda3/envs/gnina-cuda/lib"
    assert config.ready_problem(where) == ""


def test_on_windows_nothing_is_looked_up_on_the_path(windows, monkeypatch) -> None:
    """A gnina.exe on the Windows PATH would not be gnina: there is no Windows build."""
    monkeypatch.setattr(config.shutil, "which", lambda name: "C:/bin/gnina.exe")
    assert config.binary(Settings()) == ""


def test_the_configured_wsl_runs_it(windows) -> None:
    where = settings(gnina="/usr/local/bin/gnina", wsl="C:/Windows/System32/wsl.exe")
    found = config.program(where)
    assert found is not None and found.launcher == "C:/Windows/System32/wsl.exe"
    assert found.command(["--version"], Path("C:/work"))[0] == "C:/Windows/System32/wsl.exe"
    assert config.program(settings(gnina="/usr/local/bin/gnina")).launcher == "wsl.exe"


def test_a_dialogs_unsaved_text_wins(linux, tmp_path) -> None:
    """Test is pressed before OK, so what is typed is what is tried."""
    typed = tmp_path / "typed"
    typed.write_text("")
    where = settings(gnina="/saved/gnina", gnina_libraries="/saved/lib")
    found = config.program(where, str(typed), "/typed/lib")
    assert found is not None
    assert found.path == str(typed) and found.libraries == "/typed/lib"


def test_the_libraries_folder_is_optional(linux, tmp_path) -> None:
    """A build that starts without one leaves LD_LIBRARY_PATH alone."""
    binary = tmp_path / "gnina"
    binary.write_text("")
    found = config.program(settings(gnina=str(binary)))
    assert found is not None and found.libraries == ""
    assert found.environment() is None


@pytest.mark.skipif(sys.platform == "darwin", reason="gnina is not offered on macOS")
def test_this_machine_reads_its_settings_without_a_patch(tmp_path) -> None:
    """The real platform, so the fixtures above are not the only thing being tested."""
    assert config.offered()
    binary = tmp_path / "gnina"
    binary.write_text("")
    found = config.program(Settings(), str(binary))
    assert found is not None and found.through_wsl == (sys.platform == "win32")
