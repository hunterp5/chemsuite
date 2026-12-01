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
"""Translating paths across the WSL boundary, in both directions."""

from __future__ import annotations

from pathlib import PurePosixPath

from chemsuite.core.wsl import linux_path, windows_to_wsl


class TestLinuxPath:
    """A file picked inside WSL, as WSL itself names it."""

    def test_the_wsl_share_and_distribution_are_dropped(self) -> None:
        assert linux_path(r"\\wsl.localhost\Ubuntu\home\hp\py") == "/home/hp/py"

    def test_the_older_share_spelling_works_too(self) -> None:
        assert linux_path(r"\\wsl$\Ubuntu\opt\py") == "/opt/py"

    def test_the_share_name_is_matched_whatever_its_case(self) -> None:
        assert linux_path(r"\\WSL.LocalHost\Ubuntu\home\hp") == "/home/hp"

    def test_a_path_that_is_not_a_wsl_share_is_left_alone(self) -> None:
        assert linux_path("/usr/bin/python3") == "/usr/bin/python3"
        assert linux_path(r"C:\Python312\python.exe") == r"C:\Python312\python.exe"

    def test_the_share_with_no_path_after_it_is_left_alone(self) -> None:
        assert linux_path(r"\\wsl$\Ubuntu") == r"\\wsl$\Ubuntu"


class TestWindowsToWsl:
    """One of chemsuite's own files, as a program inside WSL must open it."""

    def test_a_drive_becomes_a_mount(self) -> None:
        assert windows_to_wsl(r"C:\Users\me\run.toml") == "/mnt/c/Users/me/run.toml"

    def test_any_drive_letter_works_and_is_lowercased(self) -> None:
        assert windows_to_wsl(r"D:\data\priors") == "/mnt/d/data/priors"
        assert windows_to_wsl("z:/x") == "/mnt/z/x"

    def test_a_bare_drive_keeps_its_slash(self) -> None:
        assert windows_to_wsl("C:") == "/mnt/c/"
        assert windows_to_wsl("C:/") == "/mnt/c/"

    def test_a_path_already_inside_wsl_becomes_its_linux_path(self) -> None:
        assert windows_to_wsl(r"\\wsl.localhost\Ubuntu\home\hp\priors") == "/home/hp/priors"

    def test_a_posix_path_passes_through_so_it_is_a_no_op_off_windows(self) -> None:
        assert windows_to_wsl("/home/hp/reinvent/priors") == "/home/hp/reinvent/priors"
        assert windows_to_wsl(PurePosixPath("/tmp/run.toml")) == "/tmp/run.toml"

    def test_a_share_wsl_does_not_mount_is_only_turned_round(self) -> None:
        # Not something the program can open; the caller reports it rather than guess a mount.
        assert windows_to_wsl(r"\\server\share\run.toml") == "//server/share/run.toml"

    def test_a_relative_path_keeps_its_shape(self) -> None:
        assert windows_to_wsl(r"runs\today\run.toml") == "runs/today/run.toml"
