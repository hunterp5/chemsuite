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
"""The files a macro's steps read and write.

Which settings are files follows from the settings themselves and is never read from the macro: a
file from someone else cannot leave out that a step writes somewhere. A path with no folder is one
to ask for each time, which is what a shared macro has in place of the sender's folders.
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from dataclasses import dataclass, replace
from pathlib import Path, PureWindowsPath
from typing import Any

from .model import Macro, Step

APPEND = "file.append"
MERGE = "file.merge"
EXPORT = "file.export"
FILE_KINDS = (APPEND, MERGE, EXPORT)
#: the steps whose file is written, not read
_WRITES = (EXPORT, "tool.export_conformers")
#: the settings that hold a path
_PATHS = ("file", "library")
#: what a setting that may also name a column puts before a path (``tools/shared/library.py``)
MARK = "\x00file"


def _path_in(key: str, value: Any) -> str | None:
    if not isinstance(value, str):
        return None
    if value.startswith(MARK):
        return value[len(MARK) :]
    return value if key in _PATHS else None


def files_of(step: Step) -> dict[str, str]:
    """``{setting: path}`` for the files *step* uses."""
    found = {key: _path_in(key, value) for key, value in step.settings.items()}
    return {key: path for key, path in found.items() if path is not None}


def writes(step: Step) -> bool:
    return step.kind in _WRITES


def file_name(path: str) -> str:
    """*path* without its folders, written on any system."""
    return PureWindowsPath(path).name


def with_files(step: Step, paths: Mapping[str, str]) -> Step:
    settings = dict(step.settings)
    for key, path in paths.items():
        marked = str(settings[key]).startswith(MARK)
        settings[key] = f"{MARK}{path}" if marked else path
    return replace(step, settings=settings)


@dataclass(frozen=True)
class FileQuestion:
    """A file to settle before a macro runs: *path* is the recorded one, or only its name."""

    step: int
    key: str
    title: str
    path: str
    writes: bool

    @property
    def suffix(self) -> str:
        """The type a written file must have ("" for a file that is read)."""
        return Path(self.path).suffix.lower() if self.writes else ""

    def problem(self, path: str) -> str:
        """Why *path* will not do ("" when it will); replacing a file is asked separately."""
        name = file_name(path)
        if not name or not Path(path).is_absolute():
            return f"Choose a file for {self.title}."
        if not self.writes:
            return "" if Path(path).is_file() else f"{name} was not found."
        if Path(path).is_dir() or not Path(path).parent.is_dir():
            return f"There is no folder to write {name} in."
        if Path(path).suffix.lower() != self.suffix:
            return f"{self.title} needs a name ending in {self.suffix}."
        return ""


def questions(macro: Macro) -> list[FileQuestion]:
    """The files that must be chosen, or agreed to be replaced, before *macro* runs. One that an
    earlier step writes is neither missing nor in the way."""
    found = []
    written: set[Path] = set()
    for at, step in enumerate(macro.steps):
        if not step.enabled:
            continue
        for key, path in files_of(step).items():
            question = FileQuestion(at, key, step.title, path, writes(step))
            unsettled = question.problem(path) or (question.writes and Path(path).exists())
            if unsettled and Path(path) not in written:
                found.append(question)
            if question.writes:
                written.add(Path(path))
    return found


def answered(macro: Macro, answers: Mapping[tuple[int, str], str]) -> Macro:
    """*macro* with the paths chosen, ``{(step, setting): path}``."""
    steps = list(macro.steps)
    for (at, key), path in answers.items():
        steps[at] = with_files(steps[at], {key: path})
    return replace(macro, steps=tuple(steps))


def without_folders(macro: Macro) -> Macro:
    """*macro* with only the names of its files, so each is asked for: what is shared, and what is
    taken from someone else."""
    return replace(macro, steps=tuple(_bare(step) for step in macro.steps))


def _bare(step: Step) -> Step:
    return with_files(step, {key: file_name(path) for key, path in files_of(step).items()})


def written_by(step: Step) -> Iterator[Path]:
    if writes(step):
        yield from (Path(path) for path in files_of(step).values())


__all__ = [
    "APPEND",
    "EXPORT",
    "FILE_KINDS",
    "MARK",
    "MERGE",
    "FileQuestion",
    "answered",
    "file_name",
    "files_of",
    "questions",
    "with_files",
    "without_folders",
    "writes",
    "written_by",
]
