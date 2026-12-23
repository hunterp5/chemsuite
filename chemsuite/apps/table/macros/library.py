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
"""The user's saved macros: one ``.json`` file each in a folder, named by an id that stays when the
macro is renamed (a shortcut is kept by it)."""

from __future__ import annotations

import logging
import os
import tempfile
import uuid
from pathlib import Path

from chemsuite.chem.io.formats import atomic_write

from .files import without_folders
from .model import MAX_BYTES, Macro, MacroError

log = logging.getLogger(__name__)
SUFFIX = ".json"
#: a macro in a file of its own, to give to others
SHARED = ".csmacro"


def _read(path: Path) -> Macro:
    if path.stat().st_size > MAX_BYTES:
        raise MacroError("The file is too large to be a macro.")
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        raise MacroError("The file is not a macro.") from None
    return Macro.from_json(text)


def read_shared(path: Path) -> Macro:
    """The macro in someone's file, which keeps no path of theirs: a step that reads or writes a
    file asks which. Raises :class:`MacroError` for anything else."""
    return without_folders(_read(path))


def write_shared(path: Path, macro: Macro) -> None:
    """*macro* as a file to give to others, without the folders its files are in."""
    with atomic_write(path, encoding="utf-8", newline="\n") as file:
        file.write(without_folders(macro).to_json())


class Library:
    def __init__(self, folder: Path) -> None:
        self.folder = folder

    def macros(self) -> dict[str, Macro]:
        """``{id: macro}`` by name. A file that cannot be read is left out and left alone."""
        found: dict[str, Macro] = {}
        for path in sorted(self.folder.glob(f"*{SUFFIX}")):
            try:
                found[path.stem] = _read(path)
            except (OSError, ValueError) as err:
                log.warning("skipped the macro %s: %s", path.name, err)
        return dict(sorted(found.items(), key=lambda item: item[1].name.casefold()))

    def save(self, macro: Macro, macro_id: str | None = None) -> str:
        """Write *macro* (over *macro_id*'s, if given) in one step; returns its id."""
        macro_id = macro_id or uuid.uuid4().hex[:12]
        self.folder.mkdir(parents=True, exist_ok=True)
        fd, name = tempfile.mkstemp(dir=self.folder, prefix=".", suffix=".tmp")
        try:
            with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as file:
                file.write(macro.to_json())
            os.replace(name, self._path(macro_id))
        finally:  # nothing is left behind if it failed
            Path(name).unlink(missing_ok=True)
        return macro_id

    def delete(self, macro_id: str) -> None:
        self._path(macro_id).unlink(missing_ok=True)

    def _path(self, macro_id: str) -> Path:
        return self.folder / f"{macro_id}{SUFFIX}"
