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

"""Where a viewer with no table can be found: a small file each keeps while it waits for one.

The file holds the password to the viewer's socket, so it lies in a folder of this user's and is
readable by this user alone. A lock beside it is held by the viewer for as long as it lives: a file
whose lock is free was left by one that died.
"""

from __future__ import annotations

import contextlib
import json
import logging
import os
import re
import tempfile
from dataclasses import asdict, dataclass, fields
from pathlib import Path

from chemsuite.core.locks import FileLock, lock_folder

log = logging.getLogger(__name__)

_ID = re.compile(r"[0-9a-f]{8,64}")


@dataclass(frozen=True)
class Claim:
    """One waiting viewer: what it was started as, and how to come to it."""

    id: str
    address: str
    session: str = ""  # the session file it has open


def is_id(text: str) -> bool:
    return _ID.fullmatch(text) is not None


def folder() -> Path:
    return lock_folder() / "viewers"


class Waiting:
    """This viewer's own claim."""

    def __init__(self, id: str) -> None:
        self.id = id
        self._alive = FileLock(folder() / f"{id}.lock")

    @property
    def path(self) -> Path:
        return folder() / f"{self.id}.json"

    def publish(self, address: str, session: str) -> None:
        """Raises OSError."""
        folder().mkdir(mode=0o700, parents=True, exist_ok=True)
        self._alive.acquire()
        handle, temp = tempfile.mkstemp(prefix=".claim-", dir=folder())  # this user's alone
        with os.fdopen(handle, "w", encoding="utf-8") as out:
            json.dump(asdict(Claim(self.id, address, session)), out)
        os.replace(temp, self.path)

    def withdraw(self) -> None:
        with contextlib.suppress(OSError):
            self.path.unlink(missing_ok=True)

    def end(self) -> None:
        self.withdraw()
        self._alive.release()
        with contextlib.suppress(OSError):
            self._alive.path.unlink(missing_ok=True)


def waiting() -> list[Claim]:
    """Every viewer that waits for a table now; what dead ones left is cleared away."""
    found = []
    for path in sorted(folder().glob("*.json")):
        claim = _read(path)
        if claim is None:
            continue
        alive = FileLock(path.with_suffix(".lock"))
        if not alive.acquire():
            found.append(claim)
            continue
        with contextlib.suppress(OSError):
            path.unlink(missing_ok=True)
        alive.release()
        with contextlib.suppress(OSError):
            alive.path.unlink(missing_ok=True)
    return found


def _read(path: Path) -> Claim | None:
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))
        values = {f.name: raw[f.name] for f in fields(Claim)}
    except (OSError, ValueError, KeyError, TypeError):  # withdrawn just now, or damaged
        return None
    if not all(isinstance(v, str) for v in values.values()) or values["id"] != path.stem:
        return None
    return Claim(**values)
