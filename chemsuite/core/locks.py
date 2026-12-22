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

"""Locks between programs: held on an open file, so the system lets go of one whose holder died."""

from __future__ import annotations

import contextlib
import hashlib
import logging
import os
import sys
import time
from collections.abc import Iterator
from pathlib import Path
from typing import IO

log = logging.getLogger(__name__)

LOCK_ENV = "CHEMSUITE_LOCK_DIR"
#: how long a save waits for another program's (s)
PATIENCE = 2.0


def lock_folder() -> Path:
    """This user's own folder for locks on files that lie elsewhere, and for how the suite's
    programs find each other: never beside the log files, which may be in a shared folder."""
    override = os.environ.get(LOCK_ENV, "").strip()
    if override:
        return Path(override)
    home = Path.home()
    if sys.platform == "win32":
        base = os.environ.get("LOCALAPPDATA") or str(home / "AppData" / "Local")
        return Path(base) / "chemsuite" / "Locks"
    if sys.platform == "darwin":
        return home / "Library" / "Application Support" / "chemsuite" / "locks"
    state = os.environ.get("XDG_STATE_HOME") or str(home / ".local" / "state")
    return Path(state) / "chemsuite" / "locks"


def lock_for(path: Path) -> FileLock:
    """The lock that stands for having the file *path* open (nothing is written beside it)."""
    name = os.path.normcase(str(path.resolve()))
    return FileLock(lock_folder() / f"{hashlib.sha256(name.encode()).hexdigest()[:32]}.lock")


def free(path: Path) -> bool:
    """Whether no program has the file *path* open."""
    lock = lock_for(path)
    taken = lock.acquire()
    lock.release()
    return taken


class FileLock:
    """One holder at a time, in this program or any other."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self._file: IO[bytes] | None = None

    def acquire(self) -> bool:
        """Take it, unless another holds it. True as well where no lock can be kept (a
        read-only folder): then nothing is guarded, but nothing is refused either."""
        if self._file is not None:
            return True
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            file = open(self.path, "a+b")  # noqa: SIM115 - open for as long as it is held
        except OSError as error:
            log.warning("cannot keep a lock in %s: %s", self.path.parent, error)
            return True
        try:
            _lock(file)
        except OSError:
            file.close()
            return False
        self._file = file
        return True

    def release(self) -> None:
        if self._file is not None:
            _unlock(self._file)
            self._file.close()
            self._file = None


def _lock(file: IO[bytes]) -> None:
    if sys.platform == "win32":
        import msvcrt

        file.seek(0)
        msvcrt.locking(file.fileno(), msvcrt.LK_NBLCK, 1)
    else:
        import fcntl

        fcntl.flock(file.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)


def _unlock(file: IO[bytes]) -> None:
    if sys.platform != "win32":  # (there, closing it does)
        import fcntl

        # a worker process forked meanwhile has the file too: closing it here is not enough
        fcntl.flock(file.fileno(), fcntl.LOCK_UN)


@contextlib.contextmanager
def only_writer(path: Path) -> Iterator[None]:
    """Hold the lock beside *path* while it is read and written again, waiting a moment for
    another program that does the same."""
    lock = FileLock(path.with_name(path.name + ".lock"))
    until = time.monotonic() + PATIENCE
    while not (held := lock.acquire()) and time.monotonic() < until:
        time.sleep(0.02)
    if not held:
        log.warning("%s is being written by another program; writing it all the same", path)
    try:
        yield
    finally:
        lock.release()
