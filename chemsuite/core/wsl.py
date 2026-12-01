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
"""How a path looks to Windows and how it looks inside WSL.

Two programs chemsuite can run live in a Linux environment inside WSL (OpenMM's interpreter and
REINVENT's), so paths cross that boundary in both directions:

- :func:`linux_path` turns what Browse… gives for a file *inside* WSL
  (``\\\\wsl.localhost\\Ubuntu\\home\\…``) back into the Linux path WSL itself uses. That is the
  direction a configured interpreter path needs.
- :func:`windows_to_wsl` turns one of chemsuite's *own* files (``C:\\Users\\…``) into the
  ``/mnt/c/Users/…`` that a program inside WSL must open to read it. That is the direction a
  config file chemsuite writes needs, since the program reading it is on the other side.

Both are pure string work: no path is resolved and nothing on disk is touched, so they are safe
to call for a file that does not exist yet.
"""

from __future__ import annotations

import re
from pathlib import Path

#: ``\\wsl.localhost\<distribution>\`` and the older ``\\wsl$\<distribution>\``
_SHARES = ("//wsl.localhost/", "//wsl$/")
#: a drive letter and the rest of the path, as ``C:`` or ``C:/Users/…``
_DRIVE = re.compile(r"^([A-Za-z]):(?:/(.*))?$")


def linux_path(path: str) -> str:
    """*path* as WSL sees it: Browse… gives a WSL file as ``\\\\wsl.localhost\\Ubuntu\\home\\…``
    (or ``\\\\wsl$\\…``), which ``wsl.exe -e`` cannot run, so the share and distribution are
    dropped (``/home/…``). Anything else is returned as it is."""
    unc = path.replace("\\", "/")
    for share in _SHARES:
        if unc.lower().startswith(share):
            rest = unc[len(share) :].split("/", 1)
            return "/" + rest[1] if len(rest) == 2 else path
    return path


def windows_to_wsl(path: Path | str) -> str:
    """One of chemsuite's own files as a program inside WSL must open it.

    ``C:\\Users\\me\\run.toml`` becomes ``/mnt/c/Users/me/run.toml``; a path already inside WSL
    (``\\\\wsl.localhost\\Ubuntu\\home\\me``) becomes its Linux path; a path that is already a
    Linux one is returned unchanged, so this is a no-op on Linux and macOS.

    A path on something WSL does not mount by itself, such as ``\\\\server\\share``, is returned
    with its separators turned round and nothing else: it is not a path the program can open, and
    the caller reports that rather than guessing a mount point.
    """
    posix = str(path).replace("\\", "/")
    for share in _SHARES:
        if posix.lower().startswith(share):
            return linux_path(str(path))
    found = _DRIVE.match(posix)
    if found is None:
        return posix
    drive, rest = found.group(1).lower(), found.group(2) or ""
    return f"/mnt/{drive}/{rest}" if rest else f"/mnt/{drive}/"
