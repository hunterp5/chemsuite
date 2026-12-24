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

"""Where gnina is, read from Settings ▸ External.

Two paths, because a path to the binary is not enough to start it: ``gnina`` is the program and
``gnina_libraries`` is a folder prepended to ``LD_LIBRARY_PATH``, without which a build linked
against a conda environment's CUDA dies on a missing ``libcudnn.so.9``
(``docs/dock/g0-review.md``). Neither is looked up on ``PATH`` on Windows, where both are paths
*inside* WSL.

**Gnina is not offered on macOS**: its releases are one Linux-only CUDA file, so there is nothing
to point at and :func:`offered` is false there. Nothing here starts a process; what the configured
gnina says it is comes from :func:`chemsuite.apps.viewer.dock.gnina.version`.
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

from chemsuite.core.settings import Settings
from chemsuite.core.wsl import linux_path

from .gnina import Program

#: Settings ▸ External: the binary, and the folder of CUDA libraries it needs
BINARY_TOOL = "gnina"
LIBRARIES_TOOL = "gnina_libraries"
TOOLS = frozenset({BINARY_TOOL, LIBRARIES_TOOL})
#: Settings ▸ External ▸ WSL: the wsl.exe that runs gnina on Windows
WSL_EXE_TOOL = "wsl"


def offered(platform: str = "") -> bool:
    """Whether gnina can be configured on *platform* (this machine's by default): there is no
    macOS build, and no Windows one either — on Windows it runs inside WSL."""
    return (platform or sys.platform) != "darwin"


def _set(settings: Settings, tool_id: str, text: str = "") -> str:
    """The path set for *tool_id* (*text* wins while a dialog is open), stripped."""
    return ((text or "").strip() or settings.tool_paths.get(tool_id, "").strip()).strip()


def binary(settings: Settings, text: str = "") -> str:
    """The gnina to run, or ``""``.

    On Windows it is a path inside WSL, so Browse…'s ``\\\\wsl.localhost\\…`` is turned back into
    the Linux path and nothing on disk is checked. Elsewhere a file is taken as it stands and a
    bare name is looked up on ``PATH``.
    """
    if not offered():
        return ""
    raw = _set(settings, BINARY_TOOL, text)
    if not raw:
        return "" if sys.platform == "win32" else (shutil.which("gnina") or "")
    if sys.platform == "win32":
        return linux_path(raw)
    path = Path(raw).expanduser()
    return str(path) if path.is_file() else (shutil.which(raw) or "")


def libraries(settings: Settings, text: str = "") -> str:
    """The folder to put on ``LD_LIBRARY_PATH``, or ``""`` when gnina needs nothing added."""
    if not offered():
        return ""
    raw = _set(settings, LIBRARIES_TOOL, text)
    return linux_path(raw) if sys.platform == "win32" else raw


def launcher(settings: Settings, text: str = "") -> str:
    """The wsl.exe set in Settings (*text* wins while a dialog is open), else ``wsl.exe`` found
    on PATH."""
    return _set(settings, WSL_EXE_TOOL, text) or "wsl.exe"


def program(
    settings: Settings, binary_text: str = "", libraries_text: str = "", wsl_text: str = ""
) -> Program | None:
    """The gnina to run, or None when none is configured. Starts nothing."""
    path = binary(settings, binary_text)
    if not path:
        return None
    return Program(
        path,
        libraries(settings, libraries_text),
        through_wsl=sys.platform == "win32",
        launcher=launcher(settings, wsl_text),
    )


def ready_problem(
    settings: Settings, binary_text: str = "", libraries_text: str = "", wsl_text: str = ""
) -> str:
    """Why gnina cannot run, or ``""`` when it can be tried. Starts no process."""
    if not offered():
        return "Gnina has no macOS build: dock with Vina instead"
    if program(settings, binary_text, libraries_text, wsl_text) is None:
        return "Gnina is not set up: set its path under Settings ▸ External"
    return ""
