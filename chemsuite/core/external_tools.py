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

"""External programs chemsuite can use, and where to find them.

A path set in Settings (or forced by the IT policy) wins; otherwise the program is looked up on
``PATH`` under its usual name. Only programs a feature runs are listed: AiZynthFinder
(retrosynthesis), OpenMM (minimization and simulation), REINVENT (generative design), gnina
(docking with a network scoring the poses) and, on Windows, WSL for any of them running inside it.

A program is listed here **and** in the ``external`` tuple of an application in ``core.suite``, and
a test holds that the two agree: a program nothing sets up is a path the chemist can never fill in.
So a new engine's entry arrives with the feature that uses it, not before it — xtb
(``docs/QM_PLAN.md``) is written and measured in X0 and joins both lists in X1.

A program is not offered where it cannot run: :attr:`ExternalTool.platforms` names the
``sys.platform`` values it is shown on, and :func:`visible_tools` hides the rest. The WSL entries
are Windows-only; gnina has no macOS build at all (``docs/dock/g0-review.md``).
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from dataclasses import dataclass

from .settings import Settings

TEST_TIMEOUT_S = 15
#: the ``sys.platform`` values a Windows-only program is offered on, and the ones gnina is
WINDOWS = ("win32",)
NOT_MACOS = ("win32", "linux")


@dataclass(frozen=True)
class ExternalTool:
    id: str
    title: str
    help: str
    names: tuple[str, ...] = ()  # executable names looked up on PATH
    kind: str = "executable"  # "executable", "file" (e.g. a .jar or config) or "folder"
    version_args: tuple[str, ...] = ("--version",)
    #: where it is offered, as ``sys.platform`` spells it; empty means everywhere
    platforms: tuple[str, ...] = ()

    def offered(self, platform: str = "") -> bool:
        """Whether this program is shown on *platform* (this machine's by default)."""
        return not self.platforms or (platform or sys.platform) in self.platforms


TOOLS: tuple[ExternalTool, ...] = (
    ExternalTool(
        "aizynthfinder_python",
        "AiZynthFinder Python",
        "Python interpreter with AiZynthFinder installed, for retrosynthesis.",
        ("python3", "python"),
    ),
    ExternalTool(
        "aizynthfinder_config",
        "AiZynthFinder config",
        "AiZynthFinder's config.yml.",
        kind="file",
        version_args=(),
    ),
    ExternalTool(
        "openmm_python",
        "OpenMM Python",
        "Python interpreter of the OpenMM environment, for minimization and simulation.",
    ),
    ExternalTool(
        "openmm_wsl_python",
        "OpenMM Python (WSL)",
        "Python of an OpenMM environment inside WSL, as a Linux path; used when no native "
        "OpenMM Python is set.",
        kind="file",
        version_args=(),
        platforms=WINDOWS,
    ),
    ExternalTool(
        "generate_python",
        "REINVENT Python",
        "Python interpreter of the REINVENT environment, for generative design.",
        kind="file",
        version_args=(),
    ),
    ExternalTool(
        "generate_wsl_python",
        "REINVENT Python (WSL)",
        "Python of a REINVENT environment inside WSL, as a Linux path; used when no native "
        "REINVENT Python is set.",
        kind="file",
        version_args=(),
        platforms=WINDOWS,
    ),
    ExternalTool(
        "generate_priors",
        "REINVENT priors",
        "Folder holding REINVENT's prior model files; chemsuite can download them.",
        kind="folder",
        version_args=(),
    ),
    ExternalTool(
        "gnina",
        "Gnina",
        "The gnina binary, for docking with a network scoring the poses. Never bundled: on "
        "Windows it is a Linux path inside WSL, such as /usr/local/bin/gnina.",
        ("gnina",),
        kind="file",
        version_args=(),
        platforms=NOT_MACOS,
    ),
    ExternalTool(
        "gnina_libraries",
        "Gnina libraries",
        "Folder put on LD_LIBRARY_PATH before gnina starts, for a build linked against a conda "
        "environment's CUDA; leave it empty when gnina starts without one.",
        kind="folder",
        version_args=(),
        platforms=NOT_MACOS,
    ),
    ExternalTool(
        "xtb",
        "xtb",
        "Grimme's xtb binary, for GFN2-xTB ligand strain. chemsuite can download it; a build "
        "from conda-forge or a package manager works too.",
        ("xtb",),
        kind="file",
        # chemsuite asks it for its version itself, and says what it found: xtb's own --version
        # runs a whole program start-up, and the answer has to be read for a build the review
        # found broken (``docs/qm/x0-review.md``)
        version_args=(),
    ),
    ExternalTool(
        "wsl",
        "WSL",
        "wsl.exe, so Windows can run Linux-only tools.",
        ("wsl",),
        version_args=("--status",),
        platforms=WINDOWS,
    ),
)
BY_ID = {tool.id: tool for tool in TOOLS}


def visible_tools() -> list[ExternalTool]:
    return [t for t in TOOLS if t.offered()]


def resolve(tool_id: str, settings: Settings) -> str | None:
    """The configured path, else the first of the tool's names found on ``PATH``."""
    configured = settings.tool_paths.get(tool_id, "").strip()
    if configured:
        return configured
    for name in BY_ID[tool_id].names:
        found = shutil.which(name)
        if found:
            return found
    return None


def test_tool(tool_id: str, path: str) -> tuple[bool, str]:
    """Run the tool's version command (or check the file exists): ``(ok, message)``."""
    from pathlib import Path

    tool = BY_ID[tool_id]
    target = Path(path)
    if tool.kind == "folder":
        return (target.is_dir(), "Folder found." if target.is_dir() else "No such folder.")
    if not target.exists() and shutil.which(path) is None:
        return False, "No such file."
    if tool.kind == "file" or not tool.version_args:
        return True, "File found."
    try:
        done = subprocess.run(
            [path, *tool.version_args],
            capture_output=True,
            text=True,
            timeout=TEST_TIMEOUT_S,
            check=False,
        )
    except (OSError, subprocess.SubprocessError) as err:
        return False, f"Could not run it: {err}"
    output = (done.stdout or done.stderr or "").strip().splitlines()
    first = output[0][:200] if output else f"exit code {done.returncode}"
    return True, first
