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

"""Where xtb is, and how this machine has to launch it.

Modeled on :class:`chemsuite.apps.viewer.dock.gnina.Program`, with one difference: **xtb needs no
WSL.** Gnina has no Windows build at all, so on Windows chemsuite runs the Linux binary through
``wsl.exe``; xtb is built natively for Windows, macOS and Linux, so every machine runs it directly
and ``through_wsl`` is not carried over.

What it does need is two environment variables, neither of which xtb can work out for itself:

- **``XTBPATH``** is where xtb looks for its parameter files (``param_gfn2-xtb.txt`` and the
  rest). A binary that cannot find them stops at once, and a copy downloaded into chemsuite's
  cache has them nowhere xtb would think to look, so the folder is named here.
- **``OMP_NUM_THREADS``** caps the threads. Left alone, xtb takes every core on the machine,
  which is wrong twice over: chemsuite runs molecules in parallel itself, so the cores are
  already spoken for, and a thread count that changes with the machine is a number that changes
  with the machine (gate 4). One thread per calculation is the default for exactly that reason.

Nothing of xtb ships. It is downloaded on request (:mod:`.install`) or pointed at in
Settings ▸ External, as gnina, OpenMM and REINVENT are; :mod:`.config` is what looks in both.
"""

from __future__ import annotations

import os
import shutil
from dataclasses import dataclass
from pathlib import Path

from .errors import NotInstalled

#: the external-tool id xtb takes in ``core.external_tools`` and in the viewer's ``external``
#: tuple — in both since X1, as the test that holds the two together requires. Which xtb a
#: command runs is :mod:`.config`; :func:`configured` falls back to ``PATH``, which is how
#: ``scripts/review/qm_bench.py`` finds the xtb it measures.
TOOL_ID = "xtb"
#: what the binary is called where it is unpacked
BINARY = "xtb.exe" if os.name == "nt" else "xtb"
#: the folder, inside an unpacked xtb, that holds its parameter files
PARAMETERS = "share/xtb"


@dataclass(frozen=True)
class Program:
    """Where xtb is, and the environment it has to start in.

    *path* is the binary. *parameters* is the folder ``XTBPATH`` is set to; left empty, the
    layout around *path* is searched for it (:func:`beside`), which is what a download gives.
    *threads* is ``OMP_NUM_THREADS``.
    """

    path: str
    parameters: str = ""
    threads: int = 1

    def command(self, arguments: list[str]) -> list[str]:
        """The argument list to start, run in a folder of its own by :mod:`.run`."""
        return [self.path, *arguments]

    def environment(self) -> dict[str, str]:
        """This machine's environment with what xtb needs added.

        ``XTBPATH`` is only set when a parameter folder is known: a system xtb (from conda or a
        package manager) already finds its own, and overwriting that would break it.
        """
        found = dict(os.environ)
        if self.parameters:
            found["XTBPATH"] = self.parameters
        found["OMP_NUM_THREADS"] = str(max(1, self.threads))
        found["MKL_NUM_THREADS"] = str(max(1, self.threads))
        # xtb's own default stack per thread is small enough that a drug-sized molecule can
        # overflow it; it documents raising this and exits with a segmentation fault without it.
        found.setdefault("OMP_STACKSIZE", "4G")
        return found

    def with_threads(self, threads: int) -> Program:
        """The same program, allowed *threads*."""
        return Program(self.path, self.parameters, max(1, threads))


def beside(binary: Path) -> str:
    """The parameter folder belonging to *binary*, or "" when it has none of its own.

    A downloaded or conda-installed xtb sits in ``<root>/bin/xtb`` with its parameters in
    ``<root>/share/xtb``. A binary somewhere else entirely gets "", and xtb falls back on
    whatever ``XTBPATH`` the machine already sets.
    """
    root = binary.resolve().parent
    for candidate in (root.parent / PARAMETERS, root / PARAMETERS, root):
        if (candidate / "param_gfn2-xtb.txt").is_file():
            return str(candidate)
    return ""


def configured(path: str = "", *, threads: int = 1) -> Program:
    """The xtb to use: *path* when one is given, else the first ``xtb`` on ``PATH``.

    Raises :class:`~.errors.NotInstalled` when there is none, so the caller can offer to fetch
    it rather than only report a failure. The usual *path* is what
    ``chemsuite.core.external_tools.resolve("xtb", settings)`` returned, or what :mod:`.install`
    unpacked.
    """
    chosen = (path or "").strip() or shutil.which(BINARY) or ""
    if not chosen:
        raise NotInstalled("No xtb is set up yet.")
    binary = Path(chosen)
    if not binary.is_file() and shutil.which(chosen) is None:
        raise NotInstalled(f"There is no xtb at {chosen}.")
    return Program(chosen, beside(binary), threads)
