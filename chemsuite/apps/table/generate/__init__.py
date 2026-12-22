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
"""Generative design: new molecules from a local REINVENT4 install.

REINVENT4 pins ``torch``, which never enters chemsuite, so it is never imported here: it runs in
its own interpreter (``Settings ▸ External``), native or inside WSL, driven by a TOML config
chemsuite writes and a CSV it reads back. Nothing of REINVENT's code is vendored, and the only
interface used is its documented command line.

What this package knows, and why it is shaped this way, was measured first:
``docs/generate/phase0.md`` records the install, the four generators that have a public prior, the
timings, and the handful of upstream defects that the code here works around.
"""

from __future__ import annotations

from .config import (
    GENERATORS,
    PRIORS_TOOL,
    PYTHON_TOOL,
    TOOLS,
    WSL_EXE_TOOL,
    WSL_TOOL,
    Generator,
    Interpreter,
    RunPaths,
    SampleOptions,
    generator_for,
    interpreter,
    native_python,
    ready_problem,
    render_toml,
    seed_problem,
    wsl_launcher,
    wsl_python,
)
from .priors import PRIORS, PriorFile, missing, prior_for, priors_folder

__all__ = [
    "GENERATORS",
    "Generator",
    "Interpreter",
    "PRIORS",
    "PRIORS_TOOL",
    "PYTHON_TOOL",
    "PriorFile",
    "RunPaths",
    "SampleOptions",
    "TOOLS",
    "WSL_EXE_TOOL",
    "WSL_TOOL",
    "generator_for",
    "interpreter",
    "missing",
    "native_python",
    "prior_for",
    "priors_folder",
    "ready_problem",
    "render_toml",
    "seed_problem",
    "wsl_launcher",
    "wsl_python",
]
