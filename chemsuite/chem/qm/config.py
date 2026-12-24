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

"""Which xtb to run, read from Settings ▸ External, as
:mod:`chemsuite.apps.viewer.dock.gnina_config` does for gnina.

Three places are looked in, in this order, because they answer three different chemists:

1. **the path set in Settings** — someone who brought their own build, from conda-forge or their
   package manager, and means that one to be used;
2. **chemsuite's own downloaded copy** in the cache — someone who pressed Download…, and whose
   copy is the build ``docs/qm/x0-review.md`` measured;
3. **``PATH``** — someone who installed xtb into the environment chemsuite runs in, and
   ``scripts/review/qm_bench.py``, which measures whatever this machine has.

Nothing here starts a process. What the configured xtb says it is comes from
:func:`chemsuite.apps.viewer.qm.run.version`, and only Settings ▸ External and the benchmark ask.
"""

from __future__ import annotations

from pathlib import Path

from chemsuite.core.settings import Settings

from . import install
from .errors import NotInstalled
from .program import TOOL_ID, Program, configured

__all__ = ["TOOL_ID", "path_in", "program"]


def path_in(settings: Settings, text: str = "") -> str:
    """The xtb path set in Settings; *text* wins, for a Settings dialog that is still open."""
    return ((text or "").strip() or settings.tool_paths.get(TOOL_ID, "").strip()).strip()


def program(
    settings: Settings,
    cache: Path | None = None,
    text: str = "",
    *,
    threads: int = 1,
) -> Program:
    """The xtb to run, with the environment it needs.

    *cache* is the folder a download was unpacked into (the application's
    ``cache_folder(install.RELEASE)``); without one, only Settings and ``PATH`` are looked in.
    Raises :class:`~.errors.NotInstalled` when there is no xtb anywhere, so the caller can offer
    to fetch it rather than only report a failure.
    """
    chosen = path_in(settings, text)
    if chosen:
        return configured(chosen, threads=threads)
    if cache is not None:
        try:
            return install.program(cache, threads=threads)
        except NotInstalled:
            pass  # nothing downloaded yet; PATH may still have one
    return configured(threads=threads)
