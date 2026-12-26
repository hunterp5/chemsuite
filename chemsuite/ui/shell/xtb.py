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
"""Which xtb this program runs, for a pane that has no ``ToolContext`` to ask
(``docs/QM_PLAN.md`` X4b).

A tool reaches its xtb through its context — ``apps.viewer.commands.qm.strain.program`` and
``apps.table.tools.strain.dialog.program`` both do, over ``ctx.cache_folder`` — but the two
torsion panes are below the layer a context lives in, and a pane's Scan with GFN2 needs the same
binary from the same place. The folder is this program's own cache either way, so all four callers
end up at the same copy.

Nothing here starts a process: :func:`program` only says which xtb would run, and raises
:class:`~chemsuite.chem.qm.errors.NotInstalled` when there is none, so a pane can hide the offer
rather than make it and fail.
"""

from __future__ import annotations

from pathlib import Path

from chemsuite.chem.qm import config, install
from chemsuite.chem.qm.program import Program

from .settings_hub import cache_folder, settings_hub

__all__ = ["folder", "program"]


def folder() -> Path:
    """Where a downloaded xtb is unpacked: the folder Settings ▸ External downloads into and the
    two strain tools look in."""
    return cache_folder() / install.RELEASE


def program(threads: int = 1) -> Program:
    """The xtb to run: the path set in Settings, chemsuite's downloaded copy, or one on ``PATH``.

    **One thread by default**, as every GFN2 number in chemsuite is taken at one: a count that
    varies by machine is a number that varies by machine (``docs/qm/x0-review.md`` gate 4), and
    a pane's curve is meant to be the one the Strain column and the benchmark give.
    """
    return config.program(settings_hub().settings, folder(), threads=threads)
