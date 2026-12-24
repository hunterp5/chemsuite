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

"""The Protein Viewer's program: the shared one (:mod:`chemsuite.ui.widgets.program`) with the
viewer's own settings, recent files and External page."""

from __future__ import annotations

from collections.abc import Callable

from chemsuite.core.settings import VIEWER_RECENT
from chemsuite.core.suite import VIEWER
from chemsuite.ui.shell.jobs import JobRunner
from chemsuite.ui.shell.settings_tools import ToolsPage
from chemsuite.ui.widgets.program import RESULT_MS, Program, ProgramWindow

__all__ = ["RESULT_MS", "ProgramWindow", "ViewerProgram"]


def _tools() -> type[ToolsPage]:
    from .external import ViewerTools

    return ViewerTools


class ViewerProgram(Program):
    def __init__(
        self, runner: JobRunner, *, current: Callable[[], object], name: Callable[[], str]
    ) -> None:
        super().__init__(runner, VIEWER, recents=VIEWER_RECENT, current=current, name=name,
                         tools=_tools)  # fmt: skip
