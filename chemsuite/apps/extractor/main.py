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

"""``chemsuite-extractor [file]``: extractor as a program of its own.

Worker processes import this module again, so nothing heavy is imported at its top.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from chemsuite.ui.shell.jobs import JobRunner
    from chemsuite.ui.widgets.program import ProgramWindow


def start(runner: JobRunner, files: list[Path]) -> ProgramWindow:
    """extractor's window, with the first of *files* opening in it."""
    from .commands.files import open_files
    from .commands.host import ExtractorHost

    host = ExtractorHost(runner)
    window = host.open()
    open_files(host, [str(path) for path in files])
    return window


def main(argv: list[str] | None = None) -> int:
    from chemsuite.core.suite import EXTRACTOR
    from chemsuite.ui.widgets.program import run

    return run(list(sys.argv if argv is None else argv), EXTRACTOR, start)


if __name__ == "__main__":
    sys.exit(main())
