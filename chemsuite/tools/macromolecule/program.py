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

"""``chemsuite-viewer [files…]``: the Protein Viewer as a program of its own.

Worker processes import this module again, so nothing heavy is imported at its top.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from chemsuite.app.shell.jobs import JobRunner
    from chemsuite.macromolecule.ui.program import ProgramWindow

    from .viewer_host import ViewerHost


def start(runner: JobRunner, files: list[Path]) -> ProgramWindow:
    """The viewer's window, with *files* opening in it."""
    from . import session_files
    from .viewer_host import ViewerHost

    host = ViewerHost(runner)
    window = host.open()
    say_what_the_bridge_cannot(host)
    if files:
        session_files.open_files(host, [str(path) for path in files])
    return window


def say_what_the_bridge_cannot(host: ViewerHost) -> None:
    """A command that needed the table and found none ends with a line at the viewer's foot, not
    with a crash report: every command and job ends here when nothing else catches it."""
    from .link import BridgeError

    before = sys.excepthook

    def hook(kind, error, trace) -> None:
        if isinstance(error, BridgeError):
            host.show_message(str(error))
        else:
            before(kind, error, trace)

    sys.excepthook = hook


def main(argv: list[str] | None = None) -> int:
    from chemsuite.macromolecule.ui.program import run

    return run(list(sys.argv if argv is None else argv), start)


if __name__ == "__main__":
    sys.exit(main())
