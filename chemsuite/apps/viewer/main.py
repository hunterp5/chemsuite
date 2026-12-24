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
    from chemsuite.ui.shell.jobs import JobRunner
    from chemsuite.ui.widgets.program import ProgramWindow

    from .commands.viewer_host import ViewerHost


def start(runner: JobRunner, files: list[Path], meet: str = "") -> ProgramWindow:
    """The viewer's window, with *files* opening in it. *meet* is what the table that started it
    calls it."""
    from .commands import session_files
    from .commands.door import Door
    from .commands.viewer_host import ViewerHost

    host = ViewerHost(runner)
    window = host.open()
    say_what_the_bridge_cannot(host)
    host.on_close.append(Door(host, meet).end)
    if files:
        session_files.open_files(host, [str(path) for path in files])
    return window


def say_what_the_bridge_cannot(host: ViewerHost) -> None:
    """A command that needed the table and found none ends with a line at the viewer's foot, not
    with a crash report: every command and job ends here when nothing else catches it."""
    from chemsuite.bridge.link import BridgeError

    before = sys.excepthook

    def hook(kind, error, trace) -> None:
        if isinstance(error, BridgeError):
            host.show_message(str(error))
        else:
            before(kind, error, trace)

    sys.excepthook = hook


def end_workers() -> None:
    """End the OpenMM workers (imported only now: not at start-up)."""
    from chemsuite.apps.viewer.simulate.runner import close_workers

    close_workers()


def main(argv: list[str] | None = None) -> int:
    from chemsuite.bridge.meeting import MEET
    from chemsuite.core.suite import VIEWER
    from chemsuite.ui.widgets.program import run

    argv = list(sys.argv if argv is None else argv)
    meet = next((a.removeprefix(MEET) for a in argv if a.startswith(MEET)), "")
    return run(argv, VIEWER, lambda runner, files: start(runner, files, meet), end_workers)


if __name__ == "__main__":
    sys.exit(main())
