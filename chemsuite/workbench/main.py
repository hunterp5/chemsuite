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
"""``chemsuite-viewer [files…]``: the standalone Macromolecule Viewer.

Session files (``.cspx``) open each in a window of their own; structure files open together in
one. With no file, one empty window.
"""

from __future__ import annotations

import sys
from collections.abc import Sequence
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv if argv is None else argv)
    from chemsuite.app.shell.startup import VIEWER_APP, boot, run

    app, runner = boot(argv, app_id=VIEWER_APP, log_name="viewer")
    paths = [arg for arg in argv[1:] if not arg.startswith("-")]
    return run(app, runner, lambda: show(runner, paths))


def show(runner, paths: Sequence[str | Path] = ()) -> None:
    """The first window, opening *paths* (session files in windows of their own)."""
    from .window import new_window

    first = new_window(runner)
    if paths:
        first.open_paths(paths)


if __name__ == "__main__":
    sys.exit(main())
