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

"""Application entry point: ``chemsuite [files…]`` or ``python -m chemsuite.app.main``."""

from __future__ import annotations

import sys
from collections.abc import Iterable
from pathlib import Path
from typing import TYPE_CHECKING

WARMUP_DELAY_MS = 1500  # after start-up: the warm-up imports should not slow the first paint

if TYPE_CHECKING:
    from PySide6.QtWidgets import QApplication

    from .document.main_window import MainWindow
    from .shell.jobs import JobRunner


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv if argv is None else argv)
    from .shell.startup import TABLE_APP, boot

    app, runner = boot(argv, app_id=TABLE_APP)
    from PySide6.QtCore import QTimer

    from .document.main_window import MainWindow
    from .shell import warmup
    from .table.cells import StructureImages

    window = MainWindow(runner, StructureImages())
    paths = [Path(arg) for arg in argv[1:] if not arg.startswith("-")]
    QTimer.singleShot(WARMUP_DELAY_MS, warmup.start)  # once the window is up and drawn
    return run_app(app, runner, window, paths)


def run_app(
    app: QApplication, runner: JobRunner, window: MainWindow, paths: Iterable[Path] = ()
) -> int:
    """Show *window* with *paths* opened, run until the last document window closes, then stop
    everything (:func:`~chemsuite.app.shell.startup.run`)."""
    from .shell.startup import run

    def show() -> None:
        window.show()
        for path in paths:
            window.open_path(path)

    return run(app, runner, show)


if __name__ == "__main__":
    sys.exit(main())
