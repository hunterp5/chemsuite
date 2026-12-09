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

import logging
import os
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
    from .shell.startup import bootstrap

    argv = list(sys.argv if argv is None else argv)
    app, runner = bootstrap(argv)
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
    """Show *window*, run until the last document window closes, then stop everything.

    Everything ends with the app: jobs are cancelled, worker processes and external programs
    (Vina, the AiZynthFinder worker) are ended whatever they are doing. If a job's thread is
    stuck in a call that never looks at its cancel token, the process ends without waiting for
    it: documents and settings are always written atomically, so nothing is half-saved.
    """
    from chemsuite.core import logbook
    from chemsuite.retro.runner import close_workers

    from .shell import quitting

    quitting.state.with_last_window = True
    window.show()
    for path in paths:
        window.open_path(path)
    code = app.exec()
    close_workers()  # asks the warm AiZynthFinder worker to quit before it is ended
    from chemsuite.macromolecule.simulate.runner import close_workers as close_simulation_workers

    close_simulation_workers()  # and the OpenMM ones (imported only now: not at start-up)
    from chemsuite.generate.runner import close_workers as close_generate_workers

    close_generate_workers()  # and REINVENT's, which would otherwise keep holding a GPU
    clean = runner.shutdown()
    logbook.audit("exit", code=code, forced=not clean)
    if clean:
        return code
    logging.getLogger("chemsuite").warning("forced exit: a job did not stop in time")
    logging.shutdown()
    os._exit(code)


if __name__ == "__main__":
    sys.exit(main())
