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

"""What every chemsuite app does around its windows: start-up before the first one, and the
shutdown after the last.

The table app (``chemsuite``) and the standalone Macromolecule Viewer (``chemsuite-viewer``)
are separate processes over one config folder: :func:`boot` gives each its own log files and,
on Windows, its own taskbar identity; :func:`run` shows the first windows, runs the event loop
and then ends every job, worker process and external program the app started.
"""

from __future__ import annotations

import logging
import multiprocessing
import os
import platform
import sys
from collections.abc import Callable
from importlib import metadata
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from PySide6.QtWidgets import QApplication

    from .jobs import JobRunner

#: the table app's id: its taskbar group on Windows
TABLE_APP = "chemsuite.table"
#: the standalone Macromolecule Viewer's
VIEWER_APP = "chemsuite.viewer"


def boot(argv: list[str], *, app_id: str, log_name: str = "") -> tuple[QApplication, JobRunner]:
    """Start an app: logging, settings, graphics, the crash handler, the ``QApplication`` and
    the job runner. *log_name* names the app's log files ("": chemsuite's own)."""
    multiprocessing.freeze_support()  # required for the process pool in frozen builds
    from chemsuite.core.jobs.parallel import limit_app_threads

    limit_app_threads()  # before numpy and friends load: leave a core for the window
    from chemsuite.core import logbook
    from chemsuite.core.settings import Policy, SettingsStore

    logbook.set_app(log_name)
    logbook.setup_logging()  # at once, so start-up problems are logged too

    from PySide6.QtCore import QCoreApplication, qVersion
    from PySide6.QtWidgets import QApplication

    from . import graphics
    from .error_report import install_crash_handler
    from .jobs import JobRunner
    from .settings_hub import config_folder, settings_hub

    _taskbar_identity(app_id)
    # one name for both apps: they share the config folder, so their settings and recent files
    QCoreApplication.setApplicationName("chemsuite")  # before config_folder()
    QCoreApplication.setOrganizationName("chemsuite")
    mode = SettingsStore(config_folder(), Policy.load()).effective().performance.graphics
    graphics.prepare(mode)  # before the QApplication: the graphics are chosen once
    app = QApplication(argv)
    policy = settings_hub().store.policy
    log_file = logbook.setup_logging(level=logbook.level_from(policy.get("log_level")))
    audit_file = logbook.setup_audit(policy.get("audit_log"))
    install_crash_handler()
    logbook.enable_crash_trace()  # native crashes, which no exception hook sees
    log = logging.getLogger("chemsuite")
    log.info(
        "%s %s starting: Python %s, Qt %s, %s",
        app_id,
        version(),
        platform.python_version(),
        qVersion(),
        platform.platform(),
    )
    log.info("log file: %s%s", log_file, f"; audit log: {audit_file}" if audit_file else "")
    graphics.check()  # 3D views and plots read graphics.problem()
    logbook.audit("start", app=app_id, version=version())
    return app, JobRunner(app, keep_awake=True)


def run(app: QApplication, runner: JobRunner, show: Callable[[], None]) -> int:
    """Call *show* (the first windows), run until the last of the app's main windows closes,
    then stop everything.

    Everything ends with the app: jobs are cancelled, worker processes and external programs
    (Vina, the AiZynthFinder worker) are ended whatever they are doing. If a job's thread is
    stuck in a call that never looks at its cancel token, the process ends without waiting for
    it: documents and settings are always written atomically, so nothing is half-saved.
    """
    from chemsuite.core import logbook
    from chemsuite.retro.runner import close_workers

    from . import quitting

    quitting.state.with_last_window = True
    show()
    code = app.exec()
    close_workers()  # asks the warm AiZynthFinder worker to quit before it is ended
    from chemsuite.simulate.runner import close_workers as close_simulation_workers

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


def version() -> str:
    try:
        return metadata.version("chemsuite")
    except metadata.PackageNotFoundError:
        return "(development)"


def _taskbar_identity(app_id: str) -> None:
    """On Windows, group the app's windows under *app_id* on the taskbar, so the viewer and
    the table app are pinned and grouped apart instead of both as Python."""
    if sys.platform != "win32":
        return
    import ctypes

    try:
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(app_id)
    except OSError as err:  # an old or stripped-down Windows: the default grouping
        logging.getLogger("chemsuite").warning("no taskbar identity: %s", err)
