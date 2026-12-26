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

"""The Qt test setup (:mod:`tests.gui`) for the GUI tests in this folder, and extractors to
test."""

from __future__ import annotations

import pytest

from tests.gui import (  # noqa: F401 (fixtures pytest finds here)
    clear_clipboard,
    collect_on_the_gui_thread,
    delete_leftover_windows,
    graphics_state,
    no_held_modifiers,
    no_modal_dialogs,
    no_programs,
    private_settings,
    qapp_cls,
)


@pytest.fixture
def new_host(qtbot):
    from chemsuite.apps.extractor.commands.host import ExtractorHost
    from chemsuite.ui.shell.jobs import EXTRACTOR, JobRunner

    made = []

    def make() -> ExtractorHost:
        host = ExtractorHost(JobRunner(origin=EXTRACTOR))
        qtbot.waitExposed(host.open())
        made.append(host)
        return host

    yield make
    for host in made:
        host.program.runner.cancel_all()
        host.program.window.may_close = lambda: True
        host.program.window.close()
        host.document.close()
        host.program.runner.shutdown()


@pytest.fixture
def host(new_host):
    return new_host()


def opened(host, qtbot, path) -> str:
    """Open *path*; what the window's foot says of it."""
    from chemsuite.apps.extractor.commands import files

    host.say("")
    files.open_files(host, [str(path)])
    status = host.program.window.panel.status
    qtbot.waitUntil(lambda: path.name in status.text(), timeout=10_000)
    return status.text()
