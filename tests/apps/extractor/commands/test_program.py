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

"""extractor as a program: opening, saving, and ending."""

from __future__ import annotations

import subprocess
import sys
import time

import pytest

from chemsuite.ui.shell.settings_hub import settings_hub
from chemsuite.ui.widgets.dialogs import ask
from tests.gui import gui

pytestmark = gui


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


def test_an_article_opens_is_saved_and_reopens(host, qtbot, article, tmp_path) -> None:
    from chemsuite.apps.extractor.commands import files

    window = host.program.window
    panel = window.panel
    assert panel.pages.currentIndex() == 0 and window.windowTitle() == "Extractor — Untitled"
    assert opened(host, qtbot, article) == "Opened article.pdf"
    assert panel.pages.currentIndex() == 1 and window.windowTitle() == "Extractor — article.pdf"
    assert files.write(host, tmp_path / "kept")
    assert window.windowTitle() == "Extractor — kept.csxt"
    article.unlink()
    assert files.new(host)
    assert host.document.source is None and panel.pages.currentIndex() == 0
    opened(host, qtbot, tmp_path / "kept.csxt")
    assert host.document.source.name == "article.pdf"
    assert host.document.file.path == tmp_path / "kept.csxt"
    recent = settings_hub().settings.files
    assert recent.extractor_recent == [str(tmp_path / "kept.csxt"), str(article)]
    assert not recent.recent and not recent.viewer_recent


def test_a_file_it_cannot_read_leaves_what_is_open(host, qtbot, patent, tmp_path) -> None:
    opened(host, qtbot, patent)
    junk = tmp_path / "junk.pdf"
    junk.write_bytes(b"not one")
    assert "neither a PDF" in opened(host, qtbot, junk)
    assert host.document.source.name == patent.name
    assert host.program.jobs.failure_box is None


def test_two_windows_cannot_open_one_file(host, new_host, qtbot, article, tmp_path) -> None:
    from chemsuite.apps.extractor.commands import files

    opened(host, qtbot, article)
    assert files.write(host, tmp_path / "a.csxt")
    other = new_host()
    assert "another window" in opened(other, qtbot, tmp_path / "a.csxt")
    opened(other, qtbot, article)
    assert not files.write(other, tmp_path / "a.csxt")
    assert files.write(other, tmp_path / "b.csxt")


def test_leaving_asks_about_running_jobs(host, qtbot, monkeypatch) -> None:
    from chemsuite.apps.extractor.commands import files

    def read(job) -> None:
        while True:  # until it is canceled
            job.cancel_token.raise_if_canceled()
            time.sleep(0.01)

    job = host.program.run("Reading…", read, lambda _r: None)
    answers = [False, True]
    monkeypatch.setattr(ask, "confirm", lambda *a, **k: answers.pop(0))
    assert not files.new(host) and job in host.program.runner.active_jobs
    assert files.new(host)
    qtbot.waitUntil(lambda: not host.program.runner.active_jobs, timeout=10_000)


def test_settings_and_the_log_are_its_own(host) -> None:
    from chemsuite.core.suite import EXTRACTOR
    from chemsuite.ui.shell.log_window import show_log

    bar = host.program.window.panel.menu_bar
    menus = [a.text() for a in bar.actions()]
    assert menus[0] == "File" and menus[-2:] == ["Settings", "Help"]
    if bar.isNativeMenuBar():  # macOS, on the screen
        assert "Window" in menus
    else:
        assert bar.cornerWidget() is not None and bar.cornerWidget().isVisible()
    dialog = host.program.open_settings()
    assert dialog.stack.count() == len(EXTRACTOR.settings)
    dialog.reject()
    log = show_log(host.program.runner)
    assert log.windowTitle() == "Extractor Log"
    log.close()


PROGRAM = """
import sys
from PySide6.QtCore import QTimer
from chemsuite.apps.extractor import main as program
from chemsuite.core.suite import EXTRACTOR
from chemsuite.ui.widgets.program import run

def start(runner, files):
    window = program.start(runner, files)
    ticks = []
    def look():
        ticks.append(1)
        done = window.panel.document.source is not None
        if done or len(ticks) > 100:
            print(window.windowTitle() if done else "timed out", runner.origin, flush=True)
            timer.stop()
            window.close()
    timer = QTimer(window)
    timer.timeout.connect(look)
    timer.start(100)
    return window

if __name__ == "__main__":
    sys.exit(run(sys.argv, EXTRACTOR, start))
"""


def test_the_program_opens_a_file_and_ends_with_its_window(tmp_path, monkeypatch, article) -> None:
    script = tmp_path / "program.py"
    script.write_text(PROGRAM, encoding="utf-8")
    monkeypatch.setenv("CHEMSUITE_LOG_DIR", str(tmp_path / "logs"))
    found = subprocess.run([sys.executable, str(script), str(article)],
                           capture_output=True, text=True, timeout=90)  # fmt: skip
    assert found.stdout.strip() == "Extractor — article.pdf extractor", found.stdout + found.stderr
    assert found.returncode == 0, found.stderr
    assert (tmp_path / "logs" / "chemsuite-extractor.log").is_file()
