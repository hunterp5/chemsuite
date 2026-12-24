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

"""Extract ▸ Find Structures."""

from __future__ import annotations

import pytest

from chemsuite.apps.extractor.recognize import models
from chemsuite.ui.widgets.dialogs import ask
from tests.apps.extractor import made
from tests.gui import gui

from .conftest import opened

pytestmark = gui


@pytest.fixture
def ready(monkeypatch):
    """The models are there."""
    made.stand_in(monkeypatch)
    monkeypatch.setattr(models, "missing", lambda _folder: [])


def found(host, qtbot) -> None:
    from chemsuite.apps.extractor.commands import find

    find.find(host)
    qtbot.waitUntil(lambda: bool(host.document.findings.structures), timeout=10_000)


def test_structures_are_found_shown_saved_and_reopened(
    host, qtbot, article, tmp_path, ready
) -> None:
    from chemsuite.apps.extractor.commands import files, find

    panel = host.program.window.panel
    opened(host, qtbot, article)
    found(host, qtbot)
    assert panel.status.text() == "Found 2 structures"
    assert panel.pages.currentIndex() == 2 and host.document.modified
    model = panel.review.list.found
    assert model.rowCount() == 2
    assert model.data(model.index(1)) == "Page 3\nCCO"
    assert files.write(host, tmp_path / "a.csxt") and not host.document.modified
    host.say("")
    find.find(host)  # there is nothing left to do
    qtbot.waitUntil(lambda: panel.status.text() == "Found 2 structures", timeout=10_000)
    assert not host.document.modified
    before = host.document.findings
    assert files.new(host) and panel.pages.currentIndex() == 0
    opened(host, qtbot, tmp_path / "a.csxt")
    assert host.document.findings == before and not host.document.modified
    qtbot.waitUntil(lambda: bool(panel.review.page.view.scene().items()), timeout=10_000)


def test_leaving_unsaved_structures_asks(host, qtbot, article, ready, monkeypatch) -> None:
    from chemsuite.apps.extractor.commands import files

    opened(host, qtbot, article)
    found(host, qtbot)
    answers = [ask.CANCEL, ask.DISCARD]
    monkeypatch.setattr(ask, "save_changes", lambda *_a: answers.pop(0))
    assert not files.new(host) and host.document.source is not None
    assert files.new(host) and host.document.source is None


def test_without_the_models_it_asks_to_download_them(
    host, qtbot, article, tmp_path, monkeypatch
) -> None:
    from chemsuite.apps.extractor.commands import find

    made.stand_in(monkeypatch)
    lacking = [models.ModelFile("a.onnx", 2_000_000, "")]
    monkeypatch.setattr(models, "missing", lambda _folder: list(lacking))
    asked, answers = [], [False, True]
    monkeypatch.setattr(ask, "confirm", lambda *a, **_k: asked.append(a) or answers.pop(0))
    fetched = []

    def download(folder, **_watch) -> None:
        fetched.append(folder)
        lacking.clear()

    monkeypatch.setattr(models, "download", download)
    opened(host, qtbot, article)
    find.find(host)
    assert "2 MB" in asked[0][2] and not fetched
    find.find(host)  # yes: they are fetched, and then it goes on
    qtbot.waitUntil(lambda: bool(host.document.findings.structures), timeout=10_000)
    assert len(fetched) == 1


def test_where_downloads_are_off_it_says_so(host, qtbot, article, monkeypatch) -> None:
    from chemsuite.apps.extractor.commands import find

    monkeypatch.setattr(models, "missing", lambda _folder: [models.FILES[0]])
    monkeypatch.setattr(find, "network_allowed", lambda: False)
    said = []
    monkeypatch.setattr(ask, "tell", lambda *a, **_k: said.append(a[2]))
    opened(host, qtbot, article)
    find.find(host)
    assert "turned off" in said[0]


def test_a_model_it_cannot_use_is_said(host, qtbot, article, ready, monkeypatch) -> None:
    from chemsuite.apps.extractor.commands import find
    from chemsuite.apps.extractor.recognize import extract

    def broken(_networks) -> None:
        raise models.ModelError("step.onnx cannot be opened")

    monkeypatch.setattr(extract, "Reader", broken)
    said = []
    monkeypatch.setattr(ask, "tell", lambda *a, **_k: said.append(a[2]))
    opened(host, qtbot, article)
    find.find(host)
    qtbot.waitUntil(lambda: bool(said), timeout=10_000)
    assert said == ["step.onnx cannot be opened"]
    assert host.program.jobs.failure_box is None


def test_a_page_drawn_after_the_document_is_closed_goes_nowhere(host, qtbot, article) -> None:
    from chemsuite.apps.extractor.commands import draw

    opened(host, qtbot, article)
    given = []
    draw.draw(host, 0, lambda picture, places: given.append(places))
    job = host.drawing
    host.document.close()
    qtbot.waitUntil(lambda: job not in host.program.runner.active_jobs, timeout=10_000)
    qtbot.wait(50)
    assert not given
