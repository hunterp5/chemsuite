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

"""File ▸ Export… and Open in Table…."""

from __future__ import annotations

import os
from pathlib import Path

import pytest
from PySide6.QtWidgets import QFileDialog

from chemsuite.apps.extractor.commands import export
from chemsuite.apps.extractor.pages import source as sources
from chemsuite.apps.extractor.ui.export_dialog import NOT_REJECTED
from chemsuite.apps.extractor.workspace.export import CSV
from chemsuite.apps.extractor.workspace.review import Contents, State
from chemsuite.core import suite
from tests.apps.extractor.made import joinable
from tests.gui import gui

pytestmark = gui


@pytest.fixture
def host(host, article):
    host.document.open(Contents(sources.read(article), joinable()), None)
    return host


def dialog_of(host, start):
    start(host)
    return host.program._dialogs[-1]


def test_it_says_how_many_and_follows_the_review(host) -> None:
    dialog = dialog_of(host, export.ask_and_export)
    assert "No compound is accepted" in dialog.status.text() and not dialog.primary.isEnabled()
    host.document.set_state(host.document.findings.structures[1:], State.ACCEPTED)
    assert dialog.primary.isEnabled() and dialog.primary.text() == "Export 1 Compound"
    dialog.which.set_value(NOT_REJECTED)
    assert dialog.primary.text() == "Export 4 Compounds"
    dialog.reject()
    host.document.set_state(host.document.findings.structures[1:], State.REJECTED)
    assert dialog.primary.text() == "Export 4 Compounds"  # it is closed, and hears no more


def test_a_file_is_written_and_a_canceled_choice_keeps_the_dialog(
    host, qtbot, tmp_path, monkeypatch
) -> None:
    dialog = dialog_of(host, export.ask_and_export)
    dialog.which.set_value(NOT_REJECTED)
    dialog.format.set_value(CSV)
    offered = []

    def choose(answer: str) -> None:
        monkeypatch.setattr(QFileDialog, "getSaveFileName",
                            lambda *args: offered.append(args[2:]) or (answer, ""))  # fmt: skip
        dialog.accept()

    choose("")
    assert dialog.isVisible() and offered == [("article.csv", "CSV files (*.csv)")]
    choose(str(tmp_path / "mine"))
    assert not dialog.isVisible()
    qtbot.waitUntil(lambda: (tmp_path / "mine.csv").exists(), timeout=10_000)
    status = host.program.window.panel.status
    qtbot.waitUntil(lambda: "Exported 4 compounds to mine.csv" in status.text(), timeout=10_000)


def test_a_file_that_cannot_be_written_is_said(host, qtbot, tmp_path, monkeypatch) -> None:
    said = []
    monkeypatch.setattr(export.ask, "tell", lambda *args, **more: said.append((args[2], more)))
    dialog = dialog_of(host, export.ask_and_export)
    dialog.which.set_value(NOT_REJECTED)
    monkeypatch.setattr(QFileDialog, "getSaveFileName",
                        lambda *_a: (str(tmp_path / "none" / "a.sdf"), ""))  # fmt: skip
    dialog.accept()
    qtbot.waitUntil(lambda: bool(said), timeout=10_000)
    assert "could not be written" in said[0][0]


def test_the_table_is_started_on_a_file(host, qtbot, tmp_path, monkeypatch) -> None:
    started = []
    folder = tmp_path / "cache"
    monkeypatch.setattr(host.program, "cache_folder", lambda name: folder / name)
    monkeypatch.setattr(export.children, "start_sibling", lambda *args: started.append(args))
    old, kept, new = (folder / "extractor-to-table" / name for name in ("old", "kept", "new"))
    for one in (old, kept, new):
        one.mkdir(parents=True)
        (one / "a.sdf").write_text("")
    (kept / "my work.csd").write_text("")
    for one in (old, kept):
        os.utime(one, (0, 0))
    dialog = dialog_of(host, export.ask_and_open)
    dialog.which.set_value(NOT_REJECTED)
    assert dialog.primary.text() == "Open 4 Compounds" and not dialog.format.isVisibleTo(dialog)
    dialog.accept()
    qtbot.waitUntil(lambda: bool(started), timeout=10_000)
    module, path = started[0]
    assert module == suite.TABLE.module and Path(path).name == "article.sdf"
    assert Path(path).read_text(encoding="utf-8").count("$$$$") == 4
    assert (new / "a.sdf").exists() and not old.exists() and (kept / "my work.csd").exists()


@pytest.mark.parametrize(("name", "stem"), [
    ("../../etc/x.pdf", "x"), ("..\\..\\a:b*.pdf", "a_b_"), ("...", "compounds"),
    ("US1-20261208.ZIP", "US1-20261208"),
])  # fmt: skip
def test_a_name_that_a_saved_document_claims(host, name: str, stem: str) -> None:
    source = host.document.source
    host.document.source = type(source)(name, source.kind, source.data)
    assert export._stem(host) == stem
