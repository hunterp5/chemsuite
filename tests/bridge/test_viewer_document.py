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

"""The viewer's session as a document of its own, beside the table's."""

import pytest

from chemsuite.apps.table.document.main_window import Workspace
from chemsuite.apps.table.model.csd import load_document
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.tools.protein import companion
from chemsuite.apps.table.tools.protein.table_host import SESSION_KEY
from chemsuite.apps.viewer.commands import session_files, structures
from chemsuite.apps.viewer.workspace import file as session_file
from chemsuite.bridge.link import Link
from chemsuite.ui.widgets.dialogs import ask
from tests.apps.viewer.commands.test_protein_tool import opened, wait  # noqa: F401 (a fixture)
from tests.both_apps import save_and_reopen, viewer_context


@pytest.fixture
def answers(monkeypatch):
    """Answers to "Save changes to …?", in turn, and what was asked."""
    given: list[str] = []
    asked: list[str] = []

    def save_changes(_parent, name):
        asked.append(name)
        return given.pop(0)

    monkeypatch.setattr(ask, "save_changes", save_changes)
    return given, asked


def test_a_table_saves_only_the_link_to_its_session(opened, tmp_path, answers) -> None:  # noqa: F811
    ctx = viewer_context(opened)
    path, table = tmp_path / "kinase.cspx", tmp_path / "table.csd"
    assert opened._save_to(table)
    assert SESSION_KEY not in load_document(table)[1]  # not saved yet: nothing to name
    assert session_files.save_session(ctx, path)
    assert opened.workspace.is_modified  # the link is the table's to save
    assert opened._save_to(table) and not opened.workspace.is_modified
    read, extras = load_document(table)
    assert not read.assets and extras[SESSION_KEY] == {"path": str(path)}
    assert [a.id for a in session_file.read(path).assets] == ["1ATP"]


def test_the_title_names_the_session_and_marks_its_changes(opened, tmp_path) -> None:  # noqa: F811
    ctx = viewer_context(opened)
    viewer = ctx.find_panel("protein").window()
    assert session_files.save_session(ctx, tmp_path / "kinase.cspx")
    viewer.retitle()
    assert viewer.windowTitle() == "Protein Viewer — kinase.cspx[*]"
    assert not viewer.isWindowModified()
    assert session_files.rename_structure(ctx, "1ATP", "kinase")
    viewer.retitle()
    assert viewer.isWindowModified() and not opened.isWindowModified()
    ctx.store.undo()
    viewer.retitle()
    assert not viewer.isWindowModified()


def test_a_change_made_while_saving_stays_unsaved(opened, tmp_path) -> None:  # noqa: F811
    document = viewer_context(opened).document
    now = document.snapshot()
    session_files.rename_structure(viewer_context(opened), "1ATP", "kinase")
    document.mark_saved(now, tmp_path / "kinase.cspx")
    assert document.is_modified


def test_new_asks_and_leaves_the_table_alone(opened, answers) -> None:  # noqa: F811
    given, asked = answers
    ctx = viewer_context(opened)
    rows = len(opened.workspace.table)
    given[:] = [ask.CANCEL, ask.DISCARD]
    assert not session_files.new_session(ctx) and list(ctx.store.assets) == ["1ATP"]
    assert session_files.new_session(ctx) and not ctx.store.assets
    assert ctx.document.is_empty and not ctx.find_panel("protein").session.displays
    assert len(opened.workspace.table) == rows and len(asked) == 2
    assert session_files.new_session(ctx) and len(asked) == 2  # nothing to lose


def test_sessions_opened_together_all_arrive(window, qtbot, tmp_path, monkeypatch) -> None:
    from chemsuite.apps.viewer.structure import io
    from tests.apps.viewer.commands.test_protein_tool import DATA

    ctx = viewer_context(window)
    paths = []
    for name in ("one", "two"):
        assert session_files.new_session(ctx)
        structures.add_protein(ctx, io.read(DATA / "1crn.cif.gz"), name, "test")
        paths.append(str(tmp_path / f"{name}.cspx"))
        assert session_files.save_session(ctx, paths[-1])
    assert session_files.new_session(ctx)
    monkeypatch.setattr(session_files, "_ask_how", lambda ctx, name: session_files.ADD)
    session_files.open_files(ctx, paths)
    qtbot.waitUntil(lambda: len(ctx.store.assets) == 2, timeout=20_000)
    assert ctx.document.name == "one.cspx" and ctx.document.is_modified


def test_work_begun_on_another_session_is_not_applied(opened, qtbot, answers) -> None:  # noqa: F811
    given, _asked = answers
    ctx = viewer_context(opened)
    applied = []
    job = ctx.run("Docking…", lambda job: job.cancel_token.canceled, applied.append)
    ctx.document.open(session_file.Session((), None), None)
    wait(qtbot, job)
    qtbot.wait(20)
    assert not applied


def test_saving_over_a_session_open_elsewhere_is_refused(opened, tmp_path) -> None:  # noqa: F811
    ctx = viewer_context(opened)
    path = tmp_path / "kinase.cspx"
    assert session_files.save_session(ctx, path)
    other = opened.open_table(Table())
    try:
        theirs = viewer_context(other)
        assert not session_files.save_session(theirs, path)
        assert [a.id for a in session_file.read(path).assets] == ["1ATP"]
    finally:
        other.workspace.mark_saved(None, other.workspace.lists.revision)
        other.close()


def test_the_background_counts_from_the_first_save_on(opened, tmp_path) -> None:  # noqa: F811
    ctx = viewer_context(opened)
    panel = ctx.find_panel("protein")
    assert session_files.save_session(ctx, tmp_path / "kinase.cspx")
    assert not ctx.document.is_modified
    panel.set_background("white")
    assert ctx.document.is_modified
    assert session_files.save_session(ctx)
    panel.window().close()  # what the window hands back as it goes is saved already
    assert not ctx.document.is_modified


def test_a_session_with_another_background_opens_unchanged(
    opened,  # noqa: F811
    qtbot,
    tmp_path,
    answers,
) -> None:
    given, _asked = answers
    ctx = viewer_context(opened)
    panel = ctx.find_panel("protein")
    panel.set_background("white")
    path = tmp_path / "kinase.cspx"
    assert session_files.save_session(ctx, path)
    panel.set_background("black")
    given[:] = [ask.DISCARD]
    session_files.open_session(ctx, str(path), session_files.REPLACE)
    qtbot.waitUntil(lambda: ctx.document.generation == 1, timeout=10_000)
    assert panel.background == "white" and not ctx.document.is_modified


def test_what_the_viewer_draws_is_built_for_the_next_session(
    opened,  # noqa: F811
    qtbot,
    tmp_path,
    answers,
) -> None:
    """The interactions a session opens with are asked for while it is being opened."""
    ctx = viewer_context(opened)
    session = ctx.find_panel("protein").session
    # the 3D view, which there is none of offscreen, composes the scene at each change
    session.sceneChanged.connect(lambda: session.scene)
    session.select_text("all")
    session.show_interactions(True)
    path = tmp_path / "kinase.cspx"
    assert session_files.save_session(ctx, path)
    session_files.open_session(ctx, str(path), session_files.REPLACE)
    qtbot.waitUntil(lambda: ctx.document.generation == 1, timeout=10_000)
    (shown,) = session.displays
    assert shown.query.any()
    qtbot.waitUntil(lambda: not shown.pending(), timeout=10_000)


def test_a_session_saved_on_the_way_to_reopening_it_is_read_again(
    opened,  # noqa: F811
    qtbot,
    tmp_path,
    answers,
) -> None:
    given, asked = answers
    ctx = viewer_context(opened)
    path = tmp_path / "kinase.cspx"
    assert session_files.save_session(ctx, path)
    session_files.rename_structure(ctx, "1ATP", "kinase")
    given[:] = [ask.SAVE]
    session_files.open_session(ctx, str(path), session_files.REPLACE)
    qtbot.waitUntil(lambda: not ctx.store.history.can_undo, timeout=20_000)
    assert ctx.store.assets["1ATP"].name == "kinase" and len(asked) == 1


def test_closing_the_table_asks_nothing_of_the_viewer(opened, answers) -> None:  # noqa: F811
    _given, asked = answers
    ctx = viewer_context(opened)
    assert ctx.document.is_modified and opened._may_close(last=False) and not asked
    opened._install(Workspace(Table()))
    assert ctx.bridge.table is None and list(ctx.store.assets) == ["1ATP"]  # it goes on alone


class Program:
    """A program started: running, or ended."""

    def __init__(self, ended: bool = False) -> None:
        self.ended = ended

    def poll(self):
        return 3 if self.ended else None


@pytest.fixture
def linked(window, monkeypatch):
    """The table's side with no viewer, and the ids of those it starts."""
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.protein.table_host import linked_session

    started = []
    monkeypatch.setattr(companion, "_launch", lambda id: started.append(id) or Program())
    monkeypatch.setattr(companion.claims, "waiting", lambda: [])
    return lambda: linked_session(ToolContext(window)), started


def test_the_protein_button_starts_one_viewer(window, linked) -> None:
    session, started = linked
    assert window.open_tool("protein") is session()
    window.open_tool("protein")
    assert len(started) == 1 and session().companion.is_starting
    assert not window.workspace.is_empty and session().panel is None  # nothing saved to reopen


def test_a_table_saved_with_its_viewer_open_starts_it_again(
    opened,  # noqa: F811
    linked,
    qtbot,
    tmp_path,
) -> None:
    session, started = linked
    save_and_reopen(opened, qtbot, tmp_path)
    assert len(started) == 1
    # (save_and_reopen has joined a viewer that opened the session since)
    assert not opened.workspace.is_modified and session().panel is not None
    viewer_context(opened).bridge.detach()  # the viewer is closed, and the table saved so
    assert opened._save_to(tmp_path / "table.csd")
    opened._install(Workspace(Table()))
    opened.open_path(tmp_path / "table.csd")
    qtbot.waitUntil(lambda: opened.workspace.path is not None, timeout=10_000)
    assert len(started) == 1 and session().path == tmp_path / "session.cspx"


def test_files_moved_together_find_each_other_and_a_lost_one_is_said(
    opened,  # noqa: F811
    linked,
    qtbot,
    tmp_path,
) -> None:
    session, started = linked
    first, second = tmp_path / "first", tmp_path / "second"
    first.mkdir()
    second.mkdir()
    save_and_reopen(opened, qtbot, first)
    saved = opened.workspace.links()
    for name in ("table.csd", "session.cspx"):
        (second / name).write_bytes((first / name).read_bytes())
    (first / "session.cspx").unlink()
    opened._install(Workspace(Table()))
    opened.open_path(second / "table.csd")
    qtbot.waitUntil(lambda: opened.workspace.path == second / "table.csd", timeout=10_000)
    assert session().path == second / "session.cspx" and len(started) == 2
    (second / "session.cspx").unlink()
    session().companion.close()
    session().show()  # it starts empty, and the link is kept
    assert len(started) == 3 and not session()._opening
    assert "Could not find" in opened.statusBar().currentMessage()
    session().companion.join(Link({}), "")
    assert session().companion.viewer is not None
    assert opened.workspace.links() == saved and not opened.workspace.is_modified


def test_the_table_follows_the_viewers_session(opened, tmp_path) -> None:  # noqa: F811
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.protein.table_host import linked_session

    ctx, session = viewer_context(opened), linked_session(ToolContext(opened))
    assert not opened.workspace.is_empty and session.capture() is None
    assert session_files.save_session(ctx, tmp_path / "a.cspx")
    assert session.capture() == {"path": str(tmp_path / "a.cspx")}
    assert session_files.new_session(ctx)
    assert session.capture() is None  # File ▸ New: the rows go with no session now


def test_a_viewer_that_does_not_start_is_said(window, linked, monkeypatch, qtbot) -> None:
    monkeypatch.setattr(companion, "_launch", lambda id: Program(ended=True))
    window.open_tool("protein")
    qtbot.waitUntil(lambda: "did not start" in window.statusBar().currentMessage(), timeout=5000)
    assert not linked[0]().companion.is_starting
