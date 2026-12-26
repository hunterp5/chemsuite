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
"""Settings window, custom themes, shortcuts, Open Recent and the machine policy."""

from __future__ import annotations

import json
import sys

from PySide6.QtGui import QKeySequence, QPalette
from PySide6.QtWidgets import QApplication, QDialog

from chemsuite.core.settings import TABLE_RECENT
from chemsuite.ui.shell import recent
from chemsuite.ui.shell.settings_hub import CACHE_ENV, settings_hub
from tests.gui import gui

pytestmark = gui


def _base() -> str:
    return QApplication.instance().palette().color(QPalette.ColorRole.Base).name()


def test_theme_previews_then_cancel_restores(window) -> None:
    before = _base()
    dialog = window.open_settings()
    page = dialog.appearance
    page.theme.setCurrentIndex(page.theme.findData("dark"))
    assert _base() != before  # live preview
    assert settings_hub().settings.appearance.theme == "dark"
    dialog.reject()
    assert _base() == before
    assert settings_hub().settings.appearance.theme == "auto"


def test_the_page_list_follows_a_theme_previewed_from_it(window) -> None:
    dialog = window.open_settings()
    combo = dialog.appearance.theme
    seen = {}
    for name in ("light", "dark"):
        combo.setCurrentIndex(combo.findData(name))
        image = dialog.pages.grab().toImage()
        seen[name] = image.pixelColor(image.width() // 2, image.height() - 5).lightness()
    dialog.reject()
    assert seen["light"] > 200 and seen["dark"] < 80


def test_ok_saves_and_survives_reload(window, tmp_path) -> None:
    dialog = window.open_settings()
    page = dialog.appearance
    page.theme.setCurrentIndex(page.theme.findData("dark"))
    page.row_height.setValue(150)
    dialog.accept()
    saved = json.loads((tmp_path / "config" / "settings.json").read_text())
    assert saved["appearance"]["theme"] == "dark"
    assert saved["appearance"]["structure_row_height"] == 150
    assert window.view.row_sizer.height == 150
    general = window.open_settings("general")  # the status bar is a General setting
    assert general.windowTitle() == "Settings" and general.page is general.general
    general.general.status_bar.setChecked(False)
    assert not window.statusBar().isVisible()
    general.accept()
    saved = json.loads((tmp_path / "config" / "settings.json").read_text())
    assert saved["appearance"]["status_bar"] is False


def test_groovy_reroll(window) -> None:
    dialog = window.open_settings()
    page = dialog.appearance
    page.theme.setCurrentIndex(page.theme.findData("groovy"))
    assert not page.reroll.isHidden()
    first = _base()
    for _ in range(5):  # random: a repeat is possible but not five times running
        page.reroll.click()
        if _base() != first:
            break
    assert _base() != first
    page.theme.setCurrentIndex(page.theme.findData("light"))
    assert page.reroll.isHidden()
    dialog.reject()


def test_custom_theme_editor(qtbot, monkeypatch) -> None:
    from chemsuite.ui.shell.custom_theme_dialog import CustomThemeDialog

    editor = CustomThemeDialog({}, None)
    qtbot.addWidget(editor)
    assert not editor.save_button.isEnabled()  # no name yet
    editor.set_color("base", "#123456")
    assert editor.preview.palette().color(QPalette.ColorRole.Base).name() == "#123456"
    editor.name.setText("  Night   Shift ")
    editor.save()
    assert editor.chosen == "Night Shift"
    assert editor.themes["Night Shift"]["base"] == "#123456"

    editor = CustomThemeDialog({"A": {"base": "#000000"}, "B": {}}, "A", None)
    qtbot.addWidget(editor)
    assert editor.name.text() == "A"
    assert editor.colors["base"] == "#000000"
    monkeypatch.setattr(editor, "confirm_delete", lambda name: True)
    editor.delete_current()
    assert set(editor.themes) == {"B"}
    editor.close_editor()
    assert editor.result() == editor.DialogCode.Accepted  # a deletion counts as a change
    assert editor.chosen is None


def test_custom_theme_applies_from_settings(window, monkeypatch) -> None:
    from chemsuite.ui.shell import custom_theme_dialog

    class Fake:
        themes = {"Mine": {"base": "#204060"}}
        chosen = "Mine"

        def __init__(self, *args) -> None:
            pass

        def exec(self):
            return custom_theme_dialog.QDialog.DialogCode.Accepted

    monkeypatch.setattr(custom_theme_dialog, "CustomThemeDialog", Fake)
    dialog = window.open_settings()
    dialog.appearance.edit_custom()
    assert dialog.appearance.theme.currentData() == "custom:Mine"
    assert _base() == "#204060"
    dialog.accept()
    assert settings_hub().settings.appearance.custom_themes == {"Mine": {"base": "#204060"}}


def test_shortcut_change_and_conflict(window) -> None:
    dialog = window.open_settings("keyboard")
    keys = dialog.keyboard
    keys.select("data.add_column")
    keys.add_recorded(QKeySequence("Ctrl+Shift+K"))
    assert window.command_action("data.add_column").shortcut() == QKeySequence("Ctrl+Shift+K")
    # The same keys on a second command: flagged, and OK refuses until it is fixed.
    keys.select("data.add_rows")
    keys.add_recorded(QKeySequence("Ctrl+Shift+K"))
    problem = dialog.problem()
    assert "Add Column" in problem and "Add Rows" in problem, problem
    assert "Add Column" in keys.status.text()
    dialog.accept()
    assert dialog.isVisible()
    dialog.show_page("general")
    dialog.accept()  # refused from another page too, which goes back to the shortcuts
    assert dialog.isVisible() and dialog.page is keys
    keys.set_shortcuts("data.add_rows", None)  # back to its default
    assert dialog.problem() == ""
    dialog.accept()
    assert settings_hub().settings.shortcuts == {"data.add_column": ["Ctrl+Shift+K"]}


def test_search_filters_commands(window) -> None:
    dialog = window.open_settings()
    dialog.keyboard.search.setText("redo")
    titles = [
        dialog.keyboard.table.item(r, 0).text() for r in range(dialog.keyboard.table.rowCount())
    ]
    assert titles and all("redo" in t.lower() for t in titles)
    dialog.reject()


def test_policy_locks_settings(tmp_path, monkeypatch, qtbot) -> None:
    policy = tmp_path / "policy.json"
    policy.write_text(
        json.dumps(
            {"settings": {"appearance.theme": "dark", "tool_paths": {"openmm_python": "/x"}}}
        )
    )
    monkeypatch.setenv("CHEMSUITE_POLICY", str(policy))
    from chemsuite.apps.viewer.ui.external import ViewerTools
    from chemsuite.core import suite
    from chemsuite.ui.shell.settings_dialog import SettingsDialog
    from chemsuite.ui.shell.settings_hub import reset_hub

    reset_hub()
    dialog = SettingsDialog(app=suite.VIEWER, tools=ViewerTools)
    qtbot.addWidget(dialog)
    assert not dialog.appearance.theme.isEnabled()
    assert dialog.appearance.row_height.isEnabled()
    assert not dialog.tools.edits["openmm_python"].isEnabled()
    assert settings_hub().settings.appearance.theme == "dark"
    assert settings_hub().settings.tool_paths["openmm_python"] == "/x"
    dialog.reject()


def test_external_tool_test_button(window, tmp_path) -> None:
    dialog = window.open_settings()
    tools = dialog.tools
    tools.edits["aizynthfinder_config"].setText(str(tmp_path / "nope"))
    ok, _message = tools.test("aizynthfinder_config")
    assert not ok
    assert tools.results["aizynthfinder_config"].text().startswith("✗")
    dialog.accept()
    assert settings_hub().settings.tool_paths["aizynthfinder_config"] == str(tmp_path / "nope")


def test_the_openmm_test_button_asks_the_worker(qtbot, monkeypatch) -> None:
    """The OpenMM interpreter is tested by a worker (versions, working platforms), not by
    ``--version``; chemsuite's own interpreter is refused before anything starts."""
    from chemsuite.apps.viewer.simulate import runner
    from chemsuite.apps.viewer.simulate.config import Interpreter
    from chemsuite.apps.viewer.ui.external import ViewerTools
    from chemsuite.core import suite
    from chemsuite.ui.shell.settings_dialog import SettingsDialog

    dialog = SettingsDialog(app=suite.VIEWER, tools=ViewerTools)
    qtbot.addWidget(dialog)
    tools = dialog.tools
    assert tools.test("openmm_python") == (False, "Not set.")
    tools.edits["openmm_python"].setText(sys.executable)
    ok, message = tools.test("openmm_python")
    assert not ok and "own interpreter" in message
    asked = []
    monkeypatch.setattr(runner, "probe", lambda where: (asked.append(where) or True, "OpenMM 8.4"))
    tools.edits["openmm_python"].setText("C:/envs/sim/python.exe")
    assert tools.test("openmm_python") == (True, "OpenMM 8.4")
    assert asked == [Interpreter("C:/envs/sim/python.exe")]
    assert tools.results["openmm_python"].text() == "✓ OpenMM 8.4"


def test_the_gnina_test_button_starts_the_real_binary(qtbot, monkeypatch, tmp_path) -> None:
    """A path alone does not say whether gnina starts, so Test runs it and reports what it
    says it is — or why it would not start (``docs/dock/g0-review.md``)."""
    from chemsuite.apps.viewer.dock import gnina, gnina_config
    from chemsuite.apps.viewer.ui.external import ViewerTools
    from chemsuite.core import suite
    from chemsuite.ui.shell.settings_dialog import SettingsDialog

    monkeypatch.setattr(sys, "platform", "linux")  # the page and the paths both read it
    dialog = SettingsDialog(app=suite.VIEWER, tools=ViewerTools)
    qtbot.addWidget(dialog)
    tools = dialog.tools
    monkeypatch.setattr(gnina_config.shutil, "which", lambda name: None)
    assert tools.test("gnina") == (False, "Not set.")

    asked: list[gnina.Program] = []

    def started(program, cancel=None):
        asked.append(program)
        if not program.libraries:
            raise gnina.GninaError("libcudnn.so.9: cannot open shared object file")
        return "1.3.3 master:6fe1ce2"

    monkeypatch.setattr(gnina, "version", started)
    binary = tmp_path / "gnina"
    binary.write_text("")
    tools.edits["gnina"].setText(str(binary))
    ok, message = tools.test("gnina")
    assert not ok and "libcudnn" in message
    tools.edits["gnina_libraries"].setText("/opt/cuda/lib")
    assert tools.test("gnina_libraries") == (True, "gnina 1.3.3 master:6fe1ce2")
    assert tools.results["gnina_libraries"].text() == "✓ gnina 1.3.3 master:6fe1ce2"
    assert [p.path for p in asked] == [str(binary)] * 2
    assert asked[-1].libraries == "/opt/cuda/lib"


def test_external_tools_are_only_the_ones_the_table_runs(window) -> None:
    wanted = {
        "aizynthfinder_python",
        "aizynthfinder_config",
        "generate_python",
        "generate_priors",
        "xtb",  # Ligand Strain measures a column with it, as the viewer measures a pose
    }
    if sys.platform == "win32":
        wanted |= {"generate_wsl_python", "wsl"}
    assert set(window.open_settings().tools.edits) == wanted


def test_open_recent_and_last_folder(window, tmp_path) -> None:
    path = tmp_path / "a.csv"
    path.write_text("ID\nX\n")
    recent.remember_place(TABLE_RECENT, path)
    recent.remember_place(TABLE_RECENT, tmp_path / "gone.csv")
    window._fill_recent_menu()
    texts = [a.text() for a in window._recent_menu.actions()]
    assert texts[:2] == ["gone.csv (missing)", "a.csv"]
    assert window._start_folder() == str(tmp_path)
    window._recent_menu.actions()[-1].trigger()  # Clear Recent
    assert settings_hub().settings.files.recent == []


def test_a_file_in_the_cache_is_not_remembered(qtbot, tmp_path, monkeypatch) -> None:
    """Extractor's Open in Table leaves one there. A save that starts beside it would be lost."""
    monkeypatch.setenv(CACHE_ENV, str(tmp_path / "cache"))
    before = settings_hub().settings.files.last_directory
    recent.remember_place(TABLE_RECENT, tmp_path / "cache" / "handed" / "a.sdf")
    settings = settings_hub().settings
    assert not settings.get(TABLE_RECENT) and settings.files.last_directory == before
    recent.remember_place(TABLE_RECENT, tmp_path / "mine" / "a.sdf")
    settings = settings_hub().settings
    assert len(settings.get(TABLE_RECENT)) == 1
    assert settings.files.last_directory == str(tmp_path / "mine")


def test_general_page_workers(window) -> None:
    dialog = window.open_settings()
    dialog.general.workers.setValue(2)
    dialog.accept()
    assert settings_hub().settings.performance.max_workers == 2


def test_light_and_dark_are_fixed_whatever_the_os_uses(qapp) -> None:
    from chemsuite.core.settings import Appearance
    from chemsuite.ui.shell import theme

    light = theme.light_palette()
    assert light.color(theme.Role.Base).lightness() == 255
    assert light.color(theme.Role.Window).lightness() > 230
    assert light.color(theme.Role.Text).lightness() < 40
    assert theme.is_dark(theme.dark_palette()) and not theme.is_dark(light)
    appearance = Appearance()
    appearance.theme = "light"
    theme.apply_appearance(qapp, appearance)
    assert not theme.is_dark(qapp.palette())


def test_status_bar_is_slim_while_a_job_runs(window, qtbot) -> None:
    import threading

    window.show()
    bar = window.statusBar()
    idle = bar.height()
    release = threading.Event()
    window.jobs.run("Calculating…", lambda job: release.wait(5), lambda _r: None)
    qtbot.waitUntil(window.jobs_indicator.isVisible)
    assert bar.height() == idle <= bar.fontMetrics().height() + 8
    release.set()


def test_the_settings_menu_holds_each_page_the_status_bar_and_help(window) -> None:
    bar = window.menuBar()
    titles = [a.text() for a in bar.actions()]
    assert "&Help" not in titles and "&Settings" not in titles
    edit = next(a.menu() for a in bar.actions() if a.text() == "&Edit")
    assert edit.actions()[-1].text() == "&Settings"  # at the bottom of Edit
    settings = edit.actions()[-1].menu()
    names = [a.text() for a in settings.actions() if not a.isSeparator()]
    assert names == [
        "General…", "Theme…", "Hotkeys…", "External…", "Status &Bar",
        "&User Guide", "&Log Folder", "&About",
    ]  # fmt: skip
    window.command_action("settings.tools").trigger()
    dialog = window.findChildren(QDialog)[-1]
    separators = [a.isSeparator() for a in settings.actions()]
    assert separators.index(True) == 5  # Status Bar with the pages, then the help items
    assert dialog.windowTitle() == "Settings" and dialog.page is dialog.tools
    assert dialog.tools.isVisible() and not dialog.keyboard.isVisible()
    dialog.reject()


def test_a_new_theme_repaints_what_the_last_one_painted(window, qtbot) -> None:
    """Light, Dark and Groovy all use Fusion; widgets under a style sheet (the main window's
    holds nearly all of them) must still take each new palette."""
    from chemsuite.ui.shell import theme

    window.show()
    qtbot.waitExposed(window)
    hub = settings_hub()
    for name, palette in (("dark", theme.dark_palette()), ("light", theme.light_palette())):
        hub.update(lambda s, n=name: setattr(s.appearance, "theme", n))
        viewport = window.view.viewport()
        image = viewport.grab().toImage()
        corner = image.pixelColor(image.width() - 4, image.height() - 4)  # below the rows
        assert corner.name() == palette.color(QPalette.ColorRole.Base).name(), name


def test_the_reinvent_test_button_asks_the_worker(window, monkeypatch) -> None:
    """REINVENT's interpreter is tested by asking REINVENT its own version, not by
    ``--version``; chemsuite's own interpreter is refused before anything starts, because
    torch never belongs in the app's environment."""
    from chemsuite.apps.table.generate import runner
    from chemsuite.apps.table.generate.config import Interpreter

    tools = window.open_settings().tools
    assert tools.test("generate_python") == (False, "Not set.")
    tools.edits["generate_python"].setText(sys.executable)
    ok, message = tools.test("generate_python")
    assert not ok and "own interpreter" in message
    asked = []
    version = "REINVENT 4.9.34"
    monkeypatch.setattr(runner, "probe", lambda where: (asked.append(where) or True, version))
    tools.edits["generate_python"].setText("C:/envs/reinvent/python.exe")
    assert tools.test("generate_python") == (True, version)
    assert asked == [Interpreter("C:/envs/reinvent/python.exe")]
    assert tools.results["generate_python"].text() == "✓ " + version


def test_the_priors_download_button_runs_a_job(window, qtbot, monkeypatch, tmp_path) -> None:
    """Download fetches the priors as a job, one at a time, and sets the folder when it ends."""
    from chemsuite.apps.table.generate import download as module

    tools = window.open_settings().tools
    fetched = []
    monkeypatch.setattr(module, "download_priors", lambda folder, **k: fetched.append(folder) or [])
    job = tools.start_priors_download(tmp_path)
    assert job is not None
    assert not tools.priors_button.isEnabled()  # one download at a time
    qtbot.waitUntil(lambda: not job.running, timeout=10_000)
    assert fetched == [tmp_path]
    assert tools.edits["generate_priors"].text() == str(tmp_path)
    assert tools.results["generate_priors"].text().startswith("✓")
    assert tools.priors_button.isEnabled()
    assert settings_hub().settings.tool_paths["generate_priors"] == str(tmp_path)


def test_the_xtb_test_button_names_the_build_and_warns_on_a_broken_one(
    qtbot, monkeypatch, tmp_path
) -> None:
    """Named, not refused: chemsuite does not turn down a third-party build on one platform's
    evidence, and the pinned download gives 6.7.1 to anyone who brings none
    (``docs/qm/x0-review.md``)."""
    from chemsuite.apps.viewer.ui.external import ViewerTools
    from chemsuite.chem.qm import program as qm_program
    from chemsuite.chem.qm import run as qm_run
    from chemsuite.core import suite
    from chemsuite.ui.shell.settings_dialog import SettingsDialog

    dialog = SettingsDialog(app=suite.VIEWER, tools=ViewerTools)
    qtbot.addWidget(dialog)
    tools = dialog.tools
    # a machine that has one on PATH must not make this pass by accident
    monkeypatch.setattr(qm_program.shutil, "which", lambda name: None)
    ok, message = tools.test("xtb")
    assert not ok and "No xtb is set up yet." in message

    binary = tmp_path / "xtb"
    binary.write_text("")
    tools.edits["xtb"].setText(str(binary))
    monkeypatch.setattr(qm_run, "version", lambda program, cancel=None: "6.7.1")
    assert tools.test("xtb") == (True, "xtb 6.7.1")

    monkeypatch.setattr(sys, "platform", "darwin")
    monkeypatch.setattr(qm_run, "version", lambda program, cancel=None: "6.8.0")
    ok, message = tools.test("xtb")
    assert ok, "the run still goes ahead"
    assert message.startswith("xtb 6.8.0 — ") and "macOS" in message
    assert tools.results["xtb"].text().startswith("✓ xtb 6.8.0 — ")
    dialog.reject()


def test_both_applications_offer_xtbs_row_and_its_download(qtbot) -> None:
    """One path, one download and one cache folder serve both: a chemist who fetched xtb in one
    application has it in the other (``docs/QM_PLAN.md`` X2)."""
    from chemsuite.apps.table.document.external import TableTools
    from chemsuite.apps.viewer.ui.external import ViewerTools
    from chemsuite.core import suite
    from chemsuite.ui.shell.settings_dialog import SettingsDialog

    folders = []
    for app, page in ((suite.TABLE, TableTools), (suite.VIEWER, ViewerTools)):
        assert "xtb" in app.external
        dialog = SettingsDialog(app=app, tools=page)
        qtbot.addWidget(dialog)
        tools = dialog.tools
        assert "xtb" in tools.edits, "xtb's path can be set here"
        assert tools.button("xtb") is not None, "Download… sits beside the path"
        folders.append(tools.xtb_folder())
        dialog.reject()
    assert folders[0] == folders[1], "one download serves both applications"


def test_the_xtb_download_refuses_where_no_build_is_pinned(qtbot, monkeypatch) -> None:
    """A platform whose build nobody has run has no digest, so nothing unpinned can be fetched: the
    button says so instead of downloading (``docs/qm/x1-review.md``)."""
    from chemsuite.apps.viewer.ui.external import ViewerTools
    from chemsuite.chem.qm import install
    from chemsuite.core import suite
    from chemsuite.ui.shell.settings_dialog import SettingsDialog

    unpinned = {key: install.Archive(a.name, 0, "") for key, a in install.ARCHIVES.items()}
    monkeypatch.setattr(install, "ARCHIVES", unpinned)
    dialog = SettingsDialog(app=suite.VIEWER, tools=ViewerTools)
    qtbot.addWidget(dialog)
    tools = dialog.tools
    assert tools.button("xtb") is not None and tools.button("openmm_python") is None
    tools.download_xtb()  # no question is asked: there is nothing to fetch
    said = tools.results["xtb"].text()
    assert said.startswith("✗") and "not published yet" in said
    dialog.reject()
