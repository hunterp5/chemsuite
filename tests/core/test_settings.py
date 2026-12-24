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

from __future__ import annotations

import json
import sys

import pytest

from chemsuite.core import external_tools as et
from chemsuite.core.settings import (
    DARK,
    GROOVY,
    VIEWER_RECENT,
    Policy,
    Settings,
    SettingsStore,
    add_recent,
    custom_theme_id,
    from_dict,
)


def test_defaults_round_trip(tmp_path) -> None:
    store = SettingsStore(tmp_path, Policy())
    assert store.user == Settings()  # no file yet
    settings = store.user.copy()
    settings.appearance.theme = GROOVY
    settings.appearance.custom_themes["Ocean"] = {"window": "#102030", "text": "#ffffff"}
    settings.shortcuts["tool.descriptors"] = ["Ctrl+Alt+D"]
    settings.tool_paths["openmm_python"] = "/opt/python"
    store.save(settings)
    again = SettingsStore(tmp_path, Policy())
    assert again.user == settings
    assert not list(tmp_path.glob(".settings-*"))  # no temporary file left behind


def test_bad_values_fall_back_to_defaults(tmp_path) -> None:
    raw = {
        "appearance": {
            "theme": "neon",
            "app_font_pt": 12,
            "table_font_pt": 99,
            "status_bar": "yes",
        },
        "files": {"recent": ["a", "b", "c"], "recent_limit": 2},
        "shortcuts": {"edit.undo": "Ctrl+Z"},  # must be a list
        "unknown": 1,
    }
    settings, problems = from_dict(raw)
    assert settings.appearance.theme == "auto" and settings.appearance.app_font_pt == 12
    assert settings.appearance.table_font_pt == 0 and settings.appearance.status_bar is True
    assert settings.files.recent == ["a", "b"] and settings.shortcuts == {}
    assert set(problems) == {
        "appearance.theme",
        "appearance.table_font_pt",
        "appearance.status_bar",
        "shortcuts",
    }


def test_unreadable_file_is_set_aside(tmp_path) -> None:
    (tmp_path / "settings.json").write_text("{not json")
    store = SettingsStore(tmp_path, Policy())
    assert store.user == Settings()
    assert (tmp_path / "settings.json.bad").exists()


def test_policy_overrides_and_locks(tmp_path) -> None:
    policy_file = tmp_path / "policy.json"
    policy_file.write_text(
        json.dumps(
            {
                "settings": {
                    "appearance.theme": DARK,
                    "performance.max_workers": 2,
                    "tool_paths": {"aizynthfinder_python": "/shared/python"},
                    "appearance.app_font_pt": "big",  # refused
                },
                "network_allowed": False,
            }
        )
    )
    policy = Policy.load(policy_file)
    assert policy.problems == ["appearance.app_font_pt"]
    store = SettingsStore(tmp_path / "user", policy)
    user = store.user.copy()
    user.appearance.theme = GROOVY
    user.tool_paths["openmm_python"] = "/mine/python"
    store.save(user)
    effective = store.effective()
    assert effective.appearance.theme == DARK and effective.performance.max_workers == 2
    assert effective.tool_paths == {
        "openmm_python": "/mine/python",
        "aizynthfinder_python": "/shared/python",
    }
    assert store.user.appearance.theme == GROOVY  # the user's own choice is kept underneath
    assert store.locked("appearance.theme") and store.locked("tool_paths.openmm_python")
    assert not store.locked("appearance.table_font_pt")
    assert policy.get("network_allowed") is False


def test_policy_path_from_environment(tmp_path, monkeypatch) -> None:
    from chemsuite.core.settings import machine_policy_path

    monkeypatch.setenv("CHEMSUITE_POLICY", str(tmp_path / "p.json"))
    assert machine_policy_path() == tmp_path / "p.json"
    assert Policy.load().settings == {}  # a missing file is no policy


def test_dotted_access_and_recent() -> None:
    settings = Settings()
    settings.set("appearance.theme", custom_theme_id("Ocean"))
    assert settings.get("appearance.theme") == "custom:Ocean"
    settings.set("tool_paths.wsl", "/usr/bin/wsl")
    assert settings.get("tool_paths.wsl") == "/usr/bin/wsl"
    for name in ("a", "b", "c", "a"):
        add_recent(settings, name)
    assert settings.files.recent == ["a", "c", "b"]
    add_recent(settings, "s.cspx", VIEWER_RECENT)
    assert settings.files.viewer_recent == ["s.cspx"]
    assert settings.files.recent == ["a", "c", "b"]
    assert from_dict(settings.to_dict()) == (settings, [])


def test_external_tools(tmp_path) -> None:
    settings = Settings()
    settings.tool_paths["openmm_python"] = "/configured/python"
    assert et.resolve("openmm_python", settings) == "/configured/python"
    assert et.resolve("aizynthfinder_config", settings) is None  # a file: nothing to look up
    ok, message = et.test_tool("wsl", str(tmp_path / "missing"))
    assert not ok and "No such file" in message
    config = tmp_path / "config.yml"
    config.write_text("")
    assert et.test_tool("aizynthfinder_config", str(config)) == (True, "File found.")
    assert "biotransformer" not in et.BY_ID and "java" not in et.BY_ID
    ok, message = et.test_tool("aizynthfinder_python", sys.executable)
    assert ok and "Python" in message
    assert all(t.id in et.BY_ID for t in et.visible_tools())
    assert all(t.offered() for t in et.visible_tools())


def test_a_program_is_only_offered_where_it_runs() -> None:
    """WSL is Windows-only; gnina has no macOS build at all."""
    assert et.BY_ID["aizynthfinder_python"].offered("darwin")  # no platforms: everywhere
    assert et.BY_ID["wsl"].offered("win32") and not et.BY_ID["wsl"].offered("linux")
    for tool_id in ("gnina", "gnina_libraries"):
        tool = et.BY_ID[tool_id]
        assert tool.offered("win32") and tool.offered("linux")
        assert not tool.offered("darwin")
    shown = {t.id for t in et.visible_tools()}
    assert ("gnina" in shown) == (sys.platform != "darwin")


@pytest.mark.parametrize("theme", ["auto", "system", "light", "dark", "groovy", "custom:Mine"])
def test_theme_names(theme) -> None:
    assert from_dict({"appearance": {"theme": theme}})[0].appearance.theme == theme


def test_remembered_tool_options(tmp_path) -> None:
    store = SettingsStore(tmp_path, Policy())
    settings = store.user.copy()
    settings.tool_options["space_map_umap"] = {"neighbours": 8, "fit": "list:Ref", "x": None}
    settings.tool_options["som"] = {"cells": "hexagonal", "wrap": True, "pair": [1, 3]}
    store.save(settings)
    assert SettingsStore(tmp_path, Policy()).user.tool_options == settings.tool_options
    bad, problems = from_dict({"tool_options": {"som": {"seed": {"nested": 1}}}})
    assert bad.tool_options == {} and problems == ["tool_options"]
    bad, problems = from_dict({"tool_options": {"som": [1, 2]}})
    assert bad.tool_options == {} and problems == ["tool_options"]


def test_the_old_default_theme_becomes_automatic_but_a_later_choice_stays() -> None:
    """Version 1 wrote "system" for everyone, chosen or not."""
    old = {"version": 1, "appearance": {"theme": "system"}}
    assert from_dict(old)[0].appearance.theme == "auto"
    assert from_dict({**old, "version": 2})[0].appearance.theme == "system"
    dark = {"version": 1, "appearance": {"theme": "dark"}}
    assert from_dict(dark)[0].appearance.theme == "dark"


def test_two_programs_keep_each_others_changes(tmp_path) -> None:
    table, viewer = SettingsStore(tmp_path, Policy()), SettingsStore(tmp_path, Policy())
    mine = table.user.copy()
    mine.tool_options["dock"] = {"poses": 5}
    mine.files.recent = ["a.csd"]
    table.save(mine)
    theirs = viewer.user.copy()  # made before it saw the table's
    theirs.tool_options["prepare"] = {"ph": 7.0}
    theirs.appearance.status_bar = False
    viewer.save(theirs)
    assert table.refresh() and not table.refresh()
    for store in (table, viewer, SettingsStore(tmp_path, Policy())):
        assert store.user.tool_options == {"dock": {"poses": 5}, "prepare": {"ph": 7.0}}
        assert store.user.files.recent == ["a.csd"] and not store.user.appearance.status_bar
    gone = viewer.user.copy()
    del gone.tool_options["dock"]  # taken away, not merely missing
    viewer.save(gone)
    assert SettingsStore(tmp_path, Policy()).user.tool_options == {"prepare": {"ph": 7.0}}


def test_a_change_seen_since_a_copy_was_taken_is_kept(tmp_path) -> None:
    """The Settings window's copy is older than what another program has saved meanwhile."""
    table, viewer = SettingsStore(tmp_path, Policy()), SettingsStore(tmp_path, Policy())
    opened = table.user.copy()
    mine = opened.copy()
    mine.appearance.status_bar = False
    theirs = viewer.user.copy()
    theirs.tool_options["dock"] = {"poses": 5}
    viewer.save(theirs)
    assert table.refresh()
    table.save(mine, since=opened)
    found = SettingsStore(tmp_path, Policy()).user
    assert found.tool_options == {"dock": {"poses": 5}} and not found.appearance.status_bar


def test_a_file_that_cannot_be_read_now_is_not_a_bad_one(tmp_path, monkeypatch) -> None:
    store = SettingsStore(tmp_path, Policy())
    mine = store.user.copy()
    mine.files.recent = ["a.csd"]
    store.save(mine)
    monkeypatch.setattr("chemsuite.core.settings.time.sleep", lambda _s: None)

    def refused(_self):
        raise PermissionError("in use")

    with monkeypatch.context() as patch:
        patch.setattr("pathlib.Path.read_bytes", refused)
        assert not store.refresh() and store.user.files.recent == ["a.csd"]
        blind = SettingsStore(tmp_path, Policy())
        with pytest.raises(PermissionError):  # it does not know what it would write over
            blind.save(blind.user.copy())
    assert SettingsStore(tmp_path, Policy()).user.files.recent == ["a.csd"]
    assert not list(tmp_path.glob("*.bad"))


def test_a_damaged_file_is_written_whole_again(tmp_path) -> None:
    store = SettingsStore(tmp_path, Policy())
    mine = store.user.copy()
    mine.files.recent = ["a.csd"]
    store.save(mine)
    store.path.write_text("{", encoding="utf-8")
    again = store.user.copy()
    again.appearance.status_bar = False
    store.save(again)  # what it did not change this time is not lost with the file
    assert SettingsStore(tmp_path, Policy()).user.files.recent == ["a.csd"]
