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

"""The suite's manifests (``chemsuite.core.suite``) say what each application really is."""

from __future__ import annotations

import importlib
import tomllib
from pathlib import Path

import pytest

from chemsuite.bridge import protocols
from chemsuite.core.external_tools import BY_ID
from chemsuite.core.suite import APPS, EXTRACTOR, TABLE, VIEWER

ROOT = Path(__file__).resolve().parents[2]


def test_the_commands_are_the_installed_ones() -> None:
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert project["gui-scripts"] == {app.command: f"{app.module}:main" for app in APPS}
    assert len({app.id for app in APPS}) == len(APPS)


@pytest.mark.parametrize("app", APPS, ids=lambda app: app.id)
def test_a_manifest_names_what_exists(app) -> None:
    assert app.module == f"chemsuite.apps.{app.id}.main"
    assert callable(importlib.import_module(app.module).main)
    assert set(app.external) <= set(BY_ID)
    assert {app.offers, app.asks} - {""} <= set(vars(protocols))


def test_every_external_program_is_set_up_somewhere() -> None:
    assert {id for app in APPS for id in app.external} == set(BY_ID)


def test_each_document_is_one_applications_own() -> None:
    from chemsuite.apps.extractor.workspace.file import SUFFIX as EXTRACTOR_FILE
    from chemsuite.apps.table.model.csd import SUFFIX as TABLE_FILE
    from chemsuite.apps.viewer.workspace.file import SUFFIX as VIEWER_FILE

    assert TABLE.files == (TABLE_FILE,) and VIEWER.files == (VIEWER_FILE,)
    assert EXTRACTOR.files == (EXTRACTOR_FILE,)
    assert (TABLE.offers, TABLE.asks) == (VIEWER.asks, VIEWER.offers)
