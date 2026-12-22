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
"""``scripts/select_tests.py``: the tests a change can affect, on a small fake repository."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "select_tests.py"

FILES = {
    "chemsuite/__init__.py": "",
    "chemsuite/core/__init__.py": "",
    "chemsuite/core/table.py": "",
    "chemsuite/core/depict.py": "from .table import X\n",
    "chemsuite/core/data/colors.json": "{}",
    "chemsuite/align/__init__.py": "",
    "chemsuite/align/msa.py": "",
    "chemsuite/ui/__init__.py": "",
    "chemsuite/ui/window.py": "import chemsuite.apps.table.tools\n",
    "chemsuite/apps/table/tools/__init__.py": (
        'TOOL_MODULES = ("chemsuite.apps.table.tools.align.tool",)\n'
    ),
    "chemsuite/apps/table/tools/align/__init__.py": "",
    "chemsuite/apps/table/tools/align/tool.py": (
        "import chemsuite.apps.table.tools\ndef run():\n    from chemsuite.align import msa\n"
    ),
    "tests/__init__.py": "",
    "tests/gui.py": "from chemsuite.ui.window import W\n",
    "tests/core/__init__.py": "",
    "tests/core/test_table.py": "from chemsuite.core.table import X\n",
    "tests/core/test_depict.py": "from chemsuite.core import depict\n",
    "tests/align/__init__.py": "",
    "tests/align/test_msa.py": 'from chemsuite.align.msa import f\nPDB = "1abc.pdb"\n',
    "tests/data/protein/1abc.pdb": "",
    "tests/ui/test_registry.py": "from chemsuite.ui.window import registered_tools\n",
    "tests/apps/table/tools/__init__.py": "",
    "tests/apps/table/tools/align/__init__.py": "",
    "tests/apps/table/tools/align/conftest.py": "from tests.gui import window\n",
    "tests/apps/table/tools/align/test_tool.py": (
        "from chemsuite.apps.table.tools.align import tool\n"
    ),
    "tests/ui/__init__.py": "",
    "tests/ui/test_window.py": "from tests.gui import window\n",
}
ALWAYS = {
    "tests/test_architecture.py",
    "tests/test_import_boundaries.py",
    "tests/test_select_tests.py",
}


@pytest.fixture
def select(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("select_tests", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    for name, text in FILES.items():
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    monkeypatch.setattr(module, "ROOT", tmp_path)

    def run(*changed: str) -> set[str] | None:
        chosen = module.select(list(changed))
        return None if chosen is None else set(chosen) - ALWAYS

    run.root = tmp_path
    return run


def test_a_module_selects_its_tests_and_its_importers_tests(select):
    assert select("chemsuite/core/table.py") == {
        "tests/core/test_table.py",
        "tests/core/test_depict.py",
    }


def test_a_leaf_module_selects_its_folder_and_the_tool_that_uses_it(select):
    assert select("chemsuite/align/msa.py") == {
        "tests/align/test_msa.py",
        "tests/apps/table/tools/align/test_tool.py",
    }


def test_a_tool_named_in_the_registry_does_not_reach_the_main_window_tests(select):
    assert select("chemsuite/apps/table/tools/align/tool.py") == {
        "tests/apps/table/tools/align/test_tool.py",
        "tests/ui/test_registry.py",  # it goes through every registered tool
    }


def test_test_data_selects_the_tests_that_name_it(select):
    assert select("tests/data/protein/1abc.pdb") == {"tests/align/test_msa.py"}


def test_the_main_window_reaches_tests_through_their_helpers_and_conftests(select):
    assert select("chemsuite/ui/window.py") == {
        "tests/ui/test_window.py",
        "tests/ui/test_registry.py",
        "tests/apps/table/tools/align/test_tool.py",
    }


def test_package_data_selects_the_package(select):
    assert select("chemsuite/core/data/colors.json") >= {
        "tests/core/test_table.py",
        "tests/core/test_depict.py",
    }


def test_a_changed_test_runs_alone_and_docs_run_nothing_more(select):
    assert select("tests/align/test_msa.py") == {"tests/align/test_msa.py"}
    assert select("docs/USER_GUIDE.md", "HANDOFF.md") == set()


def test_shared_settings_and_unparsable_code_run_everything(select):
    assert select("pyproject.toml") is None
    assert select("tests/conftest.py") is None
    (select.root / "chemsuite/align/msa.py").write_text("def broken(:\n", encoding="utf-8")
    assert select("chemsuite/align/msa.py") is None
