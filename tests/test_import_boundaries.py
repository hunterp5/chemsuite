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

"""Architecture rules that keep chemsuite's layers apart.

``chemsuite.core`` (and the ported domain packages) must never depend on Qt or on the
``chemsuite.app`` shell, so the table, files and computations stay testable without a GUI and
reusable from scripts. Tools may use the app only through ``ToolContext``. The Protein
Workbench's Qt layer (``chemsuite.macromolecule.ui``) reaches the table only through its bridge,
``chemsuite.tools.macromolecule``.
"""

from __future__ import annotations

import ast
import os
import subprocess
import sys
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1] / "chemsuite"

#: The only top-level packages that may use Qt: the application, the tools that plug into it,
#: and the standalone Macromolecule Viewer (``chemsuite-viewer``, approved 2026-12-06).
QT_PACKAGES = ("app", "tools", "workbench")
# Every other package must stay free of Qt and of the GUI shell, a new one included.
QT_FREE = tuple(
    sorted(
        p.name
        for p in PACKAGE.iterdir()
        if p.is_dir() and (p / "__init__.py").is_file() and p.name not in QT_PACKAGES
    )
)
FORBIDDEN_FOR_QT_FREE = ("PySide6", "shiboken6", "pyqtgraph", "chemsuite.app", "chemsuite.tools")
#: The Qt part of a Qt-free package, scanned by its own rules below.
WORKBENCH_UI = PACKAGE / "macromolecule" / "ui"


def _imported_modules(path: Path) -> set[str]:
    """Every module *path* imports, relative imports resolved."""
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    package = path.parent.relative_to(PACKAGE.parent).parts
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            found.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            base = list(package[: len(package) - node.level + 1]) if node.level else []
            module = ".".join([*base, *([node.module] if node.module else [])])
            found.add(module)
            found.update(  # names that are modules: ``from .. import ui``
                f"{module}.{alias.name}"
                for alias in node.names
                if _is_module(f"{module}.{alias.name}")
            )
    return found


def _is_module(name: str) -> bool:
    *parents, last = name.split(".")
    folder = PACKAGE.parent.joinpath(*parents)
    # exact names: Windows and macOS would find table.py for "Table"
    return folder.is_dir() and bool({last, f"{last}.py"} & set(os.listdir(folder)))


def _qt_free_files(package: str) -> list[Path]:
    return sorted(
        p for p in (PACKAGE / package).rglob("*.py") if not p.is_relative_to(WORKBENCH_UI)
    )


def test_every_package_but_the_app_and_tools_is_qt_free() -> None:
    """Default-deny: a new top-level package is Qt-free unless it is added to QT_PACKAGES."""
    assert {"core", "qsar", "permeability", "macromolecule"} <= set(QT_FREE)


def test_qt_free_packages_do_not_import_qt_or_the_app() -> None:
    offenders: list[str] = []
    for package in QT_FREE:
        for path in _qt_free_files(package):
            for module in _imported_modules(path):
                if any(
                    module == bad or module.startswith(bad + ".") for bad in FORBIDDEN_FOR_QT_FREE
                ):
                    offenders.append(f"{path.relative_to(PACKAGE.parent).as_posix()}: {module}")
    assert not offenders, "Qt-free package imports Qt or the GUI:\n" + "\n".join(offenders)


#: Domain packages sit above core: core never imports them (chemsuite.io, which reads and
#: writes files, sits above core and the sketcher, whose model lays out reactions it writes).
DOMAIN = tuple(p for p in QT_FREE if p != "core")


def _offenders(paths, forbidden) -> list[str]:
    found = []
    for path in paths:
        for module in _imported_modules(path):
            if any(module == bad or module.startswith(bad + ".") for bad in forbidden):
                found.append(f"{path.relative_to(PACKAGE.parent).as_posix()}: {module}")
    return found


def test_core_imports_no_domain_package() -> None:
    offenders = []
    forbidden = [f"chemsuite.{p}" for p in DOMAIN]
    for path in sorted((PACKAGE / "core").rglob("*.py")):
        offenders += _offenders([path], forbidden)
    assert not offenders, "core imports a package above it:\n" + "\n".join(offenders)


def test_the_app_never_imports_a_tool() -> None:
    """Tools plug into the app (the registry in chemsuite.tools lists them); the app reaches a
    tool only through its Tool declaration, never by importing it."""
    found = []
    for path in sorted((PACKAGE / "app").rglob("*.py")):
        for module in _imported_modules(path):
            if module.startswith("chemsuite.tools."):
                found.append(f"{path.relative_to(PACKAGE.parent).as_posix()}: {module}")
    assert not found, "app imports a tool:\n" + "\n".join(found)


def test_importing_core_does_not_load_qt() -> None:
    """Catches indirect imports the static scan cannot see (e.g. via a third-party module).
    Covers core and the file formats above it."""
    code = (
        "import pkgutil, importlib, sys\n"
        "import chemsuite.core, chemsuite.io\n"
        "for package in (chemsuite.core, chemsuite.io):\n"
        "    for m in pkgutil.walk_packages(package.__path__, package.__name__ + '.'):\n"
        "        importlib.import_module(m.name)\n"
        "bad = sorted(n for n in sys.modules if n.split('.')[0] in ('PySide6', 'pyqtgraph'))\n"
        "print(','.join(bad))\n"
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert result.stdout.strip() == "", f"core loaded Qt modules: {result.stdout.strip()}"


#: The workbench's Qt layer uses the app's shell, widgets and 3D base, never the table window
#: or a tool.
WORKBENCH_UI_FORBIDDEN = ("chemsuite.app.document", "chemsuite.app.table", "chemsuite.tools")


def test_the_workbench_reaches_the_table_only_through_the_bridge() -> None:
    """The workbench UI and its engine never import the table (they read proteins through an
    AssetHost, rows through a LinkedRow), nor the UI the table window or a tool."""
    paths = sorted(WORKBENCH_UI.rglob("*.py"))
    offenders = _offenders(paths, (*WORKBENCH_UI_FORBIDDEN, "chemsuite.core.table"))
    engine = sorted(
        p for p in (PACKAGE / "macromolecule").rglob("*.py") if not p.is_relative_to(WORKBENCH_UI)
    )
    offenders += _offenders(engine, ["chemsuite.core.table"])
    assert not offenders, "the workbench reaches past its bridge:\n" + "\n".join(offenders)


#: The bridge's modules for commands that work on structures alone: the standalone viewer runs
#: them through its own host (``tools/macromolecule/host.py``), so they load no table.
HOST_COMMANDS = (
    "align_dialog",
    "common",
    "dialogs",
    "host",
    "inspect_dialog",
    "minimise",
    "minimise_dialog",
    "pharmacophore",
    "pharmacophore_dialog",
    "prepare_dialog",
    "session_files",
    "superpose",
    "superpose_dialog",
)


def test_the_workbench_commands_load_no_table() -> None:
    """Imported, the bridge's structure commands leave the table, the table window and the
    document out: they reach the table only through ``host.ctx``, when there is one."""
    names = [f"chemsuite.tools.macromolecule.{m}" for m in HOST_COMMANDS]
    code = "\n".join(
        [
            "import importlib, sys",
            f"for name in {names!r}:",
            "    importlib.import_module(name)",
            "loaded = ('chemsuite.core.table', 'chemsuite.app.table', 'chemsuite.app.document')",
            "print(','.join(sorted(n for n in sys.modules if n.startswith(loaded))))",
        ]
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert result.stdout.strip() == "", f"the commands loaded: {result.stdout.strip()}"


def test_the_simulation_side_never_loads_the_engines_or_the_table() -> None:
    """chemsuite.simulate describes systems and talks to a worker in OpenMM's own interpreter:
    it never imports OpenMM or OpenFF (they are not in the app's interpreter), the table, or
    the workbench UI."""
    paths = sorted((PACKAGE / "simulate").rglob("*.py"))
    forbidden = ("openmm", "openff", "openmmforcefields", "torch", "chemsuite.core.table",
                 "chemsuite.macromolecule.ui")  # fmt: skip
    offenders = _offenders(paths, forbidden)
    assert paths and not offenders, "chemsuite.simulate imports:\n" + "\n".join(offenders)


def test_the_generative_side_never_loads_reinvent_or_torch() -> None:
    """chemsuite.generate writes REINVENT's config and drives its command line in REINVENT's own
    interpreter: it never imports REINVENT or torch (neither is in the app's interpreter), and it
    never touches the table — the tool builds that from the columns it is handed."""
    paths = sorted((PACKAGE / "generate").rglob("*.py"))
    forbidden = ("reinvent", "torch", "chemsuite.core.table", "chemsuite.macromolecule.ui")
    offenders = _offenders(paths, forbidden)
    assert paths and not offenders, "chemsuite.generate imports:\n" + "\n".join(offenders)


def test_only_the_bridge_imports_the_workbench_ui() -> None:
    """The engine (the rest of chemsuite.macromolecule) and the app never import the workbench UI;
    the table side opens it through its bridge, chemsuite.tools.macromolecule."""
    bridge = PACKAGE / "tools" / "macromolecule"
    standalone = PACKAGE / "workbench"  # the viewer as an application of its own
    found = []
    for path in sorted(PACKAGE.rglob("*.py")):
        if not any(path.is_relative_to(p) for p in (WORKBENCH_UI, bridge, standalone)):
            found += _offenders([path], ["chemsuite.macromolecule.ui"])
    assert not found, "imports the workbench UI from outside its bridge:\n" + "\n".join(found)


#: The application's layers, lowest first: a subpackage of chemsuite.app imports only its own
#: package and those in lower layers. ``app/main.py``, the entry point, sits above them all.
APP_LAYERS = (
    ("shell", "render3d"),  # what every window uses; the 3D base
    ("widgets",),  # shared widgets
    ("sketcher", "plots", "viewer"),  # editors and panels any window opens
    ("table",),  # the table view and its filters
    ("document",),  # the table window, which assembles all of the above
)


def test_the_app_layers_point_down() -> None:
    rank = {name: i for i, layer in enumerate(APP_LAYERS) for name in layer}
    app = PACKAGE / "app"
    assert {p.name for p in app.iterdir() if (p / "__init__.py").is_file()} == set(rank), (
        "add the new chemsuite.app subpackage to APP_LAYERS"
    )
    offenders = []
    for name, own in rank.items():
        for path in sorted((app / name).rglob("*.py")):
            for module in _imported_modules(path):
                parts = module.split(".")
                if parts[:2] != ["chemsuite", "app"] or len(parts) < 3 or parts[2] == name:
                    continue
                if parts[2] in rank and rank[parts[2]] >= own:
                    offenders.append(f"{path.relative_to(PACKAGE.parent).as_posix()}: {module}")
    assert not offenders, "imports a chemsuite.app layer at or above its own:\n" + "\n".join(
        offenders
    )


#: The standalone viewer never imports the table window, the table, the table app's start or a
#: tool: of the bridge, only the structure commands (HOST_COMMANDS).
STANDALONE_FORBIDDEN = (
    "chemsuite.app.document",
    "chemsuite.app.table",
    "chemsuite.app.main",
    "chemsuite.core.table",
)


def test_the_standalone_viewer_runs_without_the_table() -> None:
    """chemsuite.workbench imports the shell, widgets, 3D base, the workbench and the bridge's
    structure commands only; imported, it leaves the table and the table window out."""
    paths = sorted((PACKAGE / "workbench").rglob("*.py"))
    offenders = _offenders(paths, STANDALONE_FORBIDDEN)
    # the package itself shows up for ``from chemsuite.tools.macromolecule import common``
    allowed = {f"chemsuite.tools.macromolecule.{m}" for m in HOST_COMMANDS}
    allowed.add("chemsuite.tools.macromolecule")
    for path in paths:
        for module in _imported_modules(path):
            if module.startswith("chemsuite.tools") and module not in allowed:
                offenders.append(f"{path.relative_to(PACKAGE.parent).as_posix()}: {module}")
    assert paths and not offenders, "the standalone viewer imports:\n" + "\n".join(offenders)
    loaded = f"sorted(n for n in sys.modules if n.startswith({STANDALONE_FORBIDDEN!r}))"
    code = "\n".join(
        [
            "import sys",
            "import chemsuite.workbench.main, chemsuite.workbench.window",
            f"print(','.join({loaded}))",
        ]
    )
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert result.stdout.strip() == "", f"the standalone viewer loaded: {result.stdout.strip()}"
