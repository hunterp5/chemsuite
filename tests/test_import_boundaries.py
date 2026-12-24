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

"""The suite's layout, held: which package may import which.

``chemsuite.apps`` holds the applications (the table, the viewer, extractor), which never
import each other.
What they share never imports an application: ``ui`` (Qt), ``chem`` (chemistry without Qt), ``core``
beneath everything, and ``bridge``, which carries what two applications tell each other. Code is
shared only when two applications use it; until then it is in the one that does.

Every folder scanned must have files in it (:func:`_files`), so a rule whose folder has moved fails
rather than passing on nothing.
"""

from __future__ import annotations

import ast
import os
import subprocess
import sys
from collections.abc import Iterable
from functools import cache
from pathlib import Path

import pytest

from chemsuite.core.suite import APPS

PACKAGE = Path(__file__).resolve().parents[1] / "chemsuite"
ROOT = PACKAGE.parent
TABLE, VIEWER = "chemsuite.apps.table", "chemsuite.apps.viewer"
EXTRACTOR = "chemsuite.apps.extractor"
SHARED = ("chemsuite.ui", "chemsuite.chem", "chemsuite.core", "chemsuite.bridge")

QT = ("PySide6", "shiboken6", "pyqtgraph")
#: All that may use Qt. Everything else, a new package included, is Qt-free.
QT_PARTS = (
    "chemsuite.ui",
    "chemsuite.bridge.local_socket",  # the socket between two programs
    "chemsuite.bridge.meeting",  # and the wait for one to start
    f"{TABLE}.widgets",
    f"{TABLE}.plots",
    f"{TABLE}.browser",
    f"{TABLE}.grid",
    f"{TABLE}.document",
    f"{TABLE}.tools",
    f"{TABLE}.main",
    f"{VIEWER}.ui",
    f"{VIEWER}.commands",
    f"{VIEWER}.main",
    f"{EXTRACTOR}.ui",
    f"{EXTRACTOR}.commands",
    f"{EXTRACTOR}.main",
)


def _module(path: Path) -> str:
    parts = list(path.relative_to(ROOT).with_suffix("").parts)
    return ".".join(parts[:-1] if parts[-1] == "__init__" else parts)


def _files(name: str) -> list[Path]:
    """The files of the package or module *name*, of which there must be some."""
    path = ROOT.joinpath(*name.split("."))
    found = sorted(path.rglob("*.py")) if path.is_dir() else [path.with_suffix(".py")]
    assert found and all(p.is_file() for p in found), f"nothing at {name}: has it moved?"
    return found


def _within(module: str, names: Iterable[str]) -> bool:
    return any(module == name or module.startswith(name + ".") for name in names)


@cache
def _imported_modules(path: Path) -> frozenset[str]:
    """Every module *path* imports, at any depth in it, relative imports resolved."""
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    package = path.parent.relative_to(ROOT).parts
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
    return frozenset(found)


@cache
def _entries(folder: Path) -> frozenset[str]:
    return frozenset(os.listdir(folder)) if folder.is_dir() else frozenset()


def _is_module(name: str) -> bool:
    *parents, last = name.split(".")
    # exact names: Windows and macOS would find table.py for "Table"
    return bool({last, f"{last}.py"} & _entries(ROOT.joinpath(*parents)))


def _offenders(paths: Iterable[Path], forbidden: Iterable[str]) -> list[str]:
    forbidden = tuple(forbidden)
    for name in forbidden:  # a forbidden name that has moved forbids nothing
        assert not name.startswith("chemsuite") or _is_module(name), f"nothing at {name}"
    return [
        f"{path.relative_to(ROOT).as_posix()}: {module}"
        for path in paths
        for module in sorted(_imported_modules(path))
        if _within(module, forbidden)
    ]


# -- the applications and what they share ---------------------------------------------------------


def test_the_layout_is_the_agreed_one() -> None:
    packages = {p.parent.name for p in PACKAGE.glob("*/__init__.py")}
    assert packages == {"apps", "bridge", "ui", "chem", "core"}, "see docs/ARCHITECTURE.md"
    assert {p.parent.name for p in PACKAGE.glob("apps/*/__init__.py")} == {a.id for a in APPS}


def test_the_applications_never_import_each_other() -> None:
    apps = [f"chemsuite.apps.{app.id}" for app in APPS]
    offenders = []
    for app in apps:
        offenders += _offenders(_files(app), [other for other in apps if other != app])
    assert not offenders, "an application imports another:\n" + "\n".join(offenders)


def test_shared_code_never_imports_an_application() -> None:
    offenders = []
    for package in SHARED:
        offenders += _offenders(_files(package), ["chemsuite.apps"])
    assert not offenders, "shared code imports an application:\n" + "\n".join(offenders)


#: What each shared package may use of the others: ``core`` is beneath them all.
MAY_USE = {
    "chemsuite.core": (),
    "chemsuite.chem": ("chemsuite.core",),
    "chemsuite.bridge": ("chemsuite.core",),
    "chemsuite.ui": ("chemsuite.core", "chemsuite.chem"),
}


def test_the_shared_packages_point_down() -> None:
    assert set(MAY_USE) == set(SHARED)
    offenders = []
    for package, below in MAY_USE.items():
        above = [other for other in SHARED if other != package and other not in below]
        offenders += _offenders(_files(package), above)
    assert not offenders, "a shared package imports one above it:\n" + "\n".join(offenders)


def _units() -> list[str]:
    """What is shared as one piece: a package of ``chem``, a module elsewhere."""
    units = {".".join(_module(p).split(".")[:3]) for p in _files("chemsuite.chem")}
    for package in SHARED:
        if package != "chemsuite.chem":
            units |= {_module(p) for p in _files(package) if p.name != "__init__.py"}
    return sorted(units - {"chemsuite.chem"})


def _reached(app: str) -> set[str]:
    """Every module of chemsuite the application *app* uses, directly or not."""
    seen: set[str] = set()
    stack = [_module(p) for p in _files(app)]
    while stack:
        name = stack.pop()
        if name in seen or not _within(name, ["chemsuite"]):
            continue
        seen.add(name)
        path = ROOT.joinpath(*name.split("."))
        path = path / "__init__.py" if path.is_dir() else path.with_suffix(".py")
        if path.is_file():
            stack += _imported_modules(path)
    return seen


def test_code_is_shared_only_when_two_applications_use_it() -> None:
    reached = {app.id: _reached(f"chemsuite.apps.{app.id}") for app in APPS}
    units = _units()
    assert len(units) > 40
    lonely = []
    for unit in units:
        users = [id for id, used in reached.items() if any(_within(m, [unit]) for m in used)]
        if len(users) < 2:
            lonely.append(f"{unit}: {', '.join(users) or 'nobody'}")
    assert not lonely, "move into the one application that uses it:\n" + "\n".join(lonely)


def _loaded(package: str, name: str) -> str:
    """The modules under *name* that are loaded once everything in *package* is imported."""
    code = (
        "import pkgutil, importlib, sys\n"
        f"package = importlib.import_module({package!r})\n"
        "for m in pkgutil.walk_packages(package.__path__, package.__name__ + '.'):\n"
        "    importlib.import_module(m.name)\n"
        f"print(','.join(sorted(n for n in sys.modules if (n + '.').startswith({name + '.'!r}))))"
    )
    run = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    return run.stdout.strip()


@pytest.mark.parametrize("app", [app.id for app in APPS])
def test_an_application_never_loads_another(app) -> None:
    """Catches what the static scan cannot see: a module loaded by its name."""
    loaded = _loaded(f"chemsuite.apps.{app}", "chemsuite.apps").split(",")
    assert {name.split(".")[2] for name in loaded if name.count(".") > 1} == {app}


# -- Qt -------------------------------------------------------------------------------------------


def test_everything_but_the_named_parts_is_qt_free() -> None:
    """Default-deny: a new package is Qt-free unless it is added to QT_PARTS."""
    for part in QT_PARTS:
        _files(part)
    paths = [p for p in _files("chemsuite") if not _within(_module(p), QT_PARTS)]
    free = {_module(p) for p in paths}
    assert {f"{TABLE}.model.table", "chemsuite.chem.io", f"{TABLE}.qsar", f"{VIEWER}.look",
            "chemsuite.bridge.messages"} <= free  # fmt: skip
    offenders = _offenders(paths, (*QT, *QT_PARTS))
    assert not offenders, "Qt-free code imports Qt or a window:\n" + "\n".join(offenders)


def test_importing_the_shared_qt_free_code_does_not_load_qt() -> None:
    """Catches indirect imports the static scan cannot see (e.g. via a third-party module)."""
    for package in ("chemsuite.core", "chemsuite.chem.io"):
        for name in ("PySide6", "pyqtgraph"):
            assert _loaded(package, name) == "", f"{package} loads {name}"


# -- inside the applications ----------------------------------------------------------------------

#: The Qt layers, lowest first: a package imports only its own and those in lower layers. The
#: table's tools plug in at the top (their registry lists them by name); its ``main`` is above all.
UI_LAYERS = (("shell", "render3d"), ("widgets",), ("sketcher",))
TABLE_LAYERS = (
    ("widgets",),
    ("plots", "browser"),  # editors and panels any window opens
    ("grid",),  # the table view and its filters
    ("document",),  # the table window, which assembles all of the above
    ("tools",),
)
#: The viewer's packages, lowest first: the engine, then its windows, then its commands.
VIEWER_LAYERS = (
    ("qm",),  # the semi-empirical engine: an external program over files, importing nothing above
    ("structure", "density"),  # what is read: a protein, a map
    ("ligands", "align"),
    ("pockets",),  # where a ligand could bind, from the geometry alone
    ("dock", "families", "pharmacophore", "prepare"),
    ("look",),  # what is drawn of it all, still without Qt
    ("workspace",),  # the session and the document
    ("simulate",),  # reads the session's prepared proteins
    ("ui",),
    ("commands",),
)

#: extractor's packages, lowest first: what is read, the structures in it, the document, its
#: window, its commands.
EXTRACTOR_LAYERS = (("pages",), ("tables",), ("recognize",), ("compounds",), ("workspace",),
                    ("ui",), ("commands",))  # fmt: skip


def _points_down(package: str, layers: tuple[tuple[str, ...], ...]) -> None:
    rank = {f"{package}.{name}": i for i, layer in enumerate(layers) for name in layer}
    offenders = []
    for name, own in rank.items():
        above = [other for other, i in rank.items() if i >= own and other != name]
        offenders += _offenders(_files(name), above)
    registry = f": {TABLE}.tools"  # it only lists the tools by name
    offenders = [found for found in offenders if not found.endswith(registry)]
    assert not offenders, "imports a layer at or above its own:\n" + "\n".join(offenders)


def test_the_qt_layers_point_down() -> None:
    folders = {p.parent.name for p in (PACKAGE / "ui").glob("*/__init__.py")}
    assert folders == {name for layer in UI_LAYERS for name in layer}, "add it to UI_LAYERS"
    table = {p.removeprefix(f"{TABLE}.") for p in QT_PARTS if p.startswith(f"{TABLE}.")}
    assert table - {"main"} == {name for layer in TABLE_LAYERS for name in layer}
    _points_down("chemsuite.ui", UI_LAYERS)
    _points_down(TABLE, TABLE_LAYERS)


@pytest.mark.parametrize(
    ("app", "layers"), [(VIEWER, VIEWER_LAYERS), (EXTRACTOR, EXTRACTOR_LAYERS)]
)
def test_an_applications_layers_point_down(app, layers) -> None:
    """An engine has an order, its windows are above it and its commands above these."""
    folders = {p.parent.name for p in ROOT.joinpath(*app.split(".")).glob("*/__init__.py")}
    names = {name for layer in layers for name in layer}
    assert folders == names, "add it to the application's layers"
    _points_down(app, layers)
    offenders = _offenders([p for n in names for p in _files(f"{app}.{n}")], [f"{app}.main"])
    assert not offenders, "imports the application's main:\n" + "\n".join(offenders)


def test_the_simulation_side_never_loads_the_engines() -> None:
    """The viewer's ``simulate`` describes systems and talks to a worker in OpenMM's own
    interpreter: it never imports OpenMM or OpenFF, which are not in the app's interpreter."""
    engines = ("openmm", "openff", "openmmforcefields", "torch")
    offenders = _offenders(_files(f"{VIEWER}.simulate"), engines)
    assert not offenders, "the simulation side imports:\n" + "\n".join(offenders)


def test_the_generative_side_never_loads_reinvent_or_torch() -> None:
    """The table's ``generate`` writes REINVENT's config and drives its command line in REINVENT's
    own interpreter: it never imports REINVENT or torch (neither is in the app's interpreter), and
    it never touches the table: the tool builds that from the columns it is handed."""
    forbidden = ("reinvent", "torch", f"{TABLE}.model.table")
    offenders = _offenders(_files(f"{TABLE}.generate"), forbidden)
    assert not offenders, "generate imports:\n" + "\n".join(offenders)


def _application_imports(path: Path) -> set[str]:
    """The applications a test file imports, at any depth in it."""
    names: set[str] = set()
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"), str(path))):
        if isinstance(node, ast.Import):
            names.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and not node.level:
            names.update(f"{node.module}.{alias.name}" for alias in node.names)
    return {n.split(".")[2] for n in names if n.startswith("chemsuite.apps.") and n.count(".") > 1}


def test_an_applications_tests_leave_the_other_alone() -> None:
    """A test that needs two applications goes in ``tests/bridge``: in either one's folder it
    would run, and could fail, for every change to the other. The viewer's commands are the
    exception: their tests join a viewer to a table's window (``tests/both_apps.py``)."""
    tests = Path(__file__).parent
    assert not _application_imports(tests / "gui.py"), "every GUI test imports tests/gui.py"
    commands = tests / "apps" / "viewer" / "commands"
    crossed = [
        path.relative_to(tests).as_posix()
        for own in (app.id for app in APPS)
        for path in sorted((tests / "apps" / own).rglob("*.py"))
        if commands not in path.parents and _application_imports(path) - {own}
    ]
    assert not crossed, "move these to tests/bridge: " + ", ".join(crossed)
