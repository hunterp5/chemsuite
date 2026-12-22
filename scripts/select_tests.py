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
"""The test files a change can affect, for a targeted run (CI on ``dev``, or by hand).

A test file is selected when it changed, when it imports (directly or through other chemsuite
modules) a module that changed, or when it sits in the test folder that mirrors a changed
package. Only import statements count, at any depth in a file: the tool registry
(``chemsuite.apps.table.tools.TOOL_MODULES``) names tools as strings, so a tool's change reaches its
own tests and the tests that go through every registered tool, not every test that opens a main
window. A changed data file also selects the tests that name it. A change that can affect every
test (pytest settings, shared fixtures, the CI workflow) or a file that does not parse selects
everything.

    python scripts/select_tests.py BASE HEAD   # CI: the commits from BASE to HEAD
    python scripts/select_tests.py HEAD        # by hand: the working tree's changes
    python scripts/select_tests.py main        # by hand: everything not yet on main

It prints the test paths (space-separated), or ALL.

The architecture, import-boundary and selection tests are always included.
"""

from __future__ import annotations

import ast
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ALWAYS = (
    "tests/test_architecture.py",
    "tests/test_import_boundaries.py",
    "tests/test_select_tests.py",
)
# a change to any of these can affect every test
EVERYTHING = {
    "pyproject.toml",
    "tests/__init__.py",
    "tests/conftest.py",
    "tests/gui.py",
    "tests/processes.py",
    ".github/workflows/ci.yml",
}
TREES = ("chemsuite/", "tests/")
# how a test reaches every tool in chemsuite.apps.table.tools.TOOL_MODULES
REGISTRY_WORDS = {
    "registered_tools",
    "TOOL_MODULES",
}


def module_name(path: Path) -> str:
    parts = list(path.relative_to(ROOT).with_suffix("").parts)
    if parts[-1] == "__init__":
        parts.pop()
    return ".".join(parts)


def imports(path: Path, modules: set[str]) -> set[str]:
    """The chemsuite modules a file imports (at any depth in it), parents' ``__init__`` too."""
    tree = ast.parse(path.read_text(encoding="utf-8"), str(path))
    here = module_name(path).split(".")
    if path.name != "__init__.py":
        here = here[:-1]
    names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            names.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                base = here[: len(here) - (node.level - 1)]
                stem = ".".join(base + ([node.module] if node.module else []))
            else:
                stem = node.module or ""
            names.add(stem)
            names.update(f"{stem}.{alias.name}" for alias in node.names)
    found: set[str] = set()
    for name in names:
        parts = name.split(".")
        for i in range(1, len(parts) + 1):
            candidate = ".".join(parts[:i])
            if candidate in modules:
                found.add(candidate)
    return found


def git(*args: str) -> list[str]:
    out = subprocess.run(
        ["git", *args], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout
    return [line for line in out.splitlines() if line]


def changed_files(base: str, head: str | None) -> list[str]:
    """What changed from ``base`` to ``head``, or to the working tree (new files too)."""
    if head is not None:
        return git("diff", "--name-only", "--no-renames", f"{base}...{head}")
    return git("diff", "--name-only", "--no-renames", base) + git(
        "ls-files", "--others", "--exclude-standard"
    )


def mentioning(sources: dict[str, Path], words: set[str]) -> set[str]:
    """The test modules (tests, helpers, conftests) whose text names any of ``words``."""
    if not words:
        return set()
    found = set()
    for name, path in sources.items():
        if name.startswith("tests."):
            text = path.read_text(encoding="utf-8")
            if any(word in text for word in words):
                found.add(name)
    return found


def graph() -> tuple[dict[str, Path], dict[str, set[str]]] | None:
    """Every module of chemsuite and the tests (helpers, conftests) and who imports each."""
    sources = {
        module_name(p): p
        for folder in ("chemsuite", "tests")
        for p in (ROOT / folder).rglob("*.py")
    }
    modules = set(sources)
    imported_by: dict[str, set[str]] = defaultdict(set)
    for name, path in sources.items():
        try:
            deps = imports(path, modules)
        except SyntaxError:  # a file that does not parse: no graph to trust
            return None
        for dep in deps:
            imported_by[dep].add(name)
    return sources, imported_by


def seeds(changed: list[str], modules: set[str]) -> tuple[set[str], set[Path]]:
    """The modules a change touches, and the test folders it runs whole."""
    touched: set[str] = set()
    folders: set[Path] = set()
    for name in changed:
        path = ROOT / name
        parts = Path(name).parts
        if parts[0] not in ("chemsuite", "tests"):
            continue
        if path.suffix == ".py" and module_name(path) in modules:
            touched.add(module_name(path))  # a test, a helper or conftest, or a module
        elif parts[0] == "tests":
            if "data" in parts:  # test data: the package's tests
                folders.add(ROOT / parts[0] / parts[1])
        else:  # data, a shader, or a deleted module: everything in its package
            package = ".".join(parts[:-1])
            while package not in modules and "." in package:  # a data folder: its package
                package = package.rsplit(".", 1)[0]
            touched.update(m for m in modules if m == package or m.startswith(package + "."))
        if parts[0] == "chemsuite" and len(parts) > 2:  # the mirrored test folder
            folders.add(ROOT / "tests" / Path(*parts[1:-1]))
    return touched, folders


def spread(touched: set[str], imported_by: dict[str, set[str]]) -> set[str]:
    """The touched modules and everything that imports them, directly or not."""
    affected = set(touched)
    stack = list(touched)
    while stack:
        for user in imported_by[stack.pop()]:
            if user not in affected:
                affected.add(user)
                stack.append(user)
    return affected


def select(changed: list[str]) -> list[str] | None:
    """The test files to run, or None for everything."""
    built = None if any(name in EVERYTHING for name in changed) else graph()
    if built is None:
        return None
    sources, imported_by = built
    touched, folders = seeds(changed, set(sources))
    # a data file a test loads by name (a structure, a golden JSON, a shader)
    data = {Path(n).name for n in changed if not n.endswith(".py") and n.startswith(TREES)}
    touched |= mentioning(sources, data)
    # a tool's module is loaded by name: the tests that go through every registered tool
    if any(m.startswith("chemsuite.apps.table.tools.") for m in touched):
        touched |= mentioning(sources, REGISTRY_WORDS)
    affected = spread(touched, imported_by)
    selected = set(ALWAYS)
    for name, path in sources.items():
        rel = path.relative_to(ROOT).as_posix()
        if not name.startswith("tests."):
            continue
        if path.name.startswith("test_"):
            if name in affected or any(f == path.parent or f in path.parents for f in folders):
                selected.add(rel)
        elif path.name == "conftest.py" and name in affected:  # its folder's fixtures
            selected.update(t.relative_to(ROOT).as_posix() for t in path.parent.rglob("test_*.py"))
    return sorted(selected)


def main(argv: list[str]) -> int:
    if len(argv) not in (2, 3):
        print(__doc__, file=sys.stderr)
        return 2
    base, head = argv[1], argv[2] if len(argv) == 3 else None
    try:
        changed = changed_files(base, head)
    except subprocess.CalledProcessError:  # the base is unknown (a new branch, a force push)
        print("ALL")
        return 0
    chosen = select(changed)
    print("ALL" if chosen is None else " ".join(chosen))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
