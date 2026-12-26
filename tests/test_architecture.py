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
"""Guards against architecture drift (see docs/ARCHITECTURE.md).

MolManager did not fail in one step: each of its problems (dialogs reaching into the window,
thousands of ``getattr`` fallbacks, a window of 60 mixins) grew one reasonable-looking change
at a time. These tests make each such step visible:

- **Rules** fail on any new breach: tools use the app only through its tool API.
- **Ratchets** hold today's counts as budgets. A change may lower a count (then lower the
  budget here too, so it stays lowered) but never raise it without editing this file, which a
  reviewer sees.
"""

from __future__ import annotations

import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "chemsuite"
TOOLS = PACKAGE / "apps" / "table" / "tools"
#: the viewer's commands, held to the tools' rules
COMMANDS = PACKAGE / "apps" / "viewer" / "commands"


def _sources(folder: Path = PACKAGE) -> dict[str, str]:
    found = {
        path.relative_to(ROOT).as_posix(): path.read_text(encoding="utf-8")
        for path in sorted(folder.rglob("*.py"))
    }
    assert found, f"nothing in {folder}: has it moved?"  # else a rule passes on nothing
    return found


def _count(pattern: str, folder: Path = PACKAGE) -> dict[str, int]:
    regex = re.compile(pattern)
    counts = {name: len(regex.findall(text)) for name, text in _sources(folder).items()}
    return {name: n for name, n in counts.items() if n}


def _over(found: dict[str, int], budget: dict[str, int], default: int = 0) -> list[str]:
    return [
        f"{name}: {n} (budget {budget.get(name, default)})"
        for name, n in sorted(found.items())
        if n > budget.get(name, default)
    ]


# -- rules ----------------------------------------------------------------------------------------

#: The app modules a tool may import. ToolContext (chemsuite.apps.table.document.tool_api) is the
#: API; the rest are shared widgets. Adding one here is an architecture decision: say why in the
#: commit.
TOOL_APP_IMPORTS = {
    "chemsuite.apps.table.document.tool_api",  # Tool, ToolContext: the tool API
    "chemsuite.ui.shell.jobs",  # lane names
    "chemsuite.ui.widgets.dialogs",  # the dialog kit every tool dialog is built on
    "chemsuite.ui.widgets.dialogs.kit",
    "chemsuite.ui.widgets.flow_layout",  # compact combo boxes for narrow panels
    "chemsuite.ui.shell.glyphs",  # toolbar icons
    "chemsuite.ui.shell.metrics",  # the chrome's measurements: one resizable gap everywhere
    "chemsuite.ui.shell.settings_hub",  # read-only settings (fingerprint defaults)
    "chemsuite.apps.table.grid.structure_copy",  # Copy as SMILES / molfile
    "chemsuite.ui.sketcher",  # the structure editor, opened by tools that draw
    "chemsuite.apps.table.plots.panel",  # plots opened by analysis tools
    "chemsuite.apps.table.plots.log_axis",  # the plots' log-axis labels (the dose-response curve)
    "chemsuite.apps.table.browser.panel",  # the Browser, opened by its tool
    "chemsuite.apps.table.widgets.reaction_text",  # the reaction field (shared with a filter card)
    "chemsuite.apps.table.widgets.result_table",  # the sortable results table of analysis panels
    "chemsuite.apps.table.widgets.curve_view",  # the desirability curve (MPO, objectives)
}


#: What of the windows' code the list above is about: the shared Qt and the table's own.
WINDOW_CODE = (
    "chemsuite.ui",
    *(f"chemsuite.apps.table.{p}"
      for p in ("widgets", "plots", "browser", "grid", "document")),
)  # fmt: skip


def _app_imports(path: Path) -> set[str]:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            names = [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom) and node.module:
            if node.level:  # relative: resolve against the file's package
                parts = path.relative_to(ROOT).with_suffix("").parts[: -node.level]
                names = [".".join((*parts, node.module))]
            else:
                names = [node.module]
        else:
            continue
        found.update(n for n in names if any(f"{n}.".startswith(f"{w}.") for w in WINDOW_CODE))
    return found


def test_tools_use_the_app_only_through_its_tool_api() -> None:
    """MolManager's dialogs reached into the window 271 times; tools here get ToolContext and
    a few shared widgets, nothing else of the app."""
    offenders = [
        f"{path.relative_to(ROOT).as_posix()}: {module}"
        for path in sorted([*TOOLS.rglob("*.py"), *COMMANDS.rglob("*.py")])
        for module in sorted(_app_imports(path))
        if module not in TOOL_APP_IMPORTS
    ]
    assert len(_sources(TOOLS)) > 100 and len(_sources(COMMANDS)) > 40
    assert not offenders, (
        "Tools may import only the tool API and shared widgets (TOOL_APP_IMPORTS); use "
        "ToolContext or add a narrow method to it:\n" + "\n".join(offenders)
    )


#: What any tool may import from chemsuite.apps.table.tools besides its own package: the shared
#: package and the bridge's public modules. Code another tool wants moves to
#: chemsuite.apps.table.tools.shared.
SHARED_TOOL_MODULES = (
    "chemsuite.apps.table.tools.shared",
    "chemsuite.apps.table.tools.protein.ligand_refs",  # the table's ligand rows, read by the bridge
    # the viewer's pharmacophores, read by the bridge (the viewer session is the protein tool's
    # document part, so a tool that screens by one reaches it here; H9, 2026-12-23)
    "chemsuite.apps.table.tools.protein.pharmacophore_refs",
)
#: Imports of another tool's internals still to move to chemsuite.apps.table.tools.shared: a
#: ratchet. Empty since Permeability and ADMET were dropped (2026-12-21); nothing goes back in.
TOOL_CROSS_IMPORTS: dict[str, set[str]] = {}


def _tool_imports(path: Path) -> set[str]:
    """The chemsuite.apps.table.tools modules *path* imports (``from package import module``: the
    module)."""
    found: set[str] = set()
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.Import):
            found.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            base = node.module or ""
            if node.level:
                parts = path.relative_to(ROOT).with_suffix("").parts[: -node.level]
                base = ".".join((*parts, *([base] if base else [])))
            for alias in node.names:
                folder = ROOT.joinpath(*base.split("."))
                is_module = (folder / f"{alias.name}.py").is_file() or (
                    folder / alias.name
                ).is_dir()
                found.add(f"{base}.{alias.name}" if is_module else base)
    return {m for m in found if m.startswith("chemsuite.apps.table.tools.")}


def test_tools_import_no_other_tools_internals() -> None:
    """A tool's folder is its own: what two tools share lives in chemsuite.apps.table.tools.shared,
    so changing one tool never breaks another."""
    offenders = []
    for path in sorted(TOOLS.rglob("*.py")):
        name = path.relative_to(ROOT).as_posix()
        parts = path.relative_to(ROOT).parts
        own = ".".join(parts[:5]) if len(parts) > 5 else None  # chemsuite.apps.table.tools.X
        allowed = TOOL_CROSS_IMPORTS.get(name, set())
        for module in sorted(_tool_imports(path)):
            if own and (module == own or module.startswith(own + ".")):
                continue
            if any(module == s or module.startswith(s + ".") for s in SHARED_TOOL_MODULES):
                continue
            if module not in allowed:
                offenders.append(f"{name}: {module}")
    assert not offenders, (
        "a tool imports another tool's internals; move what they share to "
        "chemsuite.apps.table.tools.shared:\n" + "\n".join(offenders)
    )


def test_tools_never_reach_into_the_window() -> None:
    reach = r"ctx\._|\._window\b|main_window"
    found = _count(reach, TOOLS) | _count(reach, COMMANDS)
    assert not found, f"tools reach past ToolContext: {found}"


# -- ratchets -------------------------------------------------------------------------------------

#: Tools reading or writing table columns directly instead of through ToolContext /
#: table.read() / apply_results. Lower these as tools move to the context's helpers.
COLUMN_INTERNALS_IN_TOOLS = {
    "chemsuite/apps/table/tools/retro/dialog.py": 9,
    "chemsuite/apps/table/tools/utilities/calculator.py": 7,  # formulas read whole columns
    "chemsuite/apps/table/tools/shared/library.py": 2,  # blocks read from a file's table
    "chemsuite/apps/table/tools/reactions/common.py": 4,
    "chemsuite/apps/table/tools/medchem/dialog.py": 3,
    "chemsuite/apps/table/tools/sar/matrix_panel.py": 3,
}
#: Tools changing the table other than through ToolContext.apply_results.
DIRECT_WRITES_IN_TOOLS = {
    "chemsuite/apps/table/tools/sar/free_wilson_ui.py": 1,
}


def test_tools_use_the_table_through_the_context() -> None:
    reads = r"\.column\(|slots_of\(|\.blobs\(|\.mol\(|\.obj\(|\.displays\("
    changes = (
        r"table\.(add_rows|set_cells|set_block|add_column|remove_rows|remove_columns|"
        r"convert_column|rename_column)\("
    )
    internals = _count(reads, TOOLS) | _count(reads, COMMANDS)
    writes = _count(changes, TOOLS) | _count(changes, COMMANDS)
    over = _over(internals, COLUMN_INTERNALS_IN_TOOLS) + _over(writes, DIRECT_WRITES_IN_TOOLS)
    assert not over, (
        "Tools should read through ToolContext (structure_inputs, table.read) and write "
        "through ctx.apply_results:\n" + "\n".join(over)
    )


#: Whole-package counts of patterns MolManager drowned in (it had ~2,000 getattr/hasattr
#: fallbacks and 1,088 blind excepts). Each use should be rare and deliberate.
BUDGETS = {
    r"\b(?:getattr|hasattr)\(": 53,
    # 17, agreed with the user on 2026-12-01, for chemsuite/apps/table/generate/score.py: REINVENT
    # runs that scorer with check=True, so anything escaping it aborts a campaign of hours, and a
    # narrower tuple would end one on the first type nobody listed. It catches, logs the reason
    # to the run's own log, and still answers with a well-formed payload.
    r"except\s+(?:Exception|BaseException)\b": 17,
    r"#\s*type:\s*ignore": 29,
}


def test_fallbacks_and_blind_excepts_do_not_grow() -> None:
    over = []
    for pattern, budget in BUDGETS.items():
        total = sum(_count(pattern).values())
        if total > budget:
            over.append(f"{pattern!r}: {total} (budget {budget})")
    assert not over, (
        "Prefer a typed attribute, a protocol or a narrow except over a fallback:\n"
        + "\n".join(over)
    )


#: Line budgets for the files already over MAX_LINES. MolManager's window grew to 60 mixins
#: one method at a time: split a file (as column_actions.py and list_actions.py were split out
#: of the window) rather than raise its budget.
MAX_LINES = 1000
LONG_FILES = {
    "chemsuite/apps/table/document/main_window.py": 1425,
    "chemsuite/apps/table/grid/table_view.py": 975,
}


def test_files_stay_within_their_line_budgets() -> None:
    lines = {name: text.count("\n") for name, text in _sources().items()}
    over = _over(lines, LONG_FILES, default=MAX_LINES)
    assert not over, "split these files (see LONG_FILES):\n" + "\n".join(over)


#: The only modules that start a program with ``subprocess.Popen`` themselves: the registry
#: every other external program goes through, and the desktop notifier, whose short-lived
#: helper hands the message to the system and must outlive nothing.
#: ``apps/table/generate/worker.py``'s match is inside its ``SCRIPT``, which runs in REINVENT's own
#: interpreter, where chemsuite is not importable and ``children.start`` cannot be reached. That
#: worker kills REINVENT on SIGTERM, SIGINT and stdin EOF; a SIGKILL of the worker itself is the
#: one case it cannot cover, and the cancel path stops the worker rather than killing it.
POPEN_MODULES = {
    "chemsuite/core/jobs/children.py",
    "chemsuite/ui/shell/notify.py",
    "chemsuite/apps/table/generate/worker.py",
}


def test_external_programs_start_through_the_registry() -> None:
    """A program started with ``core.jobs.children.start`` ends when chemsuite quits."""
    found = set(_count(r"\bPopen\(")) - POPEN_MODULES
    assert not found, "start these programs with core.jobs.children.start:\n" + "\n".join(
        sorted(found)
    )


def test_the_app_never_uses_cdpkits_pharmacophores() -> None:
    """CDPKit is the pharmacophore engine's benchmark comparator, never the engine (it has no
    wheel on Windows 3.11 or 3.13, macOS Intel or Linux arm). ``CDPL.ConfGen`` is another
    matter: CONFORGE is an offered conformer generator where it installs."""
    found = set(_count(r"CDPL\.Pharm|CDPL import Pharm"))
    assert not found, (
        "pharmacophores are chemsuite's own code (docs/PHARMACOPHORE_PLAN.md); CDPL.Pharm "
        "belongs in scripts/review/pharm_bench.py alone:\n" + "\n".join(sorted(found))
    )


def test_every_resizable_gap_is_the_same_width() -> None:
    """Qt gives a ``QSplitter``'s handle and a ``QMainWindow``'s dock separator different widths
    (4 and 6 px under Fusion), so a panel split inside a pane did not look like one split from
    its neighbor. Every splitter is made by ``ui/shell/metrics.splitter``, which sets the one
    width both use; constructing ``QSplitter`` directly would drift from it again."""
    offenders = [
        path.relative_to(PACKAGE.parent).as_posix()
        for path in sorted(PACKAGE.rglob("*.py"))
        if path.name != "metrics.py" and "QSplitter(" in path.read_text(encoding="utf-8")
    ]
    assert not offenders, (
        "make a splitter with chemsuite.ui.shell.metrics.splitter, so every resizable gap is "
        "the same width:\n" + "\n".join(offenders)
    )


#: Still to move to ui/shell/ask.py: a ratchet, so only shorten it.
PLAIN_PROMPTS = {
    "chemsuite/apps/viewer/ui/density_menu.py",
    "chemsuite/apps/viewer/ui/select_menu.py",
    "chemsuite/apps/viewer/ui/tree.py",
    "chemsuite/apps/viewer/commands/session_files.py",
    "chemsuite/apps/viewer/commands/structures.py",
}


def test_questions_are_asked_in_the_apps_own_prompts() -> None:
    """Qt's message and input boxes say Yes and No, are laid out differently on each OS, and
    need a second box to say that a name is taken; ``ui/shell/ask.py`` has none of that."""
    found = set(_count(r"\bQMessageBox\b|\bQInputDialog\b"))
    offenders = sorted(found - PLAIN_PROMPTS)
    assert not offenders, "ask with chemsuite.ui.shell.ask instead:\n" + "\n".join(offenders)
    done = sorted(PLAIN_PROMPTS - found)
    assert not done, "moved: take these out of PLAIN_PROMPTS:\n" + "\n".join(done)


# Every tool dialog of the table can be recorded into a macro (docs/MACRO_PLAN.md), unless it is
# listed here with the reason. The list only shrinks: see the phases in the plan.
NOT_RECORDABLE = {
    "ApplyModelDialog": "names a model stored in this document",
    "AutoQsarDialog": "fits models into this document's panels",
    "RefineModelDialog": "changes a model this document holds",
    "GtmDialog": "its result is a map panel, which a macro does not record",
    "SomDialog": "its result is a map panel, which a macro does not record",
    "SpaceMapDialog": "its result is a map panel, which a macro does not record",
    "MedChemPlotDialog": "its result is a plot, which a macro does not record",
    "SaliDialog": "its result is a plot, which a macro does not record",
    "FreeWilsonDialog": "its result is a panel, which a macro does not record",
    "HanschDialog": "its result is a panel, which a macro does not record",
    "MmpDialog": "its result is a panel, which a macro does not record",
    "ScaffoldTreeDialog": "its result is a panel, which a macro does not record",
    "FitCurvesDialog": "its result is a panel of curves, which a macro does not record",
    "GenerateDialog": "runs a generative campaign in this document",
    "OptimizeDialog": "runs a generative campaign in this document",
    "TuneDialog": "fine-tunes a model outside the table",
    "RandomNumbersDialog": "writes random numbers, which no replay can repeat",
    "RandomRowsDialog": "picks random rows, which no replay can repeat",
    "TextExportDialog": "recorded as the export it makes",
    "StructureSearchDialog": "recorded as the filter it sets",
    "NumberFormatDialog": "recorded as the column edit it makes",
    "ColumnColorDialog": "recorded as the column edit it makes",
    "SettingsDialog": "changes how a plot is drawn, which a macro does not record",
    "AxesDialog": "changes how a plot is drawn, which a macro does not record",
    "ReferencesDialog": "changes how a plot is drawn, which a macro does not record",
    "AlignDrawingsDialog": "changes how this window draws, not the table",
    "RunMacroDialog": "the macro runner's own dialog",
    "ManageMacrosDialog": "the macro editor",
    "StructureDialog": "asks for one structure inside another dialog",
    "GroupsDialog": "asks for substituents inside another dialog",
    "ToolDialog": "the kit's own base class",
    "_Base": "the split and join dialogs' base class",
    "ImageDialog": "pastes a drawing into one cell",
}


def test_every_tool_dialog_can_be_recorded_or_says_why() -> None:
    """A new table dialog is recordable (``ToolDialog.recordable``) or listed with its reason."""
    bodies: dict[str, tuple[str, str, str]] = {}  # class -> (base, body, where)
    for path in sorted((ROOT / "chemsuite").rglob("apps/table/**/*.py")):
        text = path.read_text(encoding="utf-8")
        for name, base in re.findall(r"^class (\w+)\((\w+)\):", text, re.M):
            body = text.split(f"class {name}({base}):", 1)[1].split("\nclass ", 1)[0]
            bodies[name] = (base, body, str(path.relative_to(ROOT)))

    def is_tool_dialog(name: str, seen: frozenset[str] = frozenset()) -> bool:
        if name == "ToolDialog":
            return True
        base = bodies.get(name, ("", "", ""))[0]
        return bool(base) and name not in seen and is_tool_dialog(base, seen | {name})

    def records(name: str, seen: frozenset[str] = frozenset()) -> bool:
        """Whether the class, or one it inherits from, names its settings for a macro."""
        base, body, _where = bodies.get(name, ("", "", ""))
        return "self.recordable(" in body or (bool(base) and name not in seen
                                              and records(base, seen | {name}))  # fmt: skip

    missing = [
        f"{where} {name}"
        for name, (_base, _body, where) in bodies.items()
        if is_tool_dialog(name) and not records(name) and name not in NOT_RECORDABLE
    ]
    assert not missing, (
        "a table dialog is neither recordable nor listed in NOT_RECORDABLE with a reason: "
        + ", ".join(sorted(missing))
    )
