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

import pytest

from tests.gui import gui

pytestmark = gui


@pytest.fixture
def chem(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {"ID": ["A", "B", "C"], "SMILES": ["CCO", "c1ccccc1", "not smiles"]}, undoable=False
    )
    table.convert_column("SMILES", "structure")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def _groups(menu) -> list[list[str]]:
    """*menu*'s visible items, split at its separators."""
    groups: list[list[str]] = [[]]
    for a in menu.actions():
        if a.isSeparator():
            groups.append([])
        elif a.isVisible():
            groups[-1].append(a.text().replace("&", ""))
    return groups


def test_menu_bar_order(window) -> None:
    titles = [a.text().replace("&", "") for a in window.menuBar().actions()]
    assert titles[:6] == ["File", "Edit", "Chemistry", "Data", "Analyze", "Plot"]
    if window.menuBar().isNativeMenuBar():  # macOS: a Protein menu, and Log in a Window menu
        assert titles[6:] == ["Protein", "Window"]
    else:  # Protein, then Log, at the right end of the menu bar
        assert titles[6:] == []
        corner = window.menuBar().cornerWidget()
        buttons = [corner.layout().itemAt(i).widget() for i in range(corner.layout().count())]
        assert [b.text() for b in buttons] == ["Protein", "Log"]
    edit = window.menuBar().actions()[1].menu()
    bottom = [a.text() or "—" for a in edit.actions()][-5:]
    assert bottom == ["&Delete Selection", "—", "&Layout", "—", "&Settings"]
    data, analyze, plot = (window.menuBar().actions()[i].menu() for i in (3, 4, 5))
    # every group in order, the Browser in a section of its own at the bottom
    assert _groups(data) == [
        ["Table", "Lists"],
        ["Standardize Values…", "Bin Values…", "Random"],
        ["Calculator…", "Notepad"],
        ["Search", "Filters", "Macros"],
        ["Browser"],
    ]
    assert _groups(analyze) == [["Scoring", "Dose-Response", "Cluster…"], ["SAR", "QSAR"]]
    assert _groups(plot) == [
        ["Scatter", "Line"],
        ["Bar Chart", "Histogram", "Box Plot", "Waterfall", "Distribution", "Density",
         "Scatter Matrix"],
        ["Pie", "Heatmap", "Radar", "Parallel Coordinates"],
        ["3D Scatter", "3D Landscape"],
        ["Dose-Response", "Ranking Curves", "Observed vs Predicted", "Activity Cliffs…"],
        ["Dimensionality Reduction", "Chemical Space", "MedChem"],
    ]  # fmt: skip
    filters = next(a for a in data.actions() if a.text() == "&Filters")
    assert not filters.isCheckable()  # a plain command that shows or hides the pane
    hidden = window.filter_dock.isHidden()
    filters.trigger()
    assert window.filter_dock.isHidden() != hidden
    assert data.actions()[-1].shortcut().toString() == "Ctrl+Shift+B"


def test_tools_fill_slots_among_menu_commands(window) -> None:
    def visible(menu) -> list[str]:
        return [a.text().replace("&", "") for a in menu.actions() if a.isVisible()]

    menus = {a.text().replace("&", ""): a.menu() for a in window.menuBar().actions()}
    search = next(a.menu() for a in menus["Data"].actions() if a.text() == "&Search")
    assert visible(search)[4:7] == [
        "Structure Search…",
        "Reaction Search…",
        "Clear Highlighting",
    ]

    def submenu(menu, title):
        return next(a.menu() for a in menu.actions() if a.text().replace("&", "") == title)

    assert visible(submenu(menus["Data"], "Random")) == ["Random Numbers…", "Random Rows…"]
    assert visible(submenu(menus["Data"], "Table")) == ["Operations", "Statistics…"]
    space = visible(submenu(menus["Plot"], "Chemical Space"))
    assert space == ["Constellation Plot", "TMAP", "Chemical Space Network"]
    medchem = visible(submenu(menus["Plot"], "MedChem"))
    assert medchem == ["BOILED-Egg…", "Golden Triangle…", "Lipophilic Efficiency (LipE)…"]
    maps = visible(submenu(menus["Plot"], "Dimensionality Reduction"))
    assert maps == [
        "PCA…", "UMAP…", "t-SNE…", "PaCMAP…", "",
        "Self-Organizing Map…", "Generative Topographic Map…",
    ]  # fmt: skip
    operations = [t for t in visible(submenu(submenu(menus["Data"], "Table"), "Operations")) if t]
    assert operations == ["Add Compound…", "Add Rows…", "Add Column…", "Split Column…",
                          "Join Columns…"]  # fmt: skip
    similarity = submenu(menus["Chemistry"], "Similarity")
    assert visible(similarity) == [
        "Fingerprint…", "Pharmacophore", "Substructure…", "3D Shape…", "Diverse Subset…",
    ]  # fmt: skip
    assert visible(submenu(similarity, "Pharmacophore")) == ["Gobbi 2D…", "3D Screen…"]
    assert visible(submenu(menus["Analyze"], "Scoring")) == ["MPO Score…", "Selectivity…"]
    decompose = submenu(menus["Chemistry"], "Decompose")
    assert visible(decompose) == ["R-Group Decomposition…", "Fragments…", "Central Ring…"]
    enumerate_ = submenu(menus["Chemistry"], "Enumerate")
    assert visible(enumerate_) == [
        "Prepare Reagents…",  # before the tool that uses what it prepares
        "R-Groups on a Core…",
        "Fragments…",
    ]
    assert not {"Structure Viewer", "Browser"} & set(visible(menus["Chemistry"]))
    three_d = submenu(menus["Chemistry"], "3D")
    assert visible(three_d) == [
        "Generate Conformers…", "Superpose…", "Ligand Strain…", "Rank Conformers (GFN2)…",
        "Torsion Strain…", "Fix Bad Torsions…",
    ]  # fmt: skip
    top = [a.text().replace("&", "") or "—" for a in menus["Chemistry"].actions()]
    assert top == ["Sketcher…", "—", "Standardize…", "—", "Calculate", "3D", "—", "Similarity",
                   "Reaction", "Retrosynthesis", "Enumerate", "Decompose", "Design"]  # fmt: skip
    assert "Generate Conformers…" not in visible(menus["Chemistry"])
    calculate = submenu(menus["Chemistry"], "Calculate")
    assert visible(calculate) == [
        "Descriptors…",
        "Structural Alerts…",
        "pKa…",
        "Sites of Metabolism…",
    ]
    reaction = submenu(menus["Chemistry"], "Reaction")
    assert visible(reaction) == ["Perform Reaction…", "Parse…"]
    retro = submenu(menus["Chemistry"], "Retrosynthesis")
    assert visible(retro) == ["Perform…", "Browse Routes"]
    assert not {"Preferences…", "Status Bar"} & set(visible(menus["Edit"]))
    edit = visible(menus["Edit"])
    assert "Delete Selection" in edit
    assert not {"Copy Structure As", "Clear Cells", "Edit Structure…", "Lists"} & set(edit)
    assert "View" not in [a.text() for a in menus["Data"].actions()]


def test_registry_builds_the_chemistry_menu(window) -> None:
    action = window.tool_action("descriptors")
    assert action.text() == "Descriptors…"
    assert not action.isEnabled()  # the fixture table has no structures


def test_tool_enabled_once_there_are_structures(chem) -> None:
    assert chem.tool_action("descriptors").isEnabled()


def test_missing_requirement_disables_tool() -> None:
    from chemsuite.apps.table.document.tool_api import Tool

    tool = Tool("x", "X", ("Chemistry",), open=lambda ctx: None, requires=("no_such_module_q",))
    assert tool.missing() == ["no_such_module_q"]


def test_context_skips_rows_deleted_while_running(chem) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext

    ctx = ToolContext(chem)
    table = ctx.table
    oids = table.oids.copy()
    table.remove_rows(oids[1:2])
    names = ctx.apply_results({"N": (oids, [1, 2, 3])}, label="t")
    assert names == {"N": "N"}
    assert [table.cell("N", o) for o in table.oids] == ["1", "3"]
    assert ctx.default_structure_column() == "SMILES"


def test_descriptor_dialog_end_to_end(chem, qtbot) -> None:
    dialog = chem.open_tool("descriptors")
    dialog.set_checked(["MolWt", "FORMULA"])
    assert len(dialog.chosen_keys()) == 2
    dialog.accept()
    table = chem.workspace.table
    qtbot.waitUntil(lambda: "MW" in table and "Formula" in table, timeout=20_000)
    assert [table.cell("MW", o) for o in table.oids] == ["46.07", "78.11", ""]
    assert table.kind("MW") == "number"
    assert table.history.undo_label == "Calculate 2 descriptors"
    # Running again keeps the earlier columns and adds new ones (only the selected row here).
    table.set_cells("MW", table.oids[:1], ["0"])
    chem.workspace.selection.set([int(table.oids[0])], "test")
    dialog = chem.open_tool("descriptors")
    assert dialog.chosen_keys() == ["MolWt", "FORMULA"]  # remembered
    dialog.rows.set_value("selected")
    assert dialog.primary.text() == "Calculate 2 Descriptors for 1 Rows"
    dialog.accept()
    qtbot.waitUntil(lambda: "MW (2)" in table and "Formula (2)" in table, timeout=20_000)
    first = int(table.oids[0])
    assert table.cell("MW", first) == "0" and table.cell("MW (2)", first) == "46.07"
    assert table.cell("MW (2)", int(table.oids[1])) == ""


def test_descriptor_dialog_starts_with_nothing_ticked(chem, monkeypatch) -> None:
    from chemsuite.apps.table.tools.descriptors import dialog as descriptors

    monkeypatch.setattr(descriptors, "_last_keys", descriptors.DEFAULT_KEYS)  # a new session
    dialog = chem.open_tool("descriptors")
    assert dialog.chosen_keys() == [] and not dialog.primary.isEnabled()
    dialog.reject()


def test_descriptor_dialog_never_replaces_a_column(chem, qtbot) -> None:
    table = chem.workspace.table
    table.add_column("TPSA", ["x"] * 3)
    dialog = chem.open_tool("descriptors")
    dialog.set_checked(["TPSA"])
    dialog.accept()
    qtbot.waitUntil(lambda: "TPSA (2)" in table, timeout=20_000)
    assert table.cell("TPSA", int(table.oids[0])) == "x"


def test_descriptor_dialog_writes_scaffolds_as_structures(chem, qtbot) -> None:
    from chemsuite.apps.table.model.table.columns import STRUCTURE

    table = chem.workspace.table
    dialog = chem.open_tool("descriptors")
    dialog.set_checked(["MURCKO", "MURCKO_GENERIC"])
    dialog.accept()
    qtbot.waitUntil(lambda: "Generic Scaffold" in table, timeout=20_000)
    assert table.kind("Murcko Scaffold") == STRUCTURE
    assert table.kind("Generic Scaffold") == STRUCTURE
    benzene = int(table.oids[1])
    assert table.cell("Murcko Scaffold", benzene) == "c1ccccc1"
    assert table.cell("Generic Scaffold", benzene) == "C1CCCCC1"
    assert table.cell("Murcko Scaffold", int(table.oids[0])) == ""  # ethanol has no ring
    dialog = chem.open_tool("descriptors")
    dialog.set_checked(["MURCKO_STRICT", "MURCKO_STRICT_GENERIC"])
    dialog.accept()
    qtbot.waitUntil(lambda: "Strict Generic Scaffold" in table, timeout=20_000)
    assert table.kind("Strict Murcko Scaffold") == STRUCTURE
    assert table.kind("Strict Generic Scaffold") == STRUCTURE


def test_descriptor_dialog_folds_every_group_but_physicochemical(chem) -> None:
    dialog = chem.open_tool("descriptors")
    groups = [dialog.tree.topLevelItem(i) for i in range(dialog.tree.topLevelItemCount())]
    assert [g.text(0) for g in groups if g.isExpanded()] == ["Physicochemical"]
    assert "Scaffolds" in [g.text(0) for g in groups]
    dialog.search.setText("inchi")
    assert [g.text(0) for g in groups if g.isExpanded()] == ["Identifiers"]
    dialog.search.setText("")
    assert [g.text(0) for g in groups if g.isExpanded()] == ["Physicochemical"]
    dialog.reject()


def test_descriptor_dialog_filter_and_presets(chem) -> None:
    dialog = chem.open_tool("descriptors")
    dialog.set_checked(())
    ok = dialog.primary
    assert not ok.isEnabled() and dialog.status.text() == "Tick at least one descriptor."
    dialog.search.setText("inchi")
    visible = [i.text(0) for i in dialog._items() if not i.isHidden()]
    assert visible == ["InChIKey", "InChI"]
    dialog.set_checked(["QED", "MolWt"])
    assert {dialog.selected.item(i).text() for i in range(2)} == {"QED", "MW"}
    mw = next(i for i in range(2) if dialog.selected.item(i).text() == "MW")
    dialog.selected.itemDoubleClicked.emit(dialog.selected.item(mw))
    assert dialog.chosen_keys() == ["QED"] and ok.isEnabled()
    dialog.reject()


def test_tool_menu_shortcut_opens_dialog(chem) -> None:
    from chemsuite.apps.table.tools.descriptors.dialog import DescriptorDialog

    chem.tool_action("descriptors").trigger()
    dialog = chem.findChild(DescriptorDialog)
    assert dialog is not None and dialog.structure.currentText() == "SMILES"
    dialog.reject()


def test_work_that_holds_the_gil_runs_in_a_worker_process(window) -> None:
    import time
    from types import SimpleNamespace

    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.core.jobs import Canceled, CancelToken

    ctx = ToolContext(window)
    job = SimpleNamespace(cancel_token=CancelToken())
    assert ctx.in_process(job, pow, 2, 10) == 1024
    job.cancel_token.cancel()  # a cancel stops the wait at once, the call left to finish
    started = time.monotonic()
    with pytest.raises(Canceled):
        ctx.in_process(job, time.sleep, 5)
    assert time.monotonic() - started < 2


def test_texts_gives_a_label_column_row_for_row(window) -> None:
    """``ToolContext.texts`` is how a tool reads labels, the counterpart of
    ``plotdata.data.numbers`` for floats: tools may not reach into a column themselves."""
    from chemsuite.apps.table.document.tool_api import ToolContext

    table = window.workspace.table
    table.add_column("Series", ["acid", "", "base"])
    ctx = ToolContext(window)
    oids = table.oids
    assert ctx.texts("Series", oids) == ["acid", "", "base"]
    assert ctx.texts("Series", oids[::-1]) == ["base", "", "acid"], "in the order asked for"
    assert ctx.texts("No Such Column", oids) == ["", "", ""], "a missing column is blank"
    assert ctx.texts("", oids) == ["", "", ""]


def test_row_labels_fall_back_to_the_shown_row_number(window) -> None:
    from chemsuite.apps.table.document.tool_api import ToolContext

    table = window.workspace.table
    table.add_column("Series", ["acid", "", "base"])
    ctx = ToolContext(window)
    oids = table.oids
    assert ctx.row_labels("Series", oids[::-1]) == ["base", "", "acid"]
    assert ctx.row_numbers(oids).tolist() == [0, 1, 2]
    from chemsuite.apps.table.model.table.filters import CategoryFilter

    table.set_filter("test", CategoryFilter("Series", frozenset({"acid", "base"})))
    assert ctx.row_numbers(oids).tolist() == [0, -1, 1]
    assert ctx.row_labels(None, oids) == ["Row 1", "(hidden row)", "Row 2"]


def test_in_display_order_follows_the_window_not_storage(chem) -> None:
    """Per-row work that keeps what it finished on a cancel runs in the order the window
    shows, so the finished rows are the ones at the top of it. The row scopes count rows in
    storage order, which a sort does not change."""
    from chemsuite.apps.table.document.tool_api import ToolContext

    table = chem.workspace.table
    ctx = ToolContext(chem)
    oids = table.oids.copy()
    assert ctx.in_display_order(oids).tolist() == oids.tolist(), "unsorted: storage order"

    table.set_sort([("ID", False)])  # C, B, A
    assert ctx.in_display_order(oids).tolist() == oids[::-1].tolist()
    assert ctx.in_display_order(oids[:1]).tolist() == oids[:1].tolist(), "one row is itself"

    from chemsuite.apps.table.model.table.filters import CategoryFilter

    table.set_filter("test", CategoryFilter("ID", frozenset({"A", "C"})))
    # B is hidden, so it is left until after every row on screen rather than dropped
    assert ctx.in_display_order(oids).tolist() == [
        int(oids[2]),
        int(oids[0]),
        int(oids[1]),
    ]
    assert sorted(ctx.in_display_order(oids).tolist()) == sorted(oids.tolist()), "none lost"


def test_a_tool_says_why_it_cannot_run_on_a_table() -> None:
    from chemsuite.apps.table.document.tool_api import Tool
    from chemsuite.apps.table.model.table import Table

    table = Table.from_values({"ID": ["A"]})
    plain = Tool(id="t", title="T", menu=(), open=lambda ctx: None)
    assert plain.unavailable(table) == ""
    drawn = Tool(id="t", title="T", menu=(), open=lambda ctx: None, needs_structures=True)
    assert drawn.unavailable(table) == "Needs a structure column"
    picky = Tool(id="t", title="T", menu=(), open=lambda ctx: None,
                 needs=lambda t: "" if "Points" in t.column_names else "Needs points")  # fmt: skip
    assert picky.unavailable(table) == "Needs points"
    assert picky.unavailable(Table.from_values({"Points": ["1: 2"]})) == ""
