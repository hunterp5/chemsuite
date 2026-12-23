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

"""Chemistry ▸ Decompose ▸ Fragments."""

from __future__ import annotations

import pytest

from tests.gui import gui

pytestmark = gui

SMILES = [
    "CC(=O)Nc1ccc(O)cc1",  # paracetamol
    "CC(=O)Nc1ccccc1",  # acetanilide: shares the acetyl
    "c1ccccc1",  # nothing to cut
    "",
]
ACTIVITY = [5.0, 7.0, 6.0, None]


@pytest.fixture
def chem(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {
            "ID": [f"C{i}" for i in range(len(SMILES))],
            "SMILES": SMILES,
            "pIC50": ACTIVITY,
        },
        undoable=False,
    )
    table.convert_column("SMILES", "structure")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def test_fragments_writes_columns_and_a_count(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("fragments")
    assert dialog.primary.text() == "Fragment 4 Rows"
    dialog.panel.setChecked(False)
    dialog.run()
    qtbot.waitUntil(lambda: "BRICS 1" in table.column_names, timeout=20_000)
    para, anilide, benzene, blank = (int(o) for o in table.oids)
    assert table.cell("BRICS 1", para) == "[16*]c1ccc(O)cc1"  # largest first
    assert table.cell("BRICS 2", para) == "[1*]C(C)=O"
    assert table.cell("BRICS Fragments", para) == "2"
    assert table.cell("BRICS 1", benzene) == "c1ccccc1"  # nothing to cut: itself
    assert table.cell("BRICS 1", blank) == ""
    assert table.cell("BRICS Fragments", anilide) == "2"


def test_recap_writes_its_own_columns(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("fragments")
    dialog.method.set_value("recap")
    dialog.panel.setChecked(False)
    dialog.run()
    qtbot.waitUntil(lambda: "RECAP 1" in table.column_names, timeout=20_000)
    para = int(table.oids[0])
    assert table.cell("RECAP 1", para) == "*Nc1ccc(O)cc1"
    assert "BRICS 1" not in table.column_names


def test_plain_attachment_points_drop_the_labels(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("fragments")
    dialog.plain.setChecked(True)
    dialog.panel.setChecked(False)
    dialog.run()
    qtbot.waitUntil(lambda: "BRICS 1" in table.column_names, timeout=20_000)
    assert table.cell("BRICS 1", int(table.oids[0])) == "[*]c1ccc(O)cc1"


def test_smallest_piece_leaves_out_the_little_fragments(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("fragments")
    dialog.min_size.setValue(5)
    dialog.panel.setChecked(False)
    dialog.run()
    qtbot.waitUntil(lambda: "BRICS Fragments" in table.column_names, timeout=20_000)
    para = int(table.oids[0])
    assert table.cell("BRICS Fragments", para) == "1"  # the acetyl is too small now
    assert table.cell("BRICS 1", para) == "[16*]c1ccc(O)cc1"


def test_the_panel_lists_distinct_fragments_with_activity(chem, qtbot) -> None:
    dialog = chem.open_tool("fragments")
    dialog.columns.setChecked(False)
    dialog.activity.setCurrentText("pIC50")
    dialog.run()
    qtbot.waitUntil(lambda: chem.tool_panels.find("fragments") is not None, timeout=20_000)
    panel = chem.tool_panels.find("fragments")
    assert panel.title() == "BRICS Fragments"
    acetyl = next(s for s in panel.stats if s.smiles == "[1*]C(C)=O")
    assert acetyl.count == 2  # paracetamol and acetanilide
    assert acetyl.mean == pytest.approx(6.0)
    assert panel.table.header_text(2) == "Mean pIC50"


def test_selecting_a_fragment_selects_its_compounds(chem, qtbot) -> None:
    dialog = chem.open_tool("fragments")
    dialog.columns.setChecked(False)
    dialog.run()
    qtbot.waitUntil(lambda: chem.tool_panels.find("fragments") is not None, timeout=20_000)
    panel = chem.tool_panels.find("fragments")
    row = next(
        r for r in range(panel.table.rowCount()) if panel.table.row_data(r).smiles == "[1*]C(C)=O"
    )
    panel.table.selectRow(row)
    chosen = panel.select_rows()
    para, anilide = (int(o) for o in chem.workspace.table.oids[:2])
    assert chosen == [para, anilide]
    assert set(chem.workspace.selection.oids) == {para, anilide}


def test_choosing_neither_output_is_refused(chem) -> None:
    dialog = chem.open_tool("fragments")
    dialog.columns.setChecked(False)
    dialog.panel.setChecked(False)
    assert "Choose fragment columns" in dialog.status.text()
    assert not dialog.primary.isEnabled()


def test_central_ring_writes_a_core_and_r_columns(chem, qtbot) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("central-ring")
    assert dialog.primary.text() == "Decompose 4 Rows"
    dialog.run()
    qtbot.waitUntil(lambda: "Core" in table.column_names, timeout=20_000)
    para, anilide, benzene, blank = (int(o) for o in table.oids)
    assert table.cell("Core", para) == "c1cc([*:2])ccc1[*:1]"
    assert {table.cell("R1", para), table.cell("R2", para)} == {"*NC(C)=O", "*O"}
    # acetanilide has one substituent on the same ring
    assert table.cell("Core", anilide) == "c1ccc([*:1])cc1"
    assert table.cell("R1", anilide) == "*NC(C)=O"
    assert table.cell("R2", anilide) == ""
    assert table.cell("Core", benzene) == "c1ccccc1"  # a ring with nothing on it
    assert table.cell("Core", blank) == ""


def test_central_ring_needs_no_core_to_be_entered(chem) -> None:
    dialog = chem.open_tool("central-ring")
    assert not hasattr(dialog, "core")
    assert dialog.primary.isEnabled()


def test_rgroup_library_enumerates_every_combination(chem, qtbot) -> None:
    dialog = chem.open_tool("rgroup-library")
    assert "Enter a core" in dialog.status.text()
    dialog.core.set_text("c1cc([*:2])ccc1[*:1]")
    assert dialog.positions() == (1, 2)
    assert dialog._groups_section.is_row_visible(dialog.sources[1].parentWidget())
    assert not dialog._groups_section.is_row_visible(dialog.sources[2].parentWidget())
    dialog.sources[0].setCurrentText("Typed…")
    dialog.typed[0] = "*Cl\n*C"
    dialog.sources[1].setCurrentText("Typed…")
    dialog.typed[1] = "*OC"
    dialog.refresh()
    assert dialog.primary.text() == "Enumerate 2 Combinations"
    opened = []
    chem.open_table = lambda table, message="", parts=None: opened.append((table, message))
    dialog.run()
    qtbot.waitUntil(lambda: bool(opened), timeout=20_000)
    library, message = opened[0]
    assert library.column_names == ["R1", "R2", "Product"]
    assert "2 products from 2 combinations" in message


def test_rgroup_library_takes_its_substituents_from_a_column(chem, qtbot) -> None:
    table = chem.workspace.table
    chem.open_tool("central-ring").run()
    qtbot.waitUntil(lambda: "R1" in table.column_names, timeout=20_000)
    dialog = chem.open_tool("rgroup-library")
    dialog.core.set_text("c1ccc([*:1])cc1")
    dialog.sources[0].setCurrentText("R1")
    # the labels Central Ring wrote are the ones this takes
    assert "*NC(C)=O" in dialog.groups_for(0)
    assert dialog.primary.isEnabled()


def test_and_h_adds_the_unsubstituted_position(chem) -> None:
    dialog = chem.open_tool("rgroup-library")
    dialog.core.set_text("c1ccc([*:1])cc1")
    dialog.sources[0].setCurrentText("Typed…")
    dialog.typed[0] = "*Cl"
    dialog.refresh()
    assert dialog.groups_for(0) == ["*Cl"]
    dialog.hydrogens[0].setChecked(True)
    assert dialog.groups_for(0) == ["*Cl", "H"]
    assert dialog.primary.text() == "Enumerate 2 Combinations"


def test_the_core_field_turns_a_drawing_into_numbered_attachment_points(chem) -> None:
    """The sketcher is modal, so this checks the converter the field was given: without it the
    field writes a substructure query, whose R-groups match any atom and carry no number."""
    from chemsuite.apps.table.model.structure_input import read_structure
    from chemsuite.apps.table.reactions.rgroup_library import core_from_drawing
    from tests.apps.table.reactions.test_rgroup_library import DRAWN

    dialog = chem.open_tool("rgroup-library")
    assert dialog.core._drawn_text is core_from_drawing
    dialog.core.set_text(core_from_drawing(read_structure(DRAWN).mol))
    assert dialog.positions() == (1,)
    assert "no numbered attachment point" not in dialog.status.text()


def test_a_core_without_attachment_points_is_reported(chem) -> None:
    dialog = chem.open_tool("rgroup-library")
    dialog.core.set_text("c1ccccc1")
    assert "no numbered attachment point" in dialog.status.text()
    assert not dialog.primary.isEnabled()


def _brics(chem, qtbot, smallest: int = 3) -> None:
    table = chem.workspace.table
    dialog = chem.open_tool("fragments")
    dialog.panel.setChecked(False)
    dialog.min_size.setValue(smallest)
    dialog.run()
    qtbot.waitUntil(lambda: "BRICS 1" in table.column_names, timeout=20_000)


def _recombined(chem, qtbot, dialog) -> tuple[list, str]:
    opened: list = []
    chem.open_table = lambda table, message="", parts=None: opened.append((table, message))
    dialog.run()
    qtbot.waitUntil(lambda: bool(opened), timeout=20_000)
    return opened, chem.statusBar().currentMessage()


def test_recombine_asks_for_a_brics_run_first(chem) -> None:
    dialog = chem.open_tool("recombine")
    assert "Run Fragments with BRICS first" in dialog.status.text()
    assert not dialog.primary.isEnabled()


def test_recombine_joins_the_brics_fragments(chem, qtbot) -> None:
    from rdkit import Chem

    _brics(chem, qtbot, smallest=1)  # keeps the [5*]N[5*] linker of the amides
    dialog = chem.open_tool("recombine")
    assert dialog.primary.isEnabled()
    assert "[5*]N[5*]" in dialog.pool()
    dialog.novel.setChecked(False)
    opened, message = _recombined(chem, qtbot, dialog)
    library, _title = opened[0]
    assert library.column_names == ["Product"]
    products = [library.cell("Product", int(o)) for o in library.oids]
    assert Chem.CanonSmiles("CC(=O)Nc1ccc(O)cc1") in products  # paracetamol rebuilt
    assert message.startswith("Recombined 4 fragments into")


def test_recombine_skips_compounds_already_in_the_table(chem, qtbot) -> None:
    from rdkit import Chem

    _brics(chem, qtbot, smallest=1)
    dialog = chem.open_tool("recombine")
    assert dialog.novel.isChecked()
    opened, message = _recombined(chem, qtbot, dialog)
    library, _title = opened[0]
    products = [library.cell("Product", int(o)) for o in library.oids]
    assert Chem.CanonSmiles("CC(=O)Nc1ccc(O)cc1") not in products
    assert "already in the table" in message


def test_a_drug_likeness_preset_fills_the_ranges(chem, qtbot) -> None:
    _brics(chem, qtbot)
    dialog = chem.open_tool("recombine")
    assert not dialog.chosen_limits()
    dialog.preset.setCurrentText("Rule of 5")
    assert dialog.chosen_limits().ranges["MW"] == (None, 500.0)
    dialog.preset.setCurrentText("None")
    assert not dialog.chosen_limits()


def test_a_range_upside_down_is_refused(chem, qtbot) -> None:
    _brics(chem, qtbot)
    dialog = chem.open_tool("recombine")
    low, high = dialog.limits["MW"]
    low.setValue(400.0)
    high.setValue(300.0)
    assert "MW" in dialog.status.text()
    assert not dialog.primary.isEnabled()


# -- Chemistry ▸ Enumerate ▸ Prepare Reagents ---------------------------------------------------
REAGENTS = [
    "CC(=O)Cl",  # acetyl chloride
    "CCC(=O)Cl",  # propionyl chloride
    "ClC(=O)c1ccc(C(=O)Cl)cc1",  # two sites, symmetric
    "c1ccccc1",  # not an acyl chloride
    "",
]


@pytest.fixture
def reagents(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {"ID": [f"R{i}" for i in range(len(REAGENTS))], "Reagents": REAGENTS}, undoable=False
    )
    table.convert_column("Reagents", "structure")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def test_prepare_reagents_writes_a_fragment_column(reagents, qtbot) -> None:
    table = reagents.workspace.table
    dialog = reagents.open_tool("prepare-reagents")
    assert dialog.primary.text() == "Prepare 5 Reagents"
    dialog.output.set_value("columns")
    dialog.run()
    qtbot.waitUntil(lambda: "Fragment" in table.column_names, timeout=20_000)
    acetyl, _propionyl, diacid, benzene, blank = (int(o) for o in table.oids)
    assert table.cell("Fragment", acetyl) == "*C(C)=O"
    assert table.cell("Sites Found", acetyl) == "1"
    assert table.cell("Fragment", diacid) == "*C(=O)c1ccc(C(=O)Cl)cc1"  # the other site is live
    assert table.cell("Sites Found", diacid) == "2"
    assert table.cell("Fragment", benzene) == ""
    assert table.cell("Fragment", blank) == ""
    message = reagents.statusBar().currentMessage()
    assert "2 reagents did not match" in message  # the benzene and the blank
    assert "1 reagent had more than one site" in message


def test_prepare_reagents_opens_a_new_window_of_fragments(reagents, qtbot) -> None:
    dialog = reagents.open_tool("prepare-reagents")
    opened: list = []
    reagents.open_table = lambda table, message="", parts=None: opened.append((table, message))
    dialog.run()
    qtbot.waitUntil(lambda: bool(opened), timeout=20_000)
    prepared, message = opened[0]
    # Fragment first, so handing the saved file back reads the fragments, not the reagents
    assert prepared.column_names == ["Fragment", "Reagent", "Sites Found"]
    assert len(prepared) == 3  # the three acyl chlorides; the symmetric diacid gives one
    assert "3 fragments from 5 reagents" in message


def test_prepare_reagents_reports_a_column_that_does_not_fit(reagents) -> None:
    dialog = reagents.open_tool("prepare-reagents")
    dialog.choice.set_reagent("boronic")  # changing the kind refreshes the dialog
    assert "is a boronic acid or ester" in dialog.status.text()
    assert not dialog.primary.isEnabled()


def test_prepare_reagents_groups_its_kinds_and_describes_them(reagents) -> None:
    from PySide6.QtCore import Qt

    dialog = reagents.open_tool("prepare-reagents")
    assert dialog.choice.itemData(0) is None  # a group heading, not a kind
    assert dialog.choice.reagent().id == "acyl-chloride"  # the first kind is current
    assert "chloride leaves" in dialog.choice.itemData(1, Qt.ItemDataRole.ToolTipRole)


def _library(chem, qtbot, dialog) -> tuple:
    opened: list = []
    chem.open_table = lambda table, message="", parts=None: opened.append((table, message))
    dialog.run()
    qtbot.waitUntil(lambda: bool(opened), timeout=20_000)
    return opened[0]


def test_rgroups_takes_a_position_from_a_prepared_file(chem, qtbot, tmp_path) -> None:
    """The whole point of Prepare Reagents: a file of fragments fills an attachment point."""
    path = tmp_path / "acyl.smi"
    path.write_text("*C(C)=O\n*C(=O)CC\n", encoding="utf-8")
    dialog = chem.open_tool("rgroup-library")
    dialog.core.set_text("C1CCN([*:1])CC1")
    dialog.set_file(0, path)
    assert dialog.sources[0].currentText() == "File: acyl.smi"
    assert dialog.combinations() is None  # not known until the file is read
    assert dialog.primary.text() == "Enumerate"
    assert dialog.primary.isEnabled()
    library, message = _library(chem, qtbot, dialog)
    assert library.column_names == ["R1", "Product"]
    products = {library.cell("Product", int(o)) for o in library.oids}
    assert products == {"CC(=O)N1CCCCC1", "CCC(=O)N1CCCCC1"}  # the amides
    assert "2 products from 2 combinations" in message


def test_rgroups_reads_the_fragments_of_a_prepared_set_not_its_reagents(
    chem, qtbot, tmp_path
) -> None:
    """A saved set lists the reagent beside its fragment; only the fragment can be attached."""
    path = tmp_path / "prepared.csv"
    path.write_text("Reagent,Fragment\nCC(=O)Cl,*C(C)=O\n", encoding="utf-8")
    dialog = chem.open_tool("rgroup-library")
    dialog.core.set_text("C1CCN([*:1])CC1")
    dialog.set_file(0, path)
    library, _message = _library(chem, qtbot, dialog)
    assert library.cell("Product", int(library.oids[0])) == "CC(=O)N1CCCCC1"
    assert library.cell("R1", int(library.oids[0])) == "*C(C)=O"


def test_rgroups_and_h_still_applies_to_a_file(chem, qtbot, tmp_path) -> None:
    path = tmp_path / "acyl.smi"
    path.write_text("*C(C)=O\n", encoding="utf-8")
    dialog = chem.open_tool("rgroup-library")
    dialog.core.set_text("C1CCN([*:1])CC1")
    dialog.set_file(0, path)
    dialog.hydrogens[0].setChecked(True)
    library, _message = _library(chem, qtbot, dialog)
    products = {library.cell("Product", int(o)) for o in library.oids}
    assert products == {"CC(=O)N1CCCCC1", "C1CCNCC1"}  # the amide and the bare core


def test_rgroups_reports_a_file_without_attachment_points(chem, qtbot, tmp_path) -> None:
    path = tmp_path / "raw.smi"
    path.write_text("CC(=O)Cl\nCCC(=O)Cl\n", encoding="utf-8")
    dialog = chem.open_tool("rgroup-library")
    dialog.core.set_text("C1CCN([*:1])CC1")
    dialog.set_file(0, path)
    dialog.run()
    qtbot.waitUntil(lambda: "as a substituent" in chem.statusBar().currentMessage(), timeout=20_000)
    assert "Prepare Reagents" in chem.statusBar().currentMessage()
