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
from rdkit import Chem

from tests.gui import gui

pytestmark = gui


@pytest.fixture(autouse=True)
def forget_last(monkeypatch):
    """The dialog remembers its settings and the column name for the session, so each test
    starts from the defaults rather than from whatever the one before it typed."""
    from chemsuite.apps.table.tools.conformers import dialog

    monkeypatch.setattr(dialog, "_last", None)
    monkeypatch.setattr(dialog, "_last_output", dialog.OUTPUT_COLUMN)


def _chem(window):
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows(
        {"ID": ["A", "B", "C"], "SMILES": ["CCCCO", "c1ccccc1", "nonsense"]}, undoable=False
    )
    table.convert_column("SMILES", "structure")
    table.history.mark_clean()
    window._install(Workspace(table))
    return window


def test_generate_dialog_end_to_end(window, qtbot) -> None:
    chem = _chem(window)
    assert chem.tool_action("conformers").isEnabled()
    dialog = chem.open_tool("conformers")
    assert dialog.structure.currentText() == "SMILES"
    dialog.count.setValue(3)
    dialog.accept()
    table = chem.workspace.table
    qtbot.waitUntil(lambda: "Conformers" in table, timeout=30_000)
    assert table.kind("Conformers") == "structure"
    assert [table.cell("Conformers", o) for o in table.oids] == ["CCCCO", "c1ccccc1", ""]
    # the structures and nothing else: the count is on each cell's badge and the energies
    # travel with the conformers
    assert "SMILES 3D" not in table
    assert "Conformer Energy Range (kcal/mol)" not in table
    mol = table.column("Conformers").mol(table.slots_of(table.oids[:1])[0])
    assert mol.GetConformer().Is3D()
    assert mol.GetNumConformers() >= 1
    # Running again keeps the earlier results and numbers the new column.
    dialog = chem.open_tool("conformers")
    assert dialog.count.value() == 3  # remembered
    assert dialog.destination.name_field.text() == "Conformers"  # and so is the name
    assert dialog.structure.currentText() == "SMILES", "not the conformers it just made"
    dialog.accept()
    qtbot.waitUntil(lambda: table.history.undo_label == "Generate conformers", timeout=30_000)
    qtbot.wait(50)
    assert "Conformers (2)" in table
    assert table.cell("Conformers", int(table.oids[0])) == "CCCCO"


def test_the_new_column_can_be_named(window, qtbot) -> None:
    """The conformers go into a column the chemist names, "Conformers" unless they say
    otherwise; a blank name falls back to that rather than blocking the run."""
    chem = _chem(window)
    dialog = chem.open_tool("conformers")
    assert dialog.destination.name_field.text() == "Conformers"
    dialog.destination.set_name("  Docking Poses  ")
    assert dialog.output_column() == "Docking Poses", "trimmed"
    dialog.destination.set_name("")
    assert dialog.output_column() == "Conformers", "blank falls back"
    dialog.destination.set_name("Starting Geometries")
    dialog.count.setValue(2)
    dialog.accept()
    table = chem.workspace.table
    qtbot.waitUntil(lambda: "Starting Geometries" in table, timeout=30_000)
    assert table.kind("Starting Geometries") == "structure"
    assert "Conformers" not in table


def test_writing_to_source_regenerates_the_column_in_place(window, qtbot) -> None:
    chem = _chem(window)
    table = chem.workspace.table
    dialog = chem.open_tool("conformers")
    dialog.destination.set_in_place(True)
    assert not dialog.destination.name_field.isVisibleTo(dialog)
    dialog.count.setValue(2)
    dialog.accept()
    qtbot.waitUntil(lambda: table.history.undo_label == "Generate conformers", timeout=30_000)
    assert table.column_names == ["ID", "SMILES"]  # no new column
    slot = table.slots_of(table.oids[:1])[0]
    assert table.column("SMILES").mol(slot).GetConformer().Is3D()
    assert table.cell("SMILES", int(table.oids[2])) == "nonsense"  # not embedded: kept
    table.undo()
    assert not table.column("SMILES").mol(slot).GetNumConformers() or not (
        table.column("SMILES").mol(slot).GetConformer().Is3D()
    )


def test_window_needs_optimization(window) -> None:
    chem = _chem(window)
    dialog = chem.open_tool("conformers")
    dialog.method.setCurrentIndex(dialog.method.findData("etkdg"))
    dialog.force_field.setCurrentIndex(dialog.force_field.findData(None))
    assert not dialog.use_window.isEnabled()
    assert dialog.settings().energy_window is None and dialog.settings().optimize is None
    dialog.reject()


def test_conforge_choice(window, monkeypatch) -> None:
    from chemsuite.chem.conformers import conforge

    chem = _chem(window)
    dialog = chem.open_tool("conformers")
    if conforge.available():  # the default wherever cdpkit is installed
        assert dialog.method.currentData() == "conforge"
    index = dialog.method.findData("conforge")
    dialog.method.setCurrentIndex(index)
    dialog.force_field.setCurrentIndex(dialog.force_field.findData(None))
    # CONFORGE has its own force field and no seed; its energy window is off by default but
    # still applies when it is ticked
    assert not dialog.force_field.isEnabled() and not dialog.seed.isEnabled()
    assert dialog.use_window.isEnabled()
    assert dialog.settings().method == "conforge"
    dialog.use_window.setChecked(True)
    settings = dialog.settings()
    assert settings.method == "conforge" and settings.energy_window == dialog.window.value()
    dialog.reject()
    # without cdpkit the choice is there but disabled
    monkeypatch.setattr(conforge, "available", lambda: False)
    dialog = chem.open_tool("conformers")
    assert not dialog.method.model().item(index).isEnabled()
    assert dialog.method.currentData() == "etkdg"
    dialog.reject()


def test_defaults(monkeypatch) -> None:
    from chemsuite.apps.table.tools.conformers.dialog import default_settings
    from chemsuite.chem.conformers import conforge, defaults

    # the dialog opens on the shared defaults, which shape alignment and docking use too
    assert default_settings is defaults.default_settings
    # 50 conformers with no energy window, by either generator: the bench's most accurate
    # settings that cost no more time than 10 did (docs/conformers/bench.md)
    monkeypatch.setattr(conforge, "available", lambda: True)
    assert default_settings().method == "conforge"
    assert default_settings().count == 50 and default_settings().energy_window is None
    monkeypatch.setattr(conforge, "available", lambda: False)
    assert default_settings().method == "etkdg"
    assert default_settings().count == 50 and default_settings().energy_window is None


def test_export_conformers(window, qtbot, tmp_path) -> None:
    from chemsuite.apps.table.tools.conformers.dialog import OUTPUT_COLUMN

    chem = _chem(window)
    dialog = chem.open_tool("conformers")
    dialog.count.setValue(4)
    dialog.accept()
    table = chem.workspace.table
    qtbot.waitUntil(lambda: OUTPUT_COLUMN in table, timeout=30_000)
    export = chem.open_tool("export_conformers")
    assert export.structure.currentText() == OUTPUT_COLUMN, "the conformers, not their source"
    path = tmp_path / "confs.sdf"
    job = export.export(path)
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    records = list(Chem.SDMolSupplier(str(path), removeHs=False))
    first = table.column(OUTPUT_COLUMN).mol(table.slots_of(table.oids[:1])[0]).GetNumConformers()
    assert len(records) == first + 2  # benzene has one conformer, "nonsense" an empty record
    assert records[-1].GetNumAtoms() == 0
    assert records[0].GetProp("ID") == "A"
    export.hydrogens.set_value("remove")
    job = export.export(path)
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    records = list(Chem.SDMolSupplier(str(path), removeHs=False))
    assert records[0].GetNumAtoms() == 5  # butanol's heavy atoms only
    export.reject()


def test_generating_follows_the_window_order(window, qtbot, monkeypatch) -> None:
    """A sorted table generates top to bottom as it is shown, not in storage order: a run that
    is canceled keeps the rows it finished, and those should be the rows at the top of the
    window rather than a scatter down it."""
    from chemsuite.apps.table.document.tool_api import ToolContext

    chem = _chem(window)
    table = chem.workspace.table
    table.set_sort([("ID", False)])  # C, B, A — the reverse of storage order
    asked: list[list[int]] = []
    real = ToolContext.structure_inputs

    def spy(self, column, oids):
        asked.append([int(o) for o in oids])
        return real(self, column, oids)

    monkeypatch.setattr(ToolContext, "structure_inputs", spy)
    dialog = chem.open_tool("conformers")
    dialog.count.setValue(2)
    dialog.accept()
    qtbot.waitUntil(lambda: "Conformers" in table, timeout=30_000)
    assert asked == [table.oids[::-1].tolist()], "asked for the rows as the window shows them"
    # the results still land on the rows they were generated for
    assert table.cell("Conformers", int(table.oids[0])) == "CCCCO"
    assert table.cell("Conformers", int(table.oids[1])) == "c1ccccc1"
