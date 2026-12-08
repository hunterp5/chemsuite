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

from rdkit import Chem

from tests.gui import gui

pytestmark = gui


def _chem(window):
    from chemsuite.app.document.main_window import Workspace
    from chemsuite.core.table import Table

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
    qtbot.waitUntil(lambda: "SMILES 3D" in table, timeout=30_000)
    assert table.kind("SMILES 3D") == "structure"
    assert [table.cell("SMILES 3D", o) for o in table.oids] == ["CCCCO", "c1ccccc1", ""]
    counts = [table.cell("Conformers", o) for o in table.oids]
    assert counts[1] == "1" and int(counts[0]) >= 1 and counts[2] == ""
    assert "Conformer Energy Range (kcal/mol)" in table
    mol = table.column("SMILES 3D").mol(table.slots_of(table.oids[:1])[0])
    assert mol.GetConformer().Is3D()
    # Running again keeps the earlier results and adds new columns.
    dialog = chem.open_tool("conformers")
    assert dialog.count.value() == 3  # remembered
    dialog.accept()
    qtbot.waitUntil(lambda: table.history.undo_label == "Generate conformers", timeout=30_000)
    qtbot.wait(50)
    assert "SMILES 3D (2)" in table and "Conformers (2)" in table
    assert table.cell("SMILES 3D", int(table.oids[0])) == "CCCCO"


def test_window_needs_optimisation(window) -> None:
    chem = _chem(window)
    dialog = chem.open_tool("conformers")
    dialog.method.setCurrentIndex(dialog.method.findData("etkdg"))
    dialog.force_field.setCurrentIndex(dialog.force_field.findData(None))
    assert not dialog.use_window.isEnabled()
    assert dialog.settings().energy_window is None and dialog.settings().optimize is None
    dialog.reject()


def test_conforge_choice(window, monkeypatch) -> None:
    from chemsuite.conformers import conforge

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
    from chemsuite.conformers import conforge, defaults
    from chemsuite.tools.conformers.dialog import default_settings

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
    from chemsuite.tools.conformers.dialog import output_name

    chem = _chem(window)
    dialog = chem.open_tool("conformers")
    dialog.count.setValue(4)
    dialog.accept()
    table = chem.workspace.table
    qtbot.waitUntil(lambda: output_name("SMILES") in table, timeout=30_000)
    export = chem.open_tool("export_conformers")
    assert export.structure.currentText() == "SMILES 3D"
    path = tmp_path / "confs.sdf"
    job = export.export(path)
    qtbot.waitUntil(lambda: not job.running, timeout=30_000)
    records = list(Chem.SDMolSupplier(str(path), removeHs=False))
    first = int(table.cell("Conformers", int(table.oids[0])))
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
    is cancelled keeps the rows it finished, and those should be the rows at the top of the
    window rather than a scatter down it."""
    from chemsuite.app.document.tools import ToolContext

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
    qtbot.waitUntil(lambda: "SMILES 3D" in table, timeout=30_000)
    assert asked == [table.oids[::-1].tolist()], "asked for the rows as the window shows them"
    # the results still land on the rows they were generated for
    assert table.cell("SMILES 3D", int(table.oids[0])) == "CCCCO"
    assert table.cell("SMILES 3D", int(table.oids[1])) == "c1ccccc1"
