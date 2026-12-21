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

"""Simulation ▸ Simulate…: molecular dynamics of a prepared protein (:mod:`.simulate`), in a system
built for it (Build System…) or in one built with the defaults."""

from __future__ import annotations

from PySide6.QtWidgets import QComboBox

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.widgets.dialogs import ToolDialog

from ..prepare.prepare_dialog import proteins, shown_protein
from ..tool import dialog_parent, macromolecule_workspace
from . import simulate
from .simulate_fields import SimulateFields

#: the System choice that builds a new one with the defaults, as one click always has
DEFAULTS = ""


class SimulateDialog(ToolDialog):
    def __init__(self, ctx: ToolContext, system: str | None = None) -> None:
        super().__init__(dialog_parent(ctx), "Simulate", guide="simulate")
        self.ctx = ctx
        self.systems = macromolecule_workspace(ctx).md_systems
        inputs = self.section("Input")
        self.protein = QComboBox()
        for id, name in proteins(ctx):
            self.protein.addItem(name, id)
        record = self.systems.get(system) if system else None
        chosen = record.protein if record is not None else shown_protein(ctx)
        if chosen is not None and self.protein.findData(chosen) >= 0:
            self.protein.setCurrentIndex(self.protein.findData(chosen))
        inputs.row("Protein", self.protein,
                   help="A prepared protein, with its ligands. Metal sites are held by their "
                   "contacts.")  # fmt: skip
        self.system = QComboBox()
        inputs.row("System", self.system,
                   help="The solvated system to run, as Build System… made it: its box, water, "
                   "ions and force fields. Build with Defaults minimizes the complex and puts "
                   "it in a rhombic dodecahedron of TIP3P water, 10 Å around it, with 150 mM "
                   "NaCl, in ff14SB.")  # fmt: skip
        self.fields = SimulateFields(self, simulate.last_settings())
        self._fill_systems(system)
        self.protein.currentIndexChanged.connect(lambda *_: self._fill_systems())
        self.system.currentIndexChanged.connect(lambda *_: self.refresh())
        self.fields.connect(self.refresh)
        self._unsubscribe = self.systems.changed.connect(lambda _key: self._fill_systems())
        self.refresh()

    def _fill_systems(self, chosen: str | None = None) -> None:
        """List the chosen protein's ready systems, newest first, after Build with Defaults;
        *chosen* (None: the one chosen now) selected."""
        chosen = self.system.currentData() if chosen is None else chosen
        protein = self.protein.currentData()
        self.system.blockSignals(True)
        self.system.clear()
        self.system.addItem("Build with Defaults", DEFAULTS)
        for record in reversed(tuple(self.systems)):
            if record.protein == protein and record.ready:
                made = record.made[:16].replace("T", " ")
                self.system.addItem(f"System of {made}" if made else record.key, record.key)
        found = self.system.findData(chosen) if isinstance(chosen, str) else -1
        self.system.setCurrentIndex(max(found, 0))
        self.system.blockSignals(False)
        self.refresh()

    @property
    def chosen_system(self) -> str:
        key = self.system.currentData()
        return key if isinstance(key, str) else DEFAULTS

    def problem(self) -> str:
        protein = self.protein.currentData()
        if not isinstance(protein, str):
            return "There are no proteins in this document"
        settings = self.fields.settings()
        if self.chosen_system:
            return simulate.system_problem(self.ctx, self.chosen_system, settings)
        return simulate.problem(self.ctx, protein, settings)

    def verb(self) -> str:
        name = self.protein.currentText()
        return f"Simulate {name}" if name else "Simulate"

    def run(self):
        protein = self.protein.currentData()
        if not isinstance(protein, str):
            return None
        if self.chosen_system:
            return simulate.simulate_system(self.ctx, self.chosen_system, self.fields.settings())
        return simulate.simulate_protein(self.ctx, protein, self.fields.settings())

    def done(self, result: int) -> None:
        self._unsubscribe()
        self._unsubscribe = lambda: None
        super().done(result)


def open_simulate(ctx: ToolContext, system: str | None = None):
    """Open the Simulate dialog, the built system *system* chosen if given."""
    return ctx.show_dialog(SimulateDialog(ctx, system))
