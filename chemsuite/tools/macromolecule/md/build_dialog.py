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

"""Tools ▸ Build System…: a prepared protein minimized and put in a box of water and ions, kept
with the document to look at and simulate (:mod:`.system`)."""

from __future__ import annotations

from PySide6.QtWidgets import QCheckBox, QComboBox

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.widgets.dialogs import Segmented, ToolDialog, inline
from chemsuite.macromolecule.simulate.solvate import (
    CUBE,
    NEGATIVE,
    POSITIVE,
    SHAPE_TITLES,
)
from chemsuite.macromolecule.simulate.spec import EXPLICIT_WATERS, FF14SB, FF19SB, WATER_TITLES

from ..prepare.prepare_dialog import proteins, shown_protein
from ..tool import dialog_parent
from . import system
from .simulate_fields import PLATFORM_HELP, chosen_platform, platform_box, spin
from .system import BuildSettings

#: how the box's size is given: water around the complex, or its edges outright
PADDED, EDGES = "padding", "edges"
SIZES = ((PADDED, "Padding"), (EDGES, "Edges"))
PROTEIN_FORCE_FIELDS = ((FF14SB, "ff14SB"), (FF19SB, "ff19SB"))


def _combo(choices, current: str) -> QComboBox:
    box = QComboBox()
    for key, title in choices:
        box.addItem(title, key)
    box.setCurrentIndex(max(box.findData(current), 0))
    return box


class BuildDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(dialog_parent(ctx), "Build System", guide="build-system")
        self.ctx = ctx
        last = system.last_settings()
        inputs = self.section("Input")
        self.protein = QComboBox()
        for id, name in proteins(ctx):
            self.protein.addItem(name, id)
        chosen = shown_protein(ctx)
        if chosen is not None and self.protein.findData(chosen) >= 0:
            self.protein.setCurrentIndex(self.protein.findData(chosen))
        inputs.row("Protein", self.protein,
                   help="A prepared protein, with its ligands. The parts left out in the "
                   "structures list are left out of the system.")  # fmt: skip

        box = self.section("Solvation")
        self.shape = box.row("Shape", _combo(SHAPE_TITLES.items(), last.shape),
                             help="The periodic box. A rhombic dodecahedron holds 29% less "
                             "water than a cube for the same padding, a truncated octahedron "
                             "23% less.")  # fmt: skip
        self.size = box.row("Size", Segmented(SIZES, EDGES if last.box else PADDED),
                            help="Padding: water around the complex in every direction. "
                            "Edges: a rectangular box of these edges, whatever the "
                            "shape.")  # fmt: skip
        self.padding = box.row("Padding", spin(6.0, 30.0, 1.0, last.padding, " Å"),
                               help="10 Å keeps the protein from its own image.")  # fmt: skip
        edges = last.box or (80.0, 80.0, 80.0)
        self.edges = tuple(spin(20.0, 300.0, 5.0, e, " Å") for e in edges)
        box.row("Edges", inline(*self.edges, width=None),
                help="The box's three edges, a, b and c.")  # fmt: skip
        self.positive = box.row("Cation", _combo([(i, i) for i in POSITIVE], last.positive),
                                help="The positive ion: counter-ion and salt.")  # fmt: skip
        self.negative = box.row("Anion", _combo([(i, i) for i in NEGATIVE], last.negative),
                                help="The negative ion: counter-ion and salt.")  # fmt: skip
        self.salt = box.row("Salt", spin(0.0, 1000.0, 10.0, last.salt_mm, " mM"),
                            help="The ions added beside those that neutralize the complex. "
                            "150 mM by default.")  # fmt: skip
        self.neutralize = box.row("Neutralize", QCheckBox("Neutralize"),
                                  help="Counter-ions that bring the complex's net charge to "
                                  "zero, as PME expects.")  # fmt: skip
        self.neutralize.setChecked(last.neutralize)

        forcefield = self.section("Force Field")
        self.protein_ff = forcefield.row(
            "Protein", _combo(PROTEIN_FORCE_FIELDS, last.protein_ff),
            help="ff14SB was fitted with TIP3P and ff19SB with OPC; another water runs, but "
            "is not what the force field was made with.",
        )  # fmt: skip
        self.water = forcefield.row(
            "Water", _combo([(w, WATER_TITLES[w]) for w in EXPLICIT_WATERS], last.water),
            help="The water model. The 12-6-4 metal model needs TIP3P.",
        )  # fmt: skip

        more = self.section("More Options", collapsed=True)
        self.minimize = more.row("Minimize First", QCheckBox("Minimize"),
                                 help="Minimize the complex in implicit solvent before it "
                                 "goes in the box, as Minimize does.")  # fmt: skip
        self.minimize.setChecked(last.minimize)
        self.platform = more.row("Platform", platform_box(last.platform, -1),
                                 help=PLATFORM_HELP)  # fmt: skip

        self.size.changed.connect(lambda _key: self._sized())
        for field in (self.protein, self.shape, self.positive, self.negative, self.protein_ff,
                      self.water):  # fmt: skip
            field.currentIndexChanged.connect(lambda *_: self.refresh())
        for number in (self.padding, *self.edges, self.salt):
            number.valueChanged.connect(lambda *_: self.refresh())
        self._sized()

    def _sized(self) -> None:
        padded = self.size.value() == PADDED
        self.padding.setEnabled(padded)
        self.shape.setEnabled(padded)
        for edge in self.edges:
            edge.setEnabled(not padded)
        self.refresh()

    def settings(self) -> BuildSettings:
        padded = self.size.value() == PADDED
        return BuildSettings(
            shape=str(self.shape.currentData()) if padded else CUBE,
            padding=float(self.padding.value()),
            box=None if padded else tuple(float(e.value()) for e in self.edges),
            positive=str(self.positive.currentData()),
            negative=str(self.negative.currentData()),
            salt_mm=float(self.salt.value()),
            neutralize=self.neutralize.isChecked(),
            protein_ff=str(self.protein_ff.currentData()),
            water=str(self.water.currentData()),
            minimize=self.minimize.isChecked(),
            platform=chosen_platform(self.platform)[0],
        )

    def problem(self) -> str:
        protein = self.protein.currentData()
        if not isinstance(protein, str):
            return "There are no proteins in this document"
        return system.problem(self.ctx, protein, self.settings())

    def verb(self) -> str:
        name = self.protein.currentText()
        return f"Build {name}" if name else "Build"

    def run(self):
        protein = self.protein.currentData()
        if not isinstance(protein, str):
            return None
        return system.build_system(self.ctx, protein, self.settings())


def open_build(ctx: ToolContext):
    return ctx.show_dialog(BuildDialog(ctx))
