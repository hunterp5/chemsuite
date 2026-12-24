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
"""Structure ▸ Find Pockets…: where a ligand could bind in one protein, from its geometry.

The clustering's own settings are not offered: ``join`` and the second pass were measured on
the 48 structures of the PocketPicker set and are frozen there
(`docs/pockets/p0-review.md`). What the dialog asks is what belongs to the structure in hand —
whether its cofactors and waters are searched around rather than taken away, and how small a
cluster of alpha spheres still counts as a pocket.
"""

from __future__ import annotations

from PySide6.QtWidgets import QCheckBox, QComboBox, QSpinBox

from chemsuite.apps.viewer.pockets import Options
from chemsuite.ui.widgets.dialogs import ToolDialog

from ..context import ViewerContext
from ..prepare.prepare_dialog import proteins, shown_protein
from ..window import dialog_parent
from . import pockets

#: how few alpha spheres a pocket may be built of, as the dialog lets it be set; 35 is the
#: measured default and the best of the sweep over 10 to 45 on the 48 structures
FEWEST_RANGE = (10, 120)


class FindPocketsDialog(ToolDialog):
    def __init__(self, ctx: ViewerContext) -> None:
        super().__init__(dialog_parent(ctx), "Find Pockets", guide="pockets")
        self.ctx = ctx

        inputs = self.section("Input")
        self.protein = QComboBox()
        for id, name in proteins(ctx):
            self.protein.addItem(name, id)
        chosen = shown_protein(ctx)
        if chosen is not None and self.protein.findData(chosen) >= 0:
            self.protein.setCurrentIndex(self.protein.findData(chosen))
        inputs.row("Protein", self.protein)
        self.hetero = QCheckBox()
        inputs.row("Keep Cofactors", self.hetero,
                   help="Search around the ligands, waters and ions rather than taking them "
                        "away first: for a cofactor that is part of the site. Off, a bound "
                        "structure is searched as the apo form it would be docked "
                        "into")  # fmt: skip

        more = self.section("More Options", collapsed=True)
        self.fewest = QSpinBox()
        self.fewest.setRange(*FEWEST_RANGE)
        self.fewest.setValue(Options().fewest_spheres)
        more.row("Fewest Alpha Spheres", self.fewest,
                 help="How small a cluster of alpha spheres still counts as a pocket. 35 is "
                      "the measured default; lower surfaces shallow sites underneath dozens "
                      "of others")  # fmt: skip

        self.protein.currentIndexChanged.connect(lambda *_: self.refresh())
        self.remember(ctx, "find_pockets", {"hetero": self.hetero, "fewest": self.fewest})
        self.refresh()

    def options(self) -> Options:
        return Options(keep_hetero=self.hetero.isChecked(), fewest_spheres=self.fewest.value())

    def problem(self) -> str:
        if not isinstance(self.protein.currentData(), str):
            return "There are no proteins in this document"
        return ""

    def verb(self) -> str:
        name = self.protein.currentText()
        return f"Find Pockets in {name}" if name else "Find Pockets"

    def run(self):
        protein = self.protein.currentData()
        if not isinstance(protein, str):
            return None
        return pockets.find(self.ctx, protein, self.options())


def open_find_pockets(ctx: ViewerContext):
    return ctx.show_dialog(FindPocketsDialog(ctx))
