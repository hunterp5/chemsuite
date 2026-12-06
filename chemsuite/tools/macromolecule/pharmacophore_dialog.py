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
"""Tools ▸ Pharmacophore…: build one from the ligand the pocket is showing.

The ligand is the focused one, or the pose of the table's current row, and the dialog follows
the viewer while it is open: focus another ligand, pick different atoms or move to another row
and it builds from that instead. The engine calls are in ``pharmacophore.py`` beside it.
"""

from __future__ import annotations

from PySide6.QtWidgets import QCheckBox, QDoubleSpinBox, QLineEdit

from chemsuite.app.shell.jobs import QUICK
from chemsuite.app.widgets.dialogs import Segmented, ToolDialog
from chemsuite.pharmacophore import receptor

from . import pharmacophore
from .common import dialog_parent
from .host import WorkbenchHost

#: what the hypothesis is built from
POCKET = "pocket"
LIGAND = "ligand"
SELECTION = "selection"


class PharmacophoreDialog(ToolDialog):
    def __init__(self, host: WorkbenchHost) -> None:
        super().__init__(dialog_parent(host), "Build Pharmacophore", guide="pharmacophores")
        self.host = host
        self._stops: list = []

        inputs = self.section("Input")
        self.source = Segmented([(POCKET, "Pocket"), (LIGAND, "Ligand"), (SELECTION, "Selection")])
        inputs.row("From", self.source,
                   help="Pocket: the interactions the ligand makes with the protein, with "
                        "exclusion volumes. Ligand: everything the ligand could do, wherever "
                        "it is. Selection: only the features wholly inside the atoms picked "
                        "in the viewer")  # fmt: skip
        self.name = QLineEdit()
        inputs.row("Name", self.name, help="What the pharmacophore is called in the panel")

        self.more = self.section("More Options", collapsed=True)
        more = self.more
        self.exclusions = QCheckBox()  # the caption says it; a second label would be helper text
        self.exclusions.setChecked(True)
        more.row("Exclusion Volumes", self.exclusions,
                 help="Spheres the protein's atoms fill, which a pose may not enter")  # fmt: skip
        self.radius = QDoubleSpinBox()
        self.radius.setRange(*pharmacophore.RADIUS_RANGE)
        self.radius.setSingleStep(0.1)
        self.radius.setDecimals(1)
        self.radius.setSuffix(" Å")
        self.radius.setValue(receptor.EXCLUSION_RADIUS)
        more.row("Radius", self.radius, help="How wide each exclusion volume is")
        self.reach = QDoubleSpinBox()
        self.reach.setRange(*pharmacophore.REACH_RANGE)
        self.reach.setSingleStep(0.5)
        self.reach.setDecimals(1)
        self.reach.setSuffix(" Å")
        self.reach.setValue(receptor.EXCLUSION_NEAR)
        more.row("Within", self.reach,
                 help="How far from the ligand the protein's atoms become walls")  # fmt: skip
        self.waters = QCheckBox()
        more.row("Water Bridges", self.waters,
                 help="A hydrogen bond through a pocket water, as a feature on the ligand's "
                      "side of it: a water may or may not be kept on binding")  # fmt: skip

        self.source.changed.connect(lambda *_: self._chose())
        self.name.textEdited.connect(self._typed)
        for box in (self.exclusions, self.waters):
            box.toggled.connect(lambda *_: self.refresh())
        for spin in (self.radius, self.reach):
            spin.valueChanged.connect(lambda *_: self.refresh())
        self.exclusions.toggled.connect(self._chose)
        self.remember(host, "build_pharmacophore", {
            "source": self.source,
            "exclusions": self.exclusions,
            "radius": self.radius,
            "reach": self.reach,
            "waters": self.waters,
        })  # fmt: skip
        self._follow()
        self._chose()

    # -- following the viewer -------------------------------------------------------------------
    def _follow(self) -> None:
        """The dialog is not modal, so the ligand under it can change while it is open."""
        workspace = self.host.workspace()
        if workspace.started:
            session = workspace.session()
            for event in (
                session.focusChanged,
                session.selectionChanged,
                session.proteinsChanged,
            ):
                self._stops.append(event.connect(self._seen))
        if self.host.ctx is not None:  # a table document: the current row's pose too
            self._stops.append(self.host.ctx.watch_current(lambda *_: self._seen()))

    def _seen(self, *_args) -> None:
        """The viewer moved on: another ligand, other atoms, another row."""
        self._chose()

    def _typed(self, text: str) -> None:
        """A name the chemist typed is theirs: the suggestion stops following the ligand."""
        self._named = bool(text.strip())
        self.refresh()

    def done(self, result: int) -> None:
        """The window keeps the dialog alive after it closes, so the hooks come off here."""
        for stop in self._stops:
            stop()
        self._stops.clear()
        super().done(result)

    # -- the fields -----------------------------------------------------------------------------
    def _chose(self) -> None:
        held = pharmacophore.pocket(self.host)
        pocket = self.source.value() == POCKET
        more = self.more
        # every option in it is the pocket's: an empty folded section is a header with nothing
        # under it
        more.setVisible(pocket)
        more.set_row_visible(self.exclusions, pocket)
        more.set_row_visible(self.radius, pocket and self.exclusions.isChecked())
        more.set_row_visible(self.reach, pocket and self.exclusions.isChecked())
        more.set_row_visible(self.waters, pocket)
        self._suggested = self._suggest(held)
        if not self.name.text().strip() or not self._named:
            self.name.blockSignals(True)
            self.name.setText(self._suggested)
            self.name.blockSignals(False)
        self.refresh()

    _named = False
    _suggested = ""

    def _suggest(self, held: pharmacophore.Pocket | str) -> str:
        if isinstance(held, str):
            return ""
        kind = {POCKET: "site", LIGAND: "ligand", SELECTION: "part"}[self.source.value()]
        return f"{held.label} {kind}"

    def problem(self) -> str:
        held = pharmacophore.pocket(self.host)
        if isinstance(held, str):
            return held
        if self.source.value() == SELECTION and not held.selected.any():
            return "Select the atoms the features sit on"
        if not self.name.text().strip():
            return "Name the pharmacophore"
        return ""

    def verb(self) -> str:
        return "Build Pharmacophore"

    def run(self):
        held = pharmacophore.pocket(self.host)
        if isinstance(held, str):
            return None
        source = self.source.value()
        name = self.name.text().strip()
        exclusions, waters = self.exclusions.isChecked(), self.waters.isChecked()
        radius, reach = self.radius.value(), self.reach.value()
        host = self.host

        def work(job):
            if source == POCKET:
                return pharmacophore.from_pocket(
                    held,
                    name=name,
                    exclusions=exclusions,
                    radius=radius,
                    reach=reach,
                    water_bridges=waters,
                )
            if source == LIGAND:
                return pharmacophore.from_ligand(held, name=name)
            return pharmacophore.from_selection(held, name=name)

        def done(found) -> None:
            if isinstance(found, str):
                host.show_message(found)
                return
            host.show_message(pharmacophore.keep(host, held.protein, found))

        return host.run(f"Building {name}…", work, done, lane=QUICK)


def open_pharmacophore_dialog(host: WorkbenchHost):
    return host.show_dialog(PharmacophoreDialog(host))
