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

"""Tools ▸ Simulate…: molecular dynamics of a prepared protein (:mod:`.simulate`)."""

from __future__ import annotations

from PySide6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox, QSpinBox

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.widgets.dialogs import Section, Segmented, ToolDialog

from ..prepare.prepare_dialog import proteins, shown_protein
from ..tool import dialog_parent
from . import simulate
from .simulate import SimulateSettings

#: the time steps offered: 4 fs on heavier hydrogens (the gate's), or 2 fs on true masses
TIME_STEPS = (("4", "4 fs"), ("2", "2 fs"))


def _spin(low: float, high: float, step: float, value: float, suffix: str, decimals: int = 0):
    box = QDoubleSpinBox()
    box.setRange(low, high)
    box.setSingleStep(step)
    box.setDecimals(decimals)
    box.setSuffix(suffix)
    box.setValue(value)
    return box


def platform_box(platform: str, device: int) -> QComboBox:
    """A choice of where a run goes (:func:`.simulate.platform_choices`), *platform* and
    *device* chosen (Auto when this session has not seen them)."""
    box = QComboBox()
    for label, name, index in simulate.platform_choices():
        box.addItem(label, platform_key(name, index))
    found = box.findData(platform_key(platform, device))
    box.setCurrentIndex(max(found, 0))
    return box


def platform_key(platform: str, device: int) -> str:
    """A platform and GPU as one item's data (Qt keeps text as it is)."""
    return f"{platform}|{device}"


def chosen_platform(box: QComboBox) -> tuple[str, int]:
    name, _, device = str(box.currentData() or "|-1").partition("|")
    return name, int(device) if device.lstrip("-").isdigit() else -1


PLATFORM_HELP = ("Where OpenMM runs: Auto takes the fastest that works. The platforms, and "
                 "each GPU where there are several, are listed once OpenMM has run (or "
                 "Edit ▸ Settings ▸ External ▸ Test).")  # fmt: skip


class SimulateFields:
    """The run's settings: the length and temperature in *method*, the rest in *more*."""

    def __init__(self, method: Section, more: Section, settings: SimulateSettings) -> None:
        self.produce = method.row(
            "Production", _spin(0.1, 1000.0, 1.0, settings.produce_ns, " ns", 1),
            help="How long the run goes on after equilibration, writing frames.",
        )  # fmt: skip
        self.temperature = method.row(
            "Temperature", _spin(250.0, 400.0, 5.0, settings.temperature, " K"),
            help="Held by a Langevin thermostat; the pressure is held at 1 bar.",
        )  # fmt: skip
        self.equilibrate = more.row(
            "Equilibration", _spin(0.0, 10000.0, 100.0, settings.equilibrate_ps, " ps"),
            help="After 50 ps of heating, the restraints on the complex are let go in steps "
            "over this time. No frames are written.",
        )  # fmt: skip
        self.timestep = more.row(
            "Time Step", Segmented(TIME_STEPS, f"{settings.timestep_fs:g}"),
            help="4 fs with each hydrogen made 3 amu heavier (its heavy atom lighter by as "
            "much), which the gate measured; or 2 fs with true masses, half as fast.",
        )  # fmt: skip
        self.frame = more.row(
            "Frame Every", _spin(1.0, 1000.0, 5.0, settings.frame_ps, " ps"),
            help="How often production writes a frame.",
        )  # fmt: skip
        self.padding = more.row(
            "Box Padding", _spin(6.0, 30.0, 1.0, settings.padding, " Å"),
            help="Water around the complex in every direction, in a rhombic dodecahedron. "
            "10 Å keeps the protein from meeting its own image.",
        )  # fmt: skip
        self.salt = more.row(
            "Salt", _spin(0.0, 1000.0, 10.0, settings.salt_mm, " mM"),
            help="NaCl added to the water, beside the ions that neutralize the complex.",
        )  # fmt: skip
        self.keep_water = more.row(
            "Water in Frames", QCheckBox("Keep"),
            help="Frames hold the whole box, so the water can be studied later; about ten "
            "times the size of frames of the complex alone.",
        )  # fmt: skip
        self.keep_water.setChecked(settings.keep_water)
        self.seed = QSpinBox()
        self.seed.setRange(0, 2**31 - 1)
        self.seed.setSpecialValueText("Random")
        self.seed.setValue(settings.seed)
        more.row("Seed", self.seed,
                 help="The thermostat's random seed: the same seed on the same machine "
                 "repeats a run. Random gives a different run each time.")  # fmt: skip
        self.platform = more.row("Platform", platform_box(settings.platform, settings.device),
                                 help=PLATFORM_HELP)  # fmt: skip
        self.fields = (self.produce, self.temperature, self.equilibrate, self.frame,
                       self.padding, self.salt, self.seed)  # fmt: skip

    def settings(self) -> SimulateSettings:
        return SimulateSettings(
            produce_ns=float(self.produce.value()),
            temperature=float(self.temperature.value()),
            equilibrate_ps=float(self.equilibrate.value()),
            timestep_fs=float(self.timestep.value()),
            frame_ps=float(self.frame.value()),
            padding=float(self.padding.value()),
            salt_mm=float(self.salt.value()),
            keep_water=self.keep_water.isChecked(),
            seed=int(self.seed.value()),
            platform=chosen_platform(self.platform)[0],
            device=chosen_platform(self.platform)[1],
        )


class SimulateDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(dialog_parent(ctx), "Simulate", guide="simulate")
        self.ctx = ctx
        inputs = self.section("Input")
        self.protein = QComboBox()
        for id, name in proteins(ctx):
            self.protein.addItem(name, id)
        chosen = shown_protein(ctx)
        if chosen is not None and self.protein.findData(chosen) >= 0:
            self.protein.setCurrentIndex(self.protein.findData(chosen))
        inputs.row("Protein", self.protein,
                   help="A prepared protein, with its ligands. It is minimized, put in a box "
                   "of water with ions, heated and equilibrated before production. Metal "
                   "sites are held by their contacts.")  # fmt: skip
        method = self.section("Method")
        more = self.section("More Options", collapsed=True)
        self.fields = SimulateFields(method, more, simulate.last_settings())
        self.protein.currentIndexChanged.connect(lambda *_: self.refresh())
        for field in self.fields.fields:
            field.valueChanged.connect(lambda *_: self.refresh())
        self.refresh()

    def problem(self) -> str:
        protein = self.protein.currentData()
        if not isinstance(protein, str):
            return "There are no proteins in this document"
        return simulate.problem(self.ctx, protein, self.fields.settings())

    def verb(self) -> str:
        name = self.protein.currentText()
        return f"Simulate {name}" if name else "Simulate"

    def run(self):
        protein = self.protein.currentData()
        if not isinstance(protein, str):
            return None
        return simulate.simulate_protein(self.ctx, protein, self.fields.settings())


def open_simulate(ctx: ToolContext):
    return ctx.show_dialog(SimulateDialog(ctx))
