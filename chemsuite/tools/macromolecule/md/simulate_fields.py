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

"""The Simulate dialog's fields (:class:`SimulateFields`): every condition of a run, the length
and temperature in Method and the rest in folded sections, and the pieces the MD dialogs share
(where a run goes, a number field)."""

from __future__ import annotations

from collections.abc import Sequence

from PySide6.QtCore import QObject, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from chemsuite.app.widgets.dialogs import Segmented, ToolDialog
from chemsuite.macromolecule.simulate.nonbonded import CONSTRAINT_TITLES, NonbondedSpec

from . import simulate
from .simulate import NPT, NVT, SimulateSettings

#: the time steps offered: 4 fs on heavier hydrogens (the gate's), or 2 fs on true masses
TIME_STEPS = (("4", "4 fs"), ("2", "2 fs"))
ENSEMBLES = ((NPT, "NPT"), (NVT, "NVT"))
#: a release step's columns: its share of equilibration, then the restraints' scales
RELEASE_COLUMNS = ("Share", "Others", "Backbone")
#: the most release steps offered
MAX_RELEASE = 8
PLATFORM_HELP = ("Where OpenMM runs: Auto takes the fastest that works. The platforms, and "
                 "each GPU where there are several, are listed once OpenMM has run (or "
                 "Edit ▸ Settings ▸ External ▸ Test).")  # fmt: skip


def spin(low: float, high: float, step: float, value: float, suffix: str, decimals: int = 0):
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


class ReleaseEditor(QWidget):
    """Equilibration's release of the restraints, step by step: each step's share of the time,
    and how much of the restraints the other heavy atoms and the backbone keep in it. A grid of
    number fields, each owned by the editor, a row per step."""

    changed = Signal()

    def __init__(self, steps: Sequence[tuple[float, float, float]]) -> None:
        super().__init__()
        self.grid = QGridLayout()
        self.grid.setContentsMargins(0, 0, 0, 0)
        self.grid.setHorizontalSpacing(6)
        for column, title in enumerate(RELEASE_COLUMNS):
            self.grid.addWidget(QLabel(title, self), 0, column)
        self.rows: list[tuple[QDoubleSpinBox, ...]] = []
        self.add = QPushButton("Add Step", self)
        self.add.setToolTip("Another step at the end, holding nothing.")
        self.add.clicked.connect(self.add_step)
        self.remove = QPushButton("Remove Step", self)
        self.remove.setToolTip("Take away the last step.")
        self.remove.clicked.connect(self.remove_step)
        buttons = QHBoxLayout()
        buttons.setContentsMargins(0, 0, 0, 0)
        buttons.addWidget(self.add)
        buttons.addWidget(self.remove)
        buttons.addStretch(1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addLayout(self.grid)
        layout.addLayout(buttons)
        for step in steps:
            self.append(step)

    def append(self, step: tuple[float, float, float]) -> None:
        row = len(self.rows) + 1  # below the titles
        boxes = []
        for column, value in enumerate(step):
            box = QDoubleSpinBox(self)
            box.setRange(0.0, 1.0)
            box.setSingleStep(0.05)
            box.setDecimals(2)
            box.setValue(value)
            box.valueChanged.connect(self.changed)
            self.grid.addWidget(box, row, column)
            boxes.append(box)
        self.rows.append(tuple(boxes))
        self._buttons()
        self.changed.emit()

    def add_step(self) -> None:
        self.append((0.1, 0.0, 0.0))

    def remove_step(self) -> None:
        if len(self.rows) > 1:
            for box in self.rows.pop():
                self.grid.removeWidget(box)
                box.hide()
                box.deleteLater()
            self._buttons()
            self.changed.emit()

    def _buttons(self) -> None:
        self.add.setEnabled(len(self.rows) < MAX_RELEASE)
        self.remove.setEnabled(len(self.rows) > 1)

    def steps(self) -> tuple[tuple[float, float, float], ...]:
        return tuple((a.value(), b.value(), c.value()) for a, b, c in self.rows)


class SimulateFields(QObject):
    """Every condition of a run, in sections of *dialog*: Method (length, temperature,
    ensemble, pressure), then folded Equilibration, Integrator, Nonbonded, Output and More
    Options. A child of the dialog, so its own connections end with it: a plain object's
    lambda would hold its fields' wrappers past the dialog, for the collector to free later."""

    def __init__(self, dialog: ToolDialog, settings: SimulateSettings) -> None:
        super().__init__(dialog)
        method = dialog.section("Method")
        self.produce = method.row(
            "Production", spin(0.1, 1000.0, 1.0, settings.produce_ns, " ns", 1),
            help="How long the run goes on after equilibration, writing frames.",
        )  # fmt: skip
        self.temperature = method.row(
            "Temperature", spin(250.0, 400.0, 5.0, settings.temperature, " K"),
            help="Held by a Langevin thermostat.",
        )  # fmt: skip
        self.ensemble = method.row(
            "Ensemble", Segmented(ENSEMBLES, settings.ensemble),
            help="NPT holds the pressure with a Monte Carlo barostat, so the box breathes; NVT "
            "keeps the box as it was built.",
        )  # fmt: skip
        self.pressure = method.row(
            "Pressure", spin(0.5, 1000.0, 1.0, settings.pressure, " bar", 1),
            help="The pressure an NPT run is held at. 1 bar by default.",
        )  # fmt: skip
        self.ensemble.changed.connect(self._ensemble)

        heating = dialog.section("Equilibration", collapsed=True)
        self.heat = heating.row(
            "Heating", spin(0.0, 1000.0, 10.0, settings.heat_ps, " ps"),
            help="The complex is warmed to the temperature over this time, every restraint "
            "held in full. 50 ps by default.",
        )  # fmt: skip
        self.heat_from = heating.row(
            "Heat From", spin(1.0, 400.0, 10.0, settings.heat_from, " K"),
            help="Where heating starts. 50 K by default.",
        )  # fmt: skip
        self.equilibrate = heating.row(
            "Equilibration", spin(0.0, 10000.0, 100.0, settings.equilibrate_ps, " ps"),
            help="After heating, the restraints on the complex are let go in the release "
            "steps over this time. No frames are written.",
        )  # fmt: skip
        held = settings.held
        self.held = tuple(
            heating.row(name, spin(0.0, 100.0, 0.5, value, " kcal/mol/Å²", 1), help=text)
            for name, value, text in (
                ("Backbone", held[0], "How hard the backbone's heavy atoms are held where they "
                 "start, before the release scales it. 2 kcal/mol/Å² by default."),
                ("Side Chains", held[1], "How hard the side chains' heavy atoms are held."),
                ("Ligands", held[2], "How hard the ligands' heavy atoms are held."),
                ("Ions", held[3], "How hard the crystal's ions are held."),
            )
        )  # fmt: skip
        self.release = heating.row(
            "Release", ReleaseEditor(settings.release),
            help="Equilibration in steps: each step's share of its time (the shares add up "
            "to 1), and how much of the restraints the other heavy atoms and the backbone "
            "keep (1 all, 0 none). By default every heavy atom is held, then the backbone "
            "alone, then the backbone at a quarter.",
        )  # fmt: skip

        integrator = dialog.section("Integrator", collapsed=True)
        self.timestep = integrator.row(
            "Time Step", Segmented(TIME_STEPS, f"{settings.timestep_fs:g}"),
            help="4 fs with each hydrogen made 3 amu heavier (its heavy atom lighter by as "
            "much), which the gate measured; or 2 fs with true masses, half as fast.",
        )  # fmt: skip
        self.friction = integrator.row(
            "Friction", spin(0.01, 100.0, 0.5, settings.friction, " /ps", 2),
            help="The Langevin thermostat's coupling. 1/ps by default.",
        )  # fmt: skip
        self.barostat_every = QSpinBox()
        self.barostat_every.setRange(1, 10000)
        self.barostat_every.setValue(settings.barostat_every)
        self.barostat_every.setSuffix(" steps")
        integrator.row("Barostat Every", self.barostat_every,
                       help="How often the barostat tries a new box in an NPT run. 25 steps "
                       "by default.")  # fmt: skip

        nonbonded = dialog.section("Nonbonded", collapsed=True)
        bonded = settings.nonbonded
        self.cutoff = nonbonded.row(
            "Cutoff", spin(7.0, 16.0, 0.5, bonded.cutoff, " Å", 1),
            help="Where the direct-space nonbonded forces end; PME takes the rest of the "
            "electrostatics. 10 Å by default.",
        )  # fmt: skip
        self.tolerance = nonbonded.row(
            "Ewald Tolerance", spin(1e-6, 1e-2, 1e-4, bonded.ewald_tolerance, "", 6),
            help="PME's error tolerance: smaller is more exact and slower. 0.0005 by default.",
        )  # fmt: skip
        self.constraints = QComboBox()
        for key, title in CONSTRAINT_TITLES.items():
            self.constraints.addItem(title, key)
        self.constraints.setCurrentIndex(max(self.constraints.findData(bonded.constraints), 0))
        nonbonded.row("Constraints", self.constraints,
                      help="Bonds held at their length. A step over 2 fs needs at least the "
                      "bonds to hydrogen held.")  # fmt: skip
        self.rigid = nonbonded.row(
            "Rigid Water", QCheckBox("Rigid"),
            help="Water held rigid, as the water models were fitted.",
        )  # fmt: skip
        self.rigid.setChecked(bonded.rigid_water)

        output = dialog.section("Output", collapsed=True)
        self.frame = output.row(
            "Frame Every", spin(1.0, 1000.0, 5.0, settings.frame_ps, " ps"),
            help="How often production writes a frame.",
        )  # fmt: skip
        self.keep_water = output.row(
            "Water in Frames", QCheckBox("Keep"),
            help="Frames hold the whole box, so the water can be shown and studied later; "
            "about ten times the size of frames of the complex alone.",
        )  # fmt: skip
        self.keep_water.setChecked(settings.keep_water)

        more = dialog.section("More Options", collapsed=True)
        self.seed = QSpinBox()
        self.seed.setRange(0, 2**31 - 1)
        self.seed.setSpecialValueText("Random")
        self.seed.setValue(settings.seed)
        more.row("Seed", self.seed,
                 help="The thermostat's random seed: the same seed on the same machine "
                 "repeats a run. Random gives a different run each time.")  # fmt: skip
        self.iterations = QSpinBox()
        self.iterations.setRange(0, 100000)
        self.iterations.setSingleStep(500)
        self.iterations.setValue(settings.minimize_iterations)
        more.row("Minimization", self.iterations,
                 help="The most iterations of the minimization in the box of water, before "
                 "heating (0 skips it). The system's own minimization in implicit solvent "
                 "happened when it was built.")  # fmt: skip
        self.platform = more.row("Platform", platform_box(settings.platform, settings.device),
                                 help=PLATFORM_HELP)  # fmt: skip
        self.fields = (
            self.produce, self.temperature, self.pressure, self.heat, self.heat_from,
            self.equilibrate, *self.held, self.friction, self.barostat_every, self.cutoff,
            self.tolerance, self.frame, self.seed, self.iterations,
        )  # fmt: skip
        self._ensemble()

    def _ensemble(self, _key: str = "") -> None:
        npt = self.ensemble.value() == NPT
        self.pressure.setEnabled(npt)
        self.barostat_every.setEnabled(npt)

    def connect(self, refresh) -> None:
        """Call *refresh* whenever a field changes."""
        for field in self.fields:
            field.valueChanged.connect(lambda *_: refresh())
        for choice in (self.ensemble, self.timestep):
            choice.changed.connect(lambda *_: refresh())
        self.constraints.currentIndexChanged.connect(lambda *_: refresh())
        self.release.changed.connect(refresh)

    def settings(self) -> SimulateSettings:
        platform, device = chosen_platform(self.platform)
        return SimulateSettings(
            produce_ns=float(self.produce.value()),
            temperature=float(self.temperature.value()),
            equilibrate_ps=float(self.equilibrate.value()),
            timestep_fs=float(self.timestep.value()),
            frame_ps=float(self.frame.value()),
            keep_water=self.keep_water.isChecked(),
            seed=int(self.seed.value()),
            platform=platform,
            device=device,
            ensemble=self.ensemble.value(),
            pressure=float(self.pressure.value()),
            heat_ps=float(self.heat.value()),
            heat_from=float(self.heat_from.value()),
            held=tuple(float(box.value()) for box in self.held),
            release=self.release.steps(),
            friction=float(self.friction.value()),
            barostat_every=int(self.barostat_every.value()),
            minimize_iterations=int(self.iterations.value()),
            nonbonded=NonbondedSpec(
                cutoff=float(self.cutoff.value()),
                ewald_tolerance=float(self.tolerance.value()),
                constraints=str(self.constraints.currentData()),
                rigid_water=self.rigid.isChecked(),
            ),
        )
