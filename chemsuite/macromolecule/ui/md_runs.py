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

"""The Simulations pane: the document's MD runs, how each went, Stop for one running, and Play.

The runs are the document's (:class:`~chemsuite.macromolecule.workspace.md_runs.MdRuns`, kept
with it), so the pane redraws whenever they change. A run going in this window also has a live
status, pushed in by whoever started it (:meth:`SimulationsPanel.set_live`): the step, how far
the whole run has got, the temperature and the speed. The pane is told who to ask to stop a run
(*stop*), to show its folder (*show_folder*), to forget it (*forget*) and to play its frames over
its protein or stop playing them (*play*, with *can_play* and *is_playing* to ask), to analyze
it (*analyze*), and to resume a stopped run or extend a finished one from its checkpoint
(*resume* and *extend*, with *can_resume* and *can_extend*), and to draw the box and solvent of
a run playing (*show*, with *shown* and *can_show*), so it knows nothing of the jobs, the table
or the tools.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QHBoxLayout,
    QHeaderView,
    QProgressBar,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
)

from chemsuite.app.shell.metrics import splitter
from chemsuite.app.widgets.panel import ToolPanel
from chemsuite.macromolecule.simulate.dynamics import STEP_TITLES, MdSpec, Phase
from chemsuite.macromolecule.simulate.pipeline import MdRun, resumable
from chemsuite.macromolecule.simulate.restraints import from_records
from chemsuite.macromolecule.workspace.events import Event
from chemsuite.macromolecule.workspace.md_runs import (
    DONE,
    FAILED,
    RUNNING,
    STOPPED,
    MdRunRecord,
    MdRuns,
)

#: the tool that reopens this panel with the document
TOOL_ID = "protein-simulations"
HEADERS = ("Run", "Production", "Status")
DETAIL_HEADERS = ("", "")
#: a run's key is held in its row, under this role
KEY = Qt.ItemDataRole.UserRole
WARNING = "⚠ "


@dataclass(frozen=True)
class Live:
    """How a run going in this window stands now."""

    step: str  # waiting (for another run to end), minimize, solvate, heat, equilibrate, produce
    done_ps: float  # of the whole run
    total_ps: float
    energy: float = 0.0  # kJ/mol
    temperature: float = 0.0  # K
    ns_per_day: float = 0.0

    @property
    def share(self) -> float:
        return min(self.done_ps / self.total_ps, 1.0) if self.total_ps > 0 else 0.0

    def words(self) -> str:
        step = STEP_TITLES.get(self.step, self.step.capitalize())
        if self.step in ("waiting", "minimize", "solvate"):
            return f"{step}…"
        text = f"{step} · {self.done_ps / 1000:.2f} of {self.total_ps / 1000:.2f} ns"
        if self.temperature:
            text += f" · {self.temperature:.0f} K"
        if self.ns_per_day:
            text += f" · {self.ns_per_day:.0f} ns/day"
        return text


def production_ns(record: MdRunRecord) -> float:
    """The production the run was asked for, in ns."""
    produce = record.protocol.get("produce_ps")
    return float(produce) / 1000 if isinstance(produce, (int, float)) else 0.0


def run_of(record: MdRunRecord) -> MdRun | None:
    """How the run went, read from the record (None while running, or failed early)."""
    return MdRun.from_json(record.run) if record.run is not None else None


def status_words(record: MdRunRecord, live: Live | None = None) -> str:
    """The Status column."""
    if record.status == RUNNING:
        return live.words() if live is not None else "Running"
    if record.status == FAILED:
        return "Failed"
    run = run_of(record)
    missing = " (missing)" if record.missing else ""
    if record.status == STOPPED:
        produced = run.produced_ps / 1000 if run is not None else 0.0
        return f"Stopped at {produced:.2f} ns{missing}"
    warned = f" · {len(record.warnings)} to check" if record.warnings else ""
    return f"Done{warned}{missing}" if record.status == DONE else record.status


def details(record: MdRunRecord) -> list[tuple[str, str]]:
    """What the pane says of a run, a (name, value) line each; a value starting with
    :data:`WARNING` is something to check."""
    lines = [("Protein", record.protein)]
    try:
        protocol = MdSpec.from_json(record.protocol) if record.protocol else None
    except ValueError:
        protocol = None
    if protocol is not None:
        step = f"{protocol.timestep_fs:g} fs"
        if protocol.hydrogen_mass:
            step += f", hydrogen mass {protocol.hydrogen_mass:g} amu"
        lines += [
            ("Production", f"{protocol.produce_ps / 1000:g} ns at {protocol.temperature:g} K, "
                           f"a frame every {protocol.frame_ps:g} ps"),
            ("Equilibration", f"{protocol.heat_ps:g} ps heating, "
                              f"{protocol.equilibrate_ps:g} ps with restraints let go"),
            ("Time step", step),
        ]  # fmt: skip
    for held in from_records((record.spec or {}).get("restraints")):
        lines.append(("Restraint", _held(held)))
    for name, when in (("Started", record.started), ("Ended", record.ended)):
        if when:
            lines.append((name, when.replace("T", " ")))
    run = run_of(record)
    if run is not None:
        lines.append(("Box", run.added.words(run.solvation)))
        result = run.result
        if result is not None:
            atoms = f"{result.solvated_atoms:,}" if result.solvated_atoms else "?"
            lines.append(("Atoms", f"{atoms}, {run.complex_atoms:,} of them the complex"))
            frames = result.trajectory
            kept = "the complex only" if frames.stripped else "the whole box"
            lines.append(("Frames", f"{frames.n_frames:,}, {kept}"))
            lines += [(phase.title, _phase(phase)) for phase in result.phases]
            if result.platform:
                device = f" · {result.device}" if result.device else ""
                lines.append(("Platform", result.platform + device))
    if record.status != RUNNING and (at := resumable(record.folder)) is not None:
        lines.append(("Checkpoint", f"at {at.time_ps / 1000:.2f} ns"))
    lines += [("Check", WARNING + text) for text in record.warnings]
    if record.error:
        lines.append(("Error", WARNING + record.error))
    missing = " (missing)" if record.missing and record.status != FAILED else ""
    lines.append(("Folder", record.folder + missing))
    return lines


def _held(restraint) -> str:
    """A restraint the run was held by, in words."""
    text = f"{restraint.title}, {restraint.constant:g} kcal/mol/Å²"
    if restraint.target:
        slack = f" ± {restraint.tolerance:g}" if restraint.tolerance else ""
        text += f" at {restraint.target:g}{slack} Å"
    return text


def _phase(phase: Phase) -> str:
    took = f"{phase.seconds / 60:.1f} min"
    if not phase.ps:  # the minimization before the dynamics
        return took
    text = f"{phase.ps:,.0f} ps in {took}"
    if phase.temperature:
        text += f", {phase.temperature:.0f} K"
    if phase.ns_per_day:
        text += f", {phase.ns_per_day:.0f} ns/day"
    return text


class SimulationsPanel(ToolPanel):
    """Every MD run of the document, newest first; the chosen one's details below."""

    tool_id = TOOL_ID

    def __init__(
        self,
        runs: MdRuns,
        stop: Callable[[str], bool] | None = None,
        show_folder: Callable[[str], None] | None = None,
        forget: Callable[[str], None] | None = None,
        play: Callable[[str], None] | None = None,
        can_play: Callable[[str], bool] | None = None,
        is_playing: Callable[[str], bool] | None = None,
        scene: Event | None = None,
        analyze: Callable[[str], None] | None = None,
        resume: Callable[[str], None] | None = None,
        can_resume: Callable[[str], bool] | None = None,
        extend: Callable[[str], None] | None = None,
        can_extend: Callable[[str], bool] | None = None,
        show: Callable[[str, bool, bool], None] | None = None,
        shown: Callable[[str], tuple[bool, bool]] | None = None,
        can_show: Callable[[str], tuple[bool, bool]] | None = None,
    ) -> None:
        super().__init__()
        self.runs = runs
        self._stop = stop
        self._show_folder = show_folder
        self._forget = forget
        self._play = play
        self._can_play = can_play
        self._is_playing = is_playing
        self._analyze = analyze
        self._resume, self._can_resume = resume, can_resume
        self._extend, self._can_extend = extend, can_extend
        self._show, self._shown, self._can_show = show, shown, can_show
        self._live: dict[str, Live] = {}
        self._disconnects = [runs.changed.connect(lambda _key: self.fill())]
        if scene is not None:  # a run started or stopped playing in the viewer
            self._disconnects.append(scene.connect(self._update))

        self.rows = QTreeWidget()
        self.rows.setHeaderLabels(list(HEADERS))
        self.rows.setRootIsDecorated(False)
        self.rows.setUniformRowHeights(True)
        self.rows.setAlternatingRowColors(True)
        self.rows.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        header = self.rows.header()
        header.setStretchLastSection(False)
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        self.rows.itemSelectionChanged.connect(self._chosen)

        self.progress = QProgressBar()
        self.progress.setRange(0, 1000)
        self.progress.setTextVisible(False)
        self.progress.setVisible(False)

        self.details = QTreeWidget()
        self.details.setHeaderHidden(True)
        self.details.setColumnCount(len(DETAIL_HEADERS))
        self.details.setRootIsDecorated(False)
        self.details.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        self.details.setWordWrap(True)
        self.details.header().setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        self.details.header().setStretchLastSection(True)

        self.stop = QPushButton("Stop")
        self.stop.setToolTip("Stop the run at its next report; the frames written so far stay. "
                             "A stopped run with a checkpoint can be resumed from it.")  # fmt: skip
        self.stop.clicked.connect(self.stop_or_resume)
        self.extend = QPushButton("Extend…")
        self.extend.setToolTip("More production for the run, from its last checkpoint: the "
                               "new frames join its trajectory.")  # fmt: skip
        self.extend.clicked.connect(self.extend_run)
        self.play = QPushButton("Play")
        self.play.setToolTip("Play the run's frames over its protein in the viewer, the models "
                             "bar stepping them; while the run goes, new frames join as they "
                             "are written.")  # fmt: skip
        self.play.clicked.connect(self.play_run)
        self.box = QPushButton("Show Box")
        self.box.setCheckable(True)
        self.box.setToolTip("Draw the periodic box around the protein while the run plays, "
                            "as each frame's box was.")  # fmt: skip
        self.box.clicked.connect(self._toggled)
        self.water = QPushButton("Show Solvent")
        self.water.setCheckable(True)
        self.water.setToolTip("Draw the run's water and ions while it plays, each molecule at "
                              "its image nearest the protein. Only for a run whose frames "
                              "hold its water.")  # fmt: skip
        self.water.clicked.connect(self._toggled)
        self.analyze = QPushButton("Analyze…")
        self.analyze.setToolTip("Measure the run: RMSD and interactions per frame in a table "
                                "of their own, the protein colored by RMSF, and the ligand's "
                                "pose clusters as rows.")  # fmt: skip
        self.analyze.clicked.connect(self.analyze_run)
        self.folder = QPushButton("Show Folder")
        self.folder.setToolTip("Open the folder that holds the run's trajectory and its files.")
        self.folder.clicked.connect(self.show_folder)
        self.remove = QPushButton("Forget")
        self.remove.setToolTip("Take the run off this list; its files stay in their folder.")
        self.remove.clicked.connect(self.forget_run)
        buttons = QHBoxLayout()
        buttons.addWidget(self.stop)
        buttons.addWidget(self.extend)
        buttons.addWidget(self.play)
        buttons.addWidget(self.box)
        buttons.addWidget(self.water)
        buttons.addWidget(self.analyze)
        buttons.addStretch(1)
        buttons.addWidget(self.folder)
        buttons.addWidget(self.remove)

        split = splitter(Qt.Orientation.Vertical)
        split.addWidget(self.rows)
        split.addWidget(self.details)
        split.setStretchFactor(1, 2)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.addWidget(split, 1)
        layout.addWidget(self.progress)
        layout.addLayout(buttons)
        self.fill()

    # -- contents -----------------------------------------------------------------------------
    @property
    def key(self) -> str:
        """The run chosen ("" for none)."""
        items = self.rows.selectedItems()
        found = items[0].data(0, KEY) if items else ""
        return found if isinstance(found, str) else ""

    def fill(self, chosen: str | None = None) -> None:
        """List the runs, newest first, with *chosen* (None: the one chosen now, or the
        newest) selected."""
        chosen = self.key if chosen is None else chosen
        self.rows.blockSignals(True)
        self.rows.clear()
        for record in reversed(tuple(self.runs)):
            started = record.started[:16].replace("T", " ")
            item = QTreeWidgetItem([
                f"{record.protein} · {started}" if started else record.protein,
                f"{production_ns(record):g} ns",
                status_words(record, self._live.get(record.key)),
            ])  # fmt: skip
            item.setData(0, KEY, record.key)
            self.rows.addTopLevelItem(item)
        self.rows.blockSignals(False)
        count = self.rows.topLevelItemCount()
        keys = [self.rows.topLevelItem(i).data(0, KEY) for i in range(count)]
        if keys:
            row = keys.index(chosen) if chosen in keys else 0
            self.rows.setCurrentItem(self.rows.topLevelItem(row))
        self._chosen()
        self.titleChanged.emit(self.title())

    def _chosen(self) -> None:
        record = self.runs.get(self.key)
        self.details.clear()
        if record is not None:
            for name, value in details(record):
                item = QTreeWidgetItem([name, value])
                item.setToolTip(1, value)
                self.details.addTopLevelItem(item)
        self._update()

    def _update(self) -> None:
        record = self.runs.get(self.key)
        live = self._live.get(self.key)
        running = record is not None and record.status == RUNNING and live is not None
        self.progress.setVisible(running)
        if running:
            self.progress.setValue(int(round(live.share * 1000)))
        key = record.key if record is not None else ""
        resumable_ = (not running and bool(key) and self._resume is not None
                      and self._can_resume is not None and self._can_resume(key))  # fmt: skip
        self.stop.setText("Resume" if resumable_ else "Stop")
        self.stop.setEnabled((running and self._stop is not None) or resumable_)
        self.extend.setEnabled(not running and bool(key) and self._extend is not None
                               and self._can_extend is not None
                               and self._can_extend(key))  # fmt: skip
        on = bool(key) and self._is_playing is not None and self._is_playing(key)
        self.play.setText("Stop Playing" if on else "Play")
        framed = bool(key) and self._can_play is not None and self._can_play(key)
        self.play.setEnabled(on or (framed and self._play is not None))
        self.analyze.setEnabled(framed and self._analyze is not None)
        able = self._can_show(key) if on and self._can_show is not None else (False, False)
        drawn = self._shown(key) if on and self._shown is not None else (False, False)
        for button, can, checked in ((self.box, able[0], drawn[0]),
                                     (self.water, able[1], drawn[1])):  # fmt: skip
            button.blockSignals(True)
            button.setChecked(checked)
            button.setEnabled(can and self._show is not None)
            button.blockSignals(False)
        self.folder.setEnabled(record is not None and self._show_folder is not None)
        self.remove.setEnabled(
            record is not None and record.status != RUNNING and self._forget is not None
        )

    def title(self) -> str:
        going = sum(record.status == RUNNING for record in self.runs)
        return f"Simulations · {going} running" if going else "Simulations"

    # -- a run going in this window -----------------------------------------------------------
    def set_live(self, key: str, live: Live) -> None:
        """How the run *key*, going in this window, stands now."""
        self._live[key] = live
        for i in range(self.rows.topLevelItemCount()):
            item = self.rows.topLevelItem(i)
            record = self.runs.get(key)
            if item.data(0, KEY) == key and record is not None:
                item.setText(2, status_words(record, live))
        if key == self.key:
            self._update()

    def end_live(self, key: str) -> None:
        """The run *key* is no longer going in this window."""
        if self._live.pop(key, None) is not None:
            self.fill()

    def live(self, key: str) -> Live | None:
        return self._live.get(key)

    # -- the buttons --------------------------------------------------------------------------
    def stop_run(self) -> bool:
        key = self.key
        if not key or self._stop is None or key not in self._live:
            return False
        stopped = self._stop(key)
        self.stop.setEnabled(False)
        return stopped

    def stop_or_resume(self) -> None:
        """Stop the chosen run if it is going, else resume it from its checkpoint."""
        if self.key in self._live:
            self.stop_run()
        elif self.key and self._resume is not None:
            self._resume(self.key)

    def extend_run(self) -> None:
        if self.key and self._extend is not None:
            self._extend(self.key)

    def play_run(self) -> None:
        """Play the chosen run over its protein, or stop playing it."""
        if self.key and self._play is not None:
            self._play(self.key)
            self._update()

    def _toggled(self) -> None:
        if self.key and self._show is not None:
            self._show(self.key, self.box.isChecked(), self.water.isChecked())
            self._update()

    def analyze_run(self) -> None:
        if self.key and self._analyze is not None:
            self._analyze(self.key)

    def show_folder(self) -> None:
        if self.key and self._show_folder is not None:
            self._show_folder(self.key)

    def forget_run(self) -> None:
        record = self.runs.get(self.key)
        if record is not None and record.status != RUNNING and self._forget is not None:
            self._forget(record.key)

    def state(self) -> dict:
        return {"run": self.key} if self.key else {}

    def close_panel(self) -> None:
        for disconnect in self._disconnects:
            disconnect()
        self._stop = None
        self._play = self._can_play = self._is_playing = self._analyze = None
        self._resume = self._can_resume = self._extend = self._can_extend = None
        self._show = self._shown = self._can_show = None
        self._show_folder = None
        self._forget = None
