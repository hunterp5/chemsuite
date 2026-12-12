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

"""The Trajectory Analysis pane: what is measured in a protein's runs (MD_ANALYSIS_PLAN, T1).

The measures are the document's (:class:`~chemsuite.macromolecule.workspace.md_measures.
MdMeasures`), listed for the protein of the run chosen; the pane redraws whenever they change.
Adding or editing a measure, the presets, the viewer's measurements and running the analysis
all need the session and the table, so the bridge hands the pane its :class:`Calls`; the pane
knows nothing of the session or the tools.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from chemsuite.app.widgets.panel import ToolPanel
from chemsuite.macromolecule.workspace.events import Event
from chemsuite.macromolecule.workspace.md_measures import (
    ANGLE,
    CONTACTS,
    COUNT,
    DCCM,
    DIHEDRAL,
    DISTANCE,
    LIGAND_TORSIONS,
    OVERVIEW,
    PCA,
    RG,
    RMSD,
    RMSF,
    SASA,
    SECONDARY,
    TITLES,
    TORSIONS,
    MdMeasures,
    Measure,
)

TOOL_ID = "protein-trajectory-analysis"
HEADERS = ("Name", "Kind", "Atoms", "Settings")
KEY = Qt.ItemDataRole.UserRole
#: the kinds Add offers, in its menu's order
ADDABLE = (RMSD, RMSF, DISTANCE, ANGLE, DIHEDRAL, CONTACTS, RG, SASA, SECONDARY, TORSIONS,
           LIGAND_TORSIONS, PCA, DCCM, COUNT, OVERVIEW)  # fmt: skip
#: the presets, in their menu's order: key and title
STANDARD, STABILITY, LIGAND_INTERACTIONS = "standard", "stability", "ligand_interactions"
PRESETS = ((STANDARD, "Standard"), (STABILITY, "Stability"),
           (LIGAND_INTERACTIONS, "Ligand Interactions"))  # fmt: skip


@dataclass(frozen=True)
class Run:
    """A run the pane can analyze: its key, how it is listed, and its protein."""

    key: str
    label: str
    protein: str


@dataclass(frozen=True)
class Calls:
    """What the pane asks of its host."""

    runs: Callable[[], list[Run]]
    #: why the runs (with these Skip First, ns, and Stride) cannot be analyzed, or ""
    problem: Callable[[list[str], float, int], str]
    analyze: Callable[[list[str], float, int], object]
    add: Callable[[str, str], object]  # protein, kind
    edit: Callable[[Measure], object]
    preset: Callable[[str, str], object]  # protein, preset
    from_measurements: Callable[[str], object]  # protein
    describe: Callable[[Measure], str]
    settings: Callable[[Measure], str]
    #: the modes of a protein's last PCA, as Play Mode lists them
    modes: Callable[[str], list[str]] = lambda _protein: []
    play_mode: Callable[[str, int], object] = lambda _protein, _index: None  # protein, mode


class AnalysisPanel(ToolPanel):
    """The measures of the chosen protein, the runs of it ticked, and Analyze: several runs are
    measured together (MD_ANALYSIS_PLAN, T4b)."""

    tool_id = TOOL_ID

    def __init__(
        self,
        measures: MdMeasures,
        calls: Calls,
        run: str | list[str] | None = None,
        runs_changed: Event | None = None,
    ) -> None:
        super().__init__()
        self.measures = measures
        self._calls: Calls | None = calls
        stops = [measures.changed.connect(lambda _key: self.fill())]
        if runs_changed is not None:
            stops.append(runs_changed.connect(lambda _key: self.fill_runs()))
        self._stops = stops

        self._runs: list[Run] = []
        self.protein_box = QComboBox()
        self.protein_box.setToolTip("The protein whose runs are measured; the list below shows "
                                    "its measures.")  # fmt: skip
        self.protein_box.currentIndexChanged.connect(lambda *_: self._protein_chosen())
        self.run_list = QListWidget()
        self.run_list.setToolTip("The runs measured: tick several to measure them together, "
                                 "each in its own rows of the tables, with one PCA for "
                                 "all.")  # fmt: skip
        self.run_list.setMaximumHeight(5 * self.run_list.fontMetrics().height() + 12)
        self.run_list.itemChanged.connect(lambda *_: self._update())

        self.table = QTableWidget(0, len(HEADERS))
        self.table.setHorizontalHeaderLabels(list(HEADERS))
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.setWordWrap(False)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        self.table.itemSelectionChanged.connect(self._update)
        self.table.cellDoubleClicked.connect(lambda *_: self.edit_chosen())

        self.add_button = QToolButton()
        self.add_button.setText("Add")
        self.add_button.setToolTip("Add a measure of the protein's runs.")
        self.add_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        adding = QMenu(self.add_button)
        for kind in ADDABLE:
            adding.addAction(f"{TITLES[kind]}…", lambda kind=kind: self.add(kind))
        self.add_button.setMenu(adding)
        self.preset_button = QToolButton()
        self.preset_button.setText("Presets")
        self.preset_button.setToolTip(
            "Standard: the ligand's RMSD, interactions and pose clusters, and RMSF colors. "
            "Stability: RMSD of the protein's α-carbons and of the ligand on its pocket, the "
            "α-carbons' RMSF, the protein's radius of gyration, SASA and secondary structure, "
            "and the ligand's SASA, torsions and hydrogen bonds. Ligand Interactions: the "
            "ligand's contacts of every kind with everything else, coloring the protein by "
            "their occupancy."
        )
        self.preset_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        presets = QMenu(self.preset_button)
        for key, title in PRESETS:
            presets.addAction(title, lambda key=key: self.preset(key))
        self.preset_button.setMenu(presets)
        self.measured = QPushButton("From Measurements")
        self.measured.setToolTip("A distance, angle or dihedral for each measurement made in "
                                 "the viewer on this protein.")  # fmt: skip
        self.measured.clicked.connect(self.from_measurements)
        self.edit_button = QPushButton("Edit…")
        self.edit_button.clicked.connect(self.edit_chosen)
        self.remove = QPushButton("Remove")
        self.remove.clicked.connect(self.remove_chosen)
        buttons = QHBoxLayout()
        for widget in (self.add_button, self.preset_button, self.measured):
            buttons.addWidget(widget)
        buttons.addStretch(1)
        buttons.addWidget(self.edit_button)
        buttons.addWidget(self.remove)

        self.skip = QDoubleSpinBox()
        self.skip.setRange(0.0, 100_000.0)
        self.skip.setDecimals(1)
        self.skip.setSingleStep(0.5)
        self.skip.setSuffix(" ns")
        self.skip.setToolTip("Frames in the first part of production are left out, while the "
                             "complex settles. An RMSD against the first frame is measured "
                             "against the first frame kept.")  # fmt: skip
        self.stride = QSpinBox()
        self.stride.setRange(1, 1000)
        self.stride.setToolTip("Measure every n-th frame: faster on a long run.")
        for box in (self.skip, self.stride):
            box.valueChanged.connect(lambda *_: self._update())
        self.mode_button = QToolButton()
        self.mode_button.setText("Play Mode")
        self.mode_button.setToolTip("Play a principal component of the last PCA over the "
                                    "protein in the models bar: its motion out to two standard "
                                    "deviations each way and back.")  # fmt: skip
        self.mode_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.mode_menu = QMenu(self.mode_button)
        self.mode_menu.aboutToShow.connect(self._fill_modes)
        self.mode_button.setMenu(self.mode_menu)
        self.analyze_button = QPushButton("Analyze")
        self.analyze_button.setDefault(True)
        self.analyze_button.clicked.connect(self.analyze)
        form = QFormLayout()
        form.addRow("Protein", self.protein_box)
        form.addRow("Runs", self.run_list)
        footer = QHBoxLayout()
        footer.addWidget(self._labelled("Skip First", self.skip))
        footer.addWidget(self._labelled("Stride", self.stride))
        footer.addStretch(1)
        footer.addWidget(self.mode_button)
        footer.addWidget(self.analyze_button)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.addLayout(form)
        layout.addWidget(self.table, 1)
        layout.addLayout(buttons)
        layout.addLayout(footer)
        self.fill_runs(run)

    @staticmethod
    def _labelled(text: str, field: QWidget) -> QWidget:
        box = QWidget()
        row = QHBoxLayout(box)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(QLabel(text))
        row.addWidget(field)
        return box

    # -- contents -----------------------------------------------------------------------------
    def fill_runs(self, run: str | list[str] | None = None) -> None:
        """List the document's runs: *run* (a key or several, of one protein) ticked, else those
        ticked now; with none, the protein's newest run."""
        keep = self.run_keys if run is None else [run] if isinstance(run, str) else list(run)
        self._runs = self._calls.runs() if self._calls is not None else []
        proteins = list(dict.fromkeys(made.protein for made in self._runs))
        wanted = next((made.protein for made in self._runs if made.key in keep), self.protein)
        self.protein_box.blockSignals(True)
        self.protein_box.clear()
        for protein in proteins:
            self.protein_box.addItem(protein, protein)
        self.protein_box.setCurrentIndex(max(self.protein_box.findData(wanted), 0))
        self.protein_box.blockSignals(False)
        self._list_runs(keep)
        self.fill()

    def _protein_chosen(self) -> None:
        self._list_runs([])
        self.fill()

    def _list_runs(self, ticked: list[str]) -> None:
        """The chosen protein's runs, newest first, *ticked* ticked (else the newest)."""
        mine = [made for made in self._runs if made.protein == self.protein]
        if not any(made.key in ticked for made in mine):
            ticked = [mine[0].key] if mine else []
        self.run_list.blockSignals(True)
        self.run_list.clear()
        for made in mine:
            item = QListWidgetItem(made.label)
            item.setData(KEY, made.key)
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(Qt.CheckState.Checked if made.key in ticked else
                               Qt.CheckState.Unchecked)  # fmt: skip
            self.run_list.addItem(item)
        self.run_list.blockSignals(False)

    @property
    def run_keys(self) -> list[str]:
        """The runs ticked, newest first."""
        out = []
        for row in range(self.run_list.count()):
            item = self.run_list.item(row)
            if item.checkState() == Qt.CheckState.Checked:
                out.append(item.data(KEY))
        return out

    @property
    def run_key(self) -> str:
        """The first run ticked ("" for none)."""
        keys = self.run_keys
        return keys[0] if keys else ""

    def tick(self, keys: list[str]) -> None:
        """Tick exactly *keys* of the runs listed."""
        self.run_list.blockSignals(True)
        for row in range(self.run_list.count()):
            item = self.run_list.item(row)
            item.setCheckState(Qt.CheckState.Checked if item.data(KEY) in keys else
                               Qt.CheckState.Unchecked)  # fmt: skip
        self.run_list.blockSignals(False)
        self._update()

    @property
    def protein(self) -> str:
        data = self.protein_box.currentData()
        return data if isinstance(data, str) else ""

    def fill(self) -> None:
        chosen = set(self.chosen())
        self.table.blockSignals(True)
        self.table.clearContents()
        self.table.setRowCount(0)
        for measure in self.measures.of(self.protein) if self.protein else ():
            self._row(measure)
        for row in range(self.table.rowCount()):
            if self.table.item(row, 0).data(KEY) in chosen:
                self.table.selectRow(row)
        self.table.blockSignals(False)
        self._update()
        self.titleChanged.emit(self.title())

    def _row(self, measure: Measure) -> None:
        row = self.table.rowCount()
        self.table.insertRow(row)
        calls = self._calls
        atoms = calls.describe(measure) if calls is not None else ""
        settings = calls.settings(measure) if calls is not None else ""
        for column, text in enumerate((measure.name, TITLES[measure.kind], atoms, settings)):
            item = QTableWidgetItem(text)
            item.setToolTip(text)
            self.table.setItem(row, column, item)
        self.table.item(row, 0).setData(KEY, measure.key)

    def chosen(self) -> list[str]:
        """The keys of the measures chosen in the table."""
        rows = sorted({index.row() for index in self.table.selectionModel().selectedRows()})
        keys = [self.table.item(row, 0).data(KEY) for row in rows]
        return [key for key in keys if isinstance(key, str)]

    def problem(self) -> str:
        if self._calls is None:
            return "Closed"
        if not self.protein:
            return "This document has no run"
        if not self.run_keys:
            return "Tick a run to measure"
        if not self.measures.of(self.protein):
            return "Add something to measure"
        return self._calls.problem(self.run_keys, self.skip.value(), self.stride.value())

    def _update(self) -> None:
        here = bool(self.protein) and self._calls is not None
        for widget in (self.add_button, self.preset_button, self.measured):
            widget.setEnabled(here)
        chosen = self.chosen()
        self.edit_button.setEnabled(len(chosen) == 1)
        self.remove.setEnabled(bool(chosen))
        self.mode_button.setEnabled(bool(self.mode_titles()))
        problem = self.problem()
        self.analyze_button.setEnabled(not problem)
        self.analyze_button.setToolTip(f"⚠ {problem}" if problem else
                                       "Measure the run's frames; the results open in tables "
                                       "of their own, with plots.")  # fmt: skip

    def refresh(self) -> None:
        """An analysis finished: what can be played may have changed."""
        self._update()

    def mode_titles(self) -> list[str]:
        if self._calls is None or not self.protein:
            return []
        return self._calls.modes(self.protein)

    def _fill_modes(self) -> None:
        self.mode_menu.clear()
        for index, title in enumerate(self.mode_titles()):
            self.mode_menu.addAction(title, lambda index=index: self.play_mode(index))

    def play_mode(self, index: int) -> None:
        if self._calls is not None and self.protein:
            self._calls.play_mode(self.protein, index)

    def title(self) -> str:
        count = len(self.measures.of(self.protein)) if self.protein else 0
        return f"Trajectory Analysis · {count}" if count else "Trajectory Analysis"

    # -- actions ------------------------------------------------------------------------------
    def add(self, kind: str) -> None:
        if self._calls is not None and self.protein:
            self._calls.add(self.protein, kind)

    def preset(self, key: str) -> None:
        if self._calls is not None and self.protein:
            self._calls.preset(self.protein, key)

    def from_measurements(self) -> None:
        if self._calls is not None and self.protein:
            self._calls.from_measurements(self.protein)

    def edit_chosen(self) -> None:
        chosen = self.chosen()
        measure = self.measures.get(chosen[0]) if len(chosen) == 1 else None
        if measure is not None and self._calls is not None:
            self._calls.edit(measure)

    def remove_chosen(self) -> None:
        for key in self.chosen():
            self.measures.remove(key)

    def analyze(self):
        if self.problem() or self._calls is None:
            return None
        return self._calls.analyze(self.run_keys, self.skip.value(), self.stride.value())

    def state(self) -> dict:
        """The runs ticked (``run``, the first, read by an older chemsuite too)."""
        keys = self.run_keys
        return {"run": keys[0], "runs": keys} if keys else {}

    def close_panel(self) -> None:
        for stop in self._stops:
            stop()
        self._stops = []
        self._calls = None
