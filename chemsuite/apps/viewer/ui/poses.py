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
"""A protein's docking runs, their poses grouped by ligand, beside the pocket.

The panel shows one protein's runs (:class:`~chemsuite.apps.viewer.workspace.poses.DockedPoses`,
kept with the document, so they come back with it), one at a time: the Run list chooses which,
newest first. Each ligand is a row with its best affinity, and each pose under it; selecting a
pose shows it in the pocket, and the panel is told who to ask for that (*show*), so it knows
nothing about the table, the tools or RDKit.

**Copy to Table** hands the chosen poses to whoever opened the panel (*to_table*): a pose is
only a table row when the chemist asks for one. **Remove Run** asks it to forget the run shown
(*remove*), which answers by filling the panel again.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QGuiApplication, QKeySequence
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QHBoxLayout,
    QHeaderView,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
)

from chemsuite.apps.viewer.workspace.poses import (
    AFFINITY_SCORE,
    CNN_AFFINITY,
    CNN_SCORE,
    STRAIN_SCORE,
    DockedPoses,
    Pose,
)
from chemsuite.ui.widgets.panel import ToolPanel

from .pane_layout import fill_pane

#: the tool that reopens this panel with the document
TOOL_ID = "protein-poses"
HEADERS = (
    "Ligand",
    "Pose",
    AFFINITY_SCORE,
    STRAIN_SCORE,
    CNN_SCORE,
    CNN_AFFINITY,
    "RMSD l.b.",
    "RMSD u.b.",
)
#: the column whose head the run names (``DockedPoses.score_name``)
SCORE_COLUMN = 2
#: what a pose's geometry costs the ligand (``qm.strain``), hidden until a run has one: it is
#: measured on its own (Simulation ▸ Ligand Strain…) and most runs have never been
STRAIN_COLUMN = 3
#: gnina's two network numbers, hidden unless the run was scored by it
#: (``DockedPoses.scored_by_cnn``). **Higher is better** in both, against the affinity beside
#: them: the tooltips say so, since a column of numbers does not.
CNN_SCORE_COLUMN, CNN_AFFINITY_COLUMN = 4, 5
#: a pose is held in its row, under this role
POSE = Qt.ItemDataRole.UserRole


def _number(value: float | None, decimals: int) -> str:
    """One of gnina's numbers as a cell; "" for a pose that has none, never 0."""
    return "" if value is None else f"{value:.{decimals}f}"


def pose_tooltip(pose: Pose) -> str:
    """What *pose*'s score says beyond the number: the terms it is made of, and any caveat
    that came with it. "" when it has neither, so the row shows no tooltip at all."""
    said = [" · ".join(f"{name} {value:+.2f}" for name, value in pose.terms)] if pose.terms else []
    if pose.note:
        said.append(pose.note)
    return "\n".join(said)


def strain_tooltip(pose: Pose) -> str:
    """What the strain column says beyond the number: how far the pose had to move to shed it,
    and what measured it. "" for a pose that has not been measured."""
    found = pose.strain
    if found is None:
        return ""
    how = found.method.upper().replace("GFN2", "GFN2-xTB")
    where = found.solvent or "gas phase"
    settled = {"hydrogens": ", hydrogens relaxed", "restrained": ", heavy atoms restrained"}
    return (
        f"{found.kcal:.1f} kcal/mol, shed by moving {found.moved:.2f} Å\n"
        f"{how}, {where}{settled.get(found.prepared, '')}"
    )


def cnn_tooltip(pose: Pose) -> str:
    """What gnina's two numbers say beyond the numbers: which way each of them runs. "" for a
    pose no network has seen."""
    if pose.cnn_score is None and pose.cnn_affinity is None:
        return ""
    said = []
    if pose.cnn_score is not None:
        said.append(f"{CNN_SCORE} {pose.cnn_score:.3f} of 1: how much a pose this looks like")
    if pose.cnn_affinity is not None:
        said.append(f"{CNN_AFFINITY} {pose.cnn_affinity:.2f}, in pK units, not kcal/mol")
    both = pose.cnn_score is not None and pose.cnn_affinity is not None
    said.append(
        "Higher is better in both, unlike the affinity beside them"
        if both
        else "Higher is better, unlike the affinity beside it"
    )
    return "\n".join(said)


class PosesPanel(ToolPanel):
    """One protein's runs; of the one shown, a row per ligand, its poses under it."""

    tool_id = TOOL_ID

    def __init__(
        self,
        runs: Sequence[DockedPoses],
        show: Callable[[Pose], None] | None = None,
        to_table: Callable[[Sequence[Pose]], None] | None = None,
        remove: Callable[[DockedPoses], None] | None = None,
    ) -> None:
        super().__init__()
        self.runs: tuple[DockedPoses, ...] = ()
        self.run = runs[-1]
        self._show = show
        self._to_table = to_table
        self._remove = remove
        self.choice = QComboBox()
        self.choice.setToolTip("Every docking and rescoring run into this protein, newest first.")
        self.choice.currentIndexChanged.connect(self._run_chosen)
        self.remove = QPushButton("Remove Run")
        self.remove.setToolTip("Forget this run and its poses (rows copied to the table stay).")
        self.remove.clicked.connect(self.remove_run)
        top = QHBoxLayout()
        top.addWidget(self.choice, 1)
        top.addWidget(self.remove)
        self.rows = QTreeWidget()
        self.rows.setHeaderLabels(list(HEADERS))
        self.rows.setUniformRowHeights(True)
        self.rows.setAlternatingRowColors(True)
        self.rows.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        header = self.rows.header()
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for column in range(1, len(HEADERS)):
            header.setSectionResizeMode(column, QHeaderView.ResizeMode.ResizeToContents)
        self.rows.itemSelectionChanged.connect(self._selected)

        self.rows.setContextMenuPolicy(Qt.ContextMenuPolicy.ActionsContextMenu)
        copy = QAction("Copy Scores", self.rows)
        copy.setShortcut(QKeySequence.StandardKey.Copy)
        copy.setShortcutContext(Qt.ShortcutContext.WidgetShortcut)
        copy.triggered.connect(self.copy_text)
        self.rows.addAction(copy)

        self.to_table = QPushButton("Copy to Table")
        self.to_table.setEnabled(False)
        self.to_table.clicked.connect(self.send_to_table)
        footer = QHBoxLayout()
        footer.addStretch(1)
        footer.addWidget(self.to_table)
        fill_pane(self, top, self.rows, footer)
        self.fill(runs)

    # -- contents -----------------------------------------------------------------------------
    def fill(self, runs: Sequence[DockedPoses], number: int | None = None) -> None:
        """Show *runs* (one protein's, oldest first), the one numbered *number* (None: the
        newest) on screen."""
        if not runs:
            return
        self.runs = tuple(runs)
        chosen = next((run for run in runs if run.number == number), runs[-1])
        self.choice.blockSignals(True)
        self.choice.clear()
        for run in reversed(runs):
            self.choice.addItem(f"{run.label} · {len(run.poses)} poses", run.number)
            if run.control_pose:  # what the run's redocking control came back as
                self.choice.setItemData(
                    self.choice.count() - 1,
                    f"Control: {run.control_pose}",
                    Qt.ItemDataRole.ToolTipRole,
                )
        self.choice.setCurrentIndex(self.choice.findData(chosen.number))
        self.choice.blockSignals(False)
        self.show_run(chosen)

    def _run_chosen(self) -> None:
        number = self.choice.currentData()
        run = next((run for run in self.runs if run.number == number), None)
        if run is not None:
            self.show_run(run)

    def show_run(self, run: DockedPoses) -> None:
        """List *run*'s poses."""
        self.run = run
        self.rows.clear()
        self.rows.headerItem().setText(SCORE_COLUMN, run.score_name)
        # the column is there only for a run whose poses have been measured: a run that never
        # was would show an empty column of a number nobody asked for
        self.rows.setColumnHidden(STRAIN_COLUMN, not run.strained)
        # the network's two numbers, there only for a run gnina scored: a Vina run has no
        # network behind it and would show two empty columns
        for column in (CNN_SCORE_COLUMN, CNN_AFFINITY_COLUMN):
            self.rows.setColumnHidden(column, not run.scored_by_cnn)
        for ligand in run.ligands:
            poses = [pose for pose in run.poses if pose.ligand == ligand]
            best = min(pose.affinity for pose in poses)
            # the ligand's row carries its *lowest* strain, as it carries its best affinity:
            # both say what the best this ligand managed was
            strains = [pose.strain.kcal for pose in poses if pose.strain is not None]
            # and its *highest* CNN numbers, which are higher-is-better
            scores = [pose.cnn_score for pose in poses if pose.cnn_score is not None]
            affinities = [pose.cnn_affinity for pose in poses if pose.cnn_affinity is not None]
            parent = QTreeWidgetItem(
                [
                    ligand,
                    "",
                    f"{best:.2f}",
                    f"{min(strains):.1f}" if strains else "",
                    f"{max(scores):.3f}" if scores else "",
                    f"{max(affinities):.2f}" if affinities else "",
                    "",
                    "",
                ]
            )
            for pose in poses:
                parent.addChild(
                    QTreeWidgetItem(
                        [
                            "",
                            str(pose.rank),
                            f"{pose.affinity:.2f}",
                            f"{pose.strain.kcal:.1f}" if pose.strain is not None else "",
                            _number(pose.cnn_score, 3),
                            _number(pose.cnn_affinity, 2),
                            f"{pose.rmsd_lb:.2f}",
                            f"{pose.rmsd_ub:.2f}",
                        ]  # fmt: skip
                    )
                )
                child = parent.child(parent.childCount() - 1)
                child.setData(0, POSE, pose)
                if said := pose_tooltip(pose):
                    child.setToolTip(SCORE_COLUMN, said)
                if held := strain_tooltip(pose):
                    child.setToolTip(STRAIN_COLUMN, held)
                if network := cnn_tooltip(pose):
                    child.setToolTip(CNN_SCORE_COLUMN, network)
                    child.setToolTip(CNN_AFFINITY_COLUMN, network)
            self.rows.addTopLevelItem(parent)
            parent.setExpanded(len(run.ligands) == 1)
        self.titleChanged.emit(self.title())

    def title(self) -> str:
        run = self.run
        many = f" · {len(self.runs)} runs" if len(self.runs) > 1 else ""
        return f"Poses: {run.protein}{many}"

    def chosen(self) -> list[Pose]:
        """The selected poses (a ligand's row stands for all of its)."""
        found: list[Pose] = []
        for item in self.rows.selectedItems():
            pose = item.data(0, POSE)
            if isinstance(pose, Pose):
                found.append(pose)
            else:
                found += [item.child(i).data(0, POSE) for i in range(item.childCount())]
        return [pose for pose in dict.fromkeys(found) if isinstance(pose, Pose)]

    def copy_text(self) -> str:
        """The scores as lines of text, on the clipboard: the columns the panel is showing, so
        a run with no strain measured carries no empty column into the spreadsheet."""
        strained, network = self.run.strained, self.run.scored_by_cnn
        heads = list(HEADERS)
        heads[SCORE_COLUMN] = self.run.score_name
        for column, kept in ((CNN_AFFINITY_COLUMN, network), (CNN_SCORE_COLUMN, network),
                             (STRAIN_COLUMN, strained)):  # fmt: skip
            if not kept:  # rightmost first, so the ones before it keep their places
                heads.pop(column)
        lines = ["\t".join(heads)]
        for pose in self.run.poses:
            cells = [pose.ligand, str(pose.rank), f"{pose.affinity:.2f}"]
            if strained:  # an unmeasured pose keeps its empty cell, so the columns line up
                cells.append(f"{pose.strain.kcal:.1f}" if pose.strain is not None else "")
            if network:
                cells += [_number(pose.cnn_score, 3), _number(pose.cnn_affinity, 2)]
            cells += [f"{pose.rmsd_lb:.2f}", f"{pose.rmsd_ub:.2f}"]
            lines.append("\t".join(cells))
        text = "\n".join(lines)
        QGuiApplication.clipboard().setText(text)
        return text

    # -- the workbench ------------------------------------------------------------------------
    def _selected(self) -> None:
        chosen = self.chosen()
        self.to_table.setEnabled(bool(chosen) and self._to_table is not None)
        if chosen and self._show is not None:
            self._show(chosen[0])  # show the first: one pose sits in the pocket at a time

    def remove_run(self) -> DockedPoses | None:
        """Ask for the run shown to be forgotten (the button)."""
        if self._remove is None:
            return None
        run = self.run
        self._remove(run)
        return run

    def send_to_table(self) -> list[Pose]:
        """Hand the chosen poses to the table (the button, or the context menu)."""
        chosen = self.chosen()
        if chosen and self._to_table is not None:
            self._to_table(chosen)
        return chosen

    def state(self) -> dict:
        return {"protein": self.run.protein, "run": self.run.number}

    def close_panel(self) -> None:
        self._show = None
        self._to_table = None
        self._remove = None
