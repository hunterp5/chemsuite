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
"""Simulation ▸ Ligand Strain…: the strain of poses a run already produced (:mod:`.strain`).

Neither the method nor the solvent is a field. GFN2 in the gas phase is what the review measured
and what every strain in a document has to be, or the column cannot be read down
(``docs/qm/x0-review.md``); the one setting a chemist may want is how hard the relaxation is asked
to converge, and it is folded away.
"""

from __future__ import annotations

from PySide6.QtWidgets import QComboBox

from chemsuite.apps.viewer.workspace.poses import DockedPoses
from chemsuite.chem.qm import run as qm_run
from chemsuite.ui.widgets.dialogs import Segmented, ToolDialog

from ..context import ViewerContext
from ..window import dialog_parent, macromolecule_workspace
from . import strain

#: which of a run's poses to measure
EVERY, BEST, SELECTED = "every", "best", "selected"
WHICH = (
    (EVERY, "All Poses"),
    (BEST, "Best per Ligand"),
    (SELECTED, "Selected"),
)
#: the convergence levels offered, as ``qm.run`` spells them. ``crude`` and ``vtight`` are left
#: out: the first stops before it has found a minimum, and the last costs several times as much
#: for a strain that moves by less than the number is read to.
LEVELS = (
    (qm_run.SLOPPY, "Sloppy"),
    (qm_run.LOOSE, "Loose"),
    (qm_run.NORMAL, "Normal"),
    (qm_run.TIGHT, "Tight"),
)


def runs_with_poses(ctx: ViewerContext) -> list[DockedPoses]:
    """Every run of every protein in this document that has poses, newest first."""
    workspace = macromolecule_workspace(ctx)
    found = [
        run
        for protein in workspace.poses
        for run in workspace.runs(protein)
        if run.poses
    ]  # fmt: skip
    return list(reversed(found))


def selected_poses(ctx: ViewerContext, run: DockedPoses) -> list[int]:
    """The poses selected in the Poses panel, by their place in *run*; empty when the panel is
    closed, shows another run, or has nothing selected."""
    from chemsuite.apps.viewer.ui.poses import PosesPanel

    panel = ctx.find_panel(PosesPanel.tool_id, front=False)
    if not isinstance(panel, PosesPanel) or panel.run.number != run.number:
        return []
    if panel.run.protein != run.protein:
        return []
    wanted = set(panel.chosen())
    return [index for index, pose in enumerate(run.poses) if pose in wanted]


class StrainDialog(ToolDialog):
    def __init__(self, ctx: ViewerContext) -> None:
        super().__init__(dialog_parent(ctx), "Ligand Strain", guide="ligand-strain-of-a-pose")
        self.ctx = ctx
        self.runs = runs_with_poses(ctx)
        inputs = self.section("Input")
        self.run_choice = QComboBox()
        for run in self.runs:
            self.run_choice.addItem(f"{run.protein} · {run.label}", (run.protein, run.number))
        inputs.row("Poses From", self.run_choice,
                   help="A docking or rescoring run kept with this document.")  # fmt: skip
        self.which = Segmented(WHICH, EVERY)
        inputs.row(
            "Measure",
            self.which,
            help="Every pose of the run, the best-ranked pose of each ligand, or the poses "
            "selected in the Poses panel.",
        )
        more = self.section("More Options", collapsed=True)
        self.level = QComboBox()
        for key, name in LEVELS:
            self.level.addItem(name, key)
        self.level.setCurrentIndex(self.level.findData(strain.last_settings().level))
        more.row(
            "Convergence",
            self.level,
            help="How hard the relaxation is asked to converge. Tighter costs more time for a "
            "strain that moves very little.",
        )
        self.run_choice.currentIndexChanged.connect(lambda *_: self.refresh())
        self.which.changed.connect(lambda *_: self.refresh())
        self.refresh()

    # -- what was asked for ------------------------------------------------------------------
    def chosen_run(self) -> DockedPoses | None:
        wanted = self.run_choice.currentData()
        if not isinstance(wanted, tuple):
            return None
        protein, number = wanted
        return macromolecule_workspace(self.ctx).docked(protein, number)

    def settings(self) -> strain.StrainSettings:
        level = self.level.currentData()
        return strain.StrainSettings(
            level=level if isinstance(level, str) else qm_run.NORMAL,
            prepare=strain.last_settings().prepare,
        )

    def poses(self, run: DockedPoses) -> list[int] | None:
        """The poses to measure, by their place in *run*; None for all of them."""
        choice = self.which.value()
        if choice == BEST:
            return strain.best_per_ligand(run)
        if choice == SELECTED:
            return selected_poses(self.ctx, run)
        return None

    # -- the dialog --------------------------------------------------------------------------
    def problem(self) -> str:
        if not self.runs:
            return "This document has no docked poses"
        run = self.chosen_run()
        if run is None:
            return "That run is no longer in this document"
        if self.which.value() == SELECTED and not self.poses(run):
            return "No poses of this run are selected in the Poses panel"
        return strain.problem(self.ctx)

    def verb(self) -> str:
        run = self.chosen_run()
        if run is None:
            return "Measure Strain"
        chosen = self.poses(run)
        count = len(run.poses) if chosen is None else len(chosen)
        return f"Measure {count:,} Poses" if count != 1 else "Measure 1 Pose"

    def run(self):
        found = self.chosen_run()
        if found is None:
            return None
        return strain.measure_poses(self.ctx, found, self.poses(found), self.settings())


def open_strain(ctx: ViewerContext):
    return ctx.show_dialog(StrainDialog(ctx))
