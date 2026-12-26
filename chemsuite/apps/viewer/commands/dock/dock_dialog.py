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
"""Simulation ▸ Dock… and Rescore Poses…: AutoDock Vina or gnina on the document's ligands.

The box comes from what the workbench is looking at — the active ligand, the selection, or a
ligand row — or from numbers typed in. The receptor must be prepared first (Vina types atoms
by their hydrogens), which :meth:`DockDialog.problem` says when it is not.

**Engine** is which program docks: the AutoDock Vina that ships with chemsuite, or gnina, the
same search with a convolutional network scoring and reordering the poses. Gnina is installed
by the chemist and set up under Settings ▸ External, and has no macOS build, so the choice is
disabled with its reason until it can run (``gnina_config.ready_problem``). The two engines take
different settings — gnina has no scoring function to choose and no energy range at all — so
only the chosen one's rows are shown, and :meth:`DockDialog.options` gives back the kind of
settings that sends the run to that program (``dock.run.Settings``).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
)

from chemsuite.apps.viewer.dock import box as box_tools
from chemsuite.apps.viewer.dock import control as control_tools
from chemsuite.apps.viewer.dock import gnina, gnina_config, vina
from chemsuite.apps.viewer.dock.box import PADDING, Box
from chemsuite.apps.viewer.dock.run import Settings as EngineSettings
from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.apps.viewer.workspace import pockets
from chemsuite.apps.viewer.workspace.pockets import KeptPocket
from chemsuite.apps.viewer.workspace.poses import GNINA, MMGBSA
from chemsuite.bridge.protocols import LigandRef
from chemsuite.chem.io.formats import read_filter, readable
from chemsuite.core.mols import named_structures
from chemsuite.core.settings import Settings
from chemsuite.ui.widgets.dialogs import FIELD_WIDTH, Segmented, ToolDialog, inline

from ..context import ViewerContext
from ..prepare.prepare_dialog import (
    included_of,
    left_out_problem,
    proteins,
    shown_protein,
    structure_of,
)
from ..row_scope import LinkedRowsChoice
from ..structures import ccd
from ..viewer_ligands import mol_in, refs_in
from ..window import dialog_parent, macromolecule_workspace
from . import dock, flexres, gbsa

#: where the search box comes from
FOCUSED = "focused"
SELECTED = "selected"
POCKET = "pocket"
WHOLE = "whole"
TYPED = "typed"
#: short enough that five of them fit the segmented control without eliding
SOURCES = (
    (FOCUSED, "Ligand"),
    (SELECTED, "Selection"),
    (POCKET, "Pocket"),
    (WHOLE, "Protein"),
    (TYPED, "Typed"),
)
SCORING = ((vina.VINA, "Vina"), (vina.VINARDO, "Vinardo"))
#: which program docks: the bundled AutoDock Vina, or gnina, the same search with a
#: convolutional network scoring and reordering the poses (``docs/dock/g0-review.md``). Gnina
#: is an optional external program and has no macOS build, so the choice is often disabled.
VINA_ENGINE, GNINA_ENGINE = "vina", "gnina"
ENGINES = ((VINA_ENGINE, "Vina"), (GNINA_ENGINE, "Gnina"))
#: how much of gnina's search the network sees, and what its poses are sorted by
CNN_SCORING = ((gnina.RESCORE, "Rescore"), (gnina.NO_CNN, "None"))
POSE_ORDER = (
    (gnina.BY_CNN_SCORE, "CNN score"),
    (gnina.BY_CNN_AFFINITY, "CNN affinity"),
    (gnina.BY_ENERGY, "Energy"),
)
#: Rescore Poses… scores with two more: gnina, which puts the network on poses that already
#: exist at about 1.5 s a pose, and MM/GBSA over the whole prepared complex, which is a
#: force field rather than a docking score, so it needs the protein prepared and scores only
#: poses kept with it (``docs/GBSA_PLAN.md``, G2).
RESCORING = (*SCORING, (GNINA, "Gnina"), (MMGBSA, "MM/GBSA"))
#: how much Save Input Files… writes
EVERYTHING, RECEPTOR, CONFIG = "everything", "receptor", "config"
WRITE = ((EVERYTHING, "Everything"), (RECEPTOR, "Receptor"), (CONFIG, "Config"))
#: where Dock…'s ligands come from
LIGAND_SOURCE = ((dock.TABLE, "This Table"), (dock.TEXT, "SMILES"), (dock.FILE, "A File"))
#: the molecule files Dock… will read, for the file dialog
FILE_FILTER = read_filter(reactions=False) + ";;All files (*)"
#: the folder the last save chose, and the ligand file the last run chose, offered again
_last_folder = ""
_last_file = ""
#: where Rescore Poses… takes its poses from
KEPT, TABLE = "kept", "table"
POSE_SOURCE = ((KEPT, "Docked"), (TABLE, "Table Column"))
#: conformers of each ligand that are docked: one, because every conformer sent is a whole
#: Vina search of the same torsions, and Vina turns the rotatable bonds itself. Docking 10
#: ligands that carried 354 conformers between them ran 354 searches to answer a question
#: about 10 molecules.
DEFAULT_CONFORMERS = 1
#: the most that can be asked for. Vina searches the torsions itself, so conformers past a
#: handful only re-try the geometry it holds fixed, while the cost of making them is borne by
#: the few flexible molecules that strain to reach the count: asking 1,890 FDA drugs for 100
#: took 3.1 hours (mean 5.9 s a molecule, median 0.09 s), a twentieth of them 40–60 s each,
#: and 5% hit the per-molecule timeout and yielded nothing at all.
MAX_CONFORMERS = 20
#: remembered for the session: one settings of each engine, and which engine was chosen, so
#: switching from gnina to Vina and back loses nothing that was typed
_last = vina.Options()
_last_gnina = gnina.Options()
_last_engine = VINA_ENGINE


def _user_settings() -> Settings:
    """The settings gnina's paths are read from (Settings ▸ External)."""
    from chemsuite.ui.shell.settings_hub import settings_hub

    return settings_hub().settings


class DockDialog(ToolDialog):
    """Dock Ligands…. *pocket*, a protein and the number of one of the pockets found in it,
    opens the dialog on that pocket with the box around it (the Pockets pane's Dock here…)."""

    def __init__(self, ctx: ViewerContext, pocket: tuple[str, int] | None = None) -> None:
        super().__init__(dialog_parent(ctx), "Dock Ligands", guide="dock")
        self.ctx = ctx
        # before any field: refresh() keeps it up to date, and the fields set that going
        self.save_button = QPushButton("Save Input Files…")
        self.save_button.setToolTip(
            "Write this run as files to dock with AutoDock Vina at the command line"
        )
        self.save_button.setAutoDefault(False)
        self.save_button.clicked.connect(self._save)
        self._bottom.insertWidget(1, self.save_button)

        inputs = self.inputs = self.section("Input")
        self.protein = QComboBox()
        for id, name in proteins(ctx):
            self.protein.addItem(name, id)
        chosen = pocket[0] if pocket is not None else shown_protein(ctx)
        if chosen is not None and self.protein.findData(chosen) >= 0:
            self.protein.setCurrentIndex(self.protein.findData(chosen))
        inputs.row("Protein", self.protein)
        self.where = Segmented(LIGAND_SOURCE)
        inputs.row(
            "Ligands from",
            self.where,
            help="This Table: a structure column, over the rows you choose. SMILES: molecules "
            "typed or pasted in. A File: any molecule file chemsuite opens. Pasted and "
            "file ligands are docked without becoming rows.",
        )
        self.structure = QComboBox()
        self.structure.addItems(ctx.bridge.structure_columns())
        default = ctx.bridge.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        inputs.row(
            "Column",
            self.structure,
            help="A row whose structure has no 3D coordinates is given conformers first, as "
            "many as Conformers asks for.",
        )
        self.rows = inputs.row("Rows", LinkedRowsChoice(ctx.bridge))
        self.text = QPlainTextEdit()
        self.text.setPlaceholderText("CCO ethanol")
        self.text.setTabChangesFocus(True)
        self.text.setFixedWidth(FIELD_WIDTH)
        self.text.setFixedHeight(self.text.fontMetrics().lineSpacing() * 4 + 12)
        inputs.row(
            "SMILES",
            self.text,
            help="One molecule a line, each with an optional name after a space. A line that "
            "is not a structure is counted and left out.",
        )
        self.path = QLineEdit(_last_file)
        self.path.setPlaceholderText("Molecule file")
        browse = QPushButton("Browse…")
        browse.setAutoDefault(False)
        browse.clicked.connect(self.browse)
        self.file_field = inputs.row(
            "File",
            inline(self.path, browse, stretch=0),
            help="An SD, SMILES, CSV, mol2 or any other molecule file chemsuite opens. Each "
            "record is docked under the name the file gives it.",
        )

        where = self._box_section = self.section("Box")
        self.source = Segmented(SOURCES, FOCUSED)
        where.row(
            "Around",
            self.source,
            help="The ligand the viewer has active, whatever is selected there, one of the "
            "pockets found in the protein (Structure ▸ Find Pockets…), the whole protein, or a "
            "center and size of your own.",
        )
        self.pocket = QComboBox()
        self._pocket_protein = object()  # no protein's pockets listed yet
        where.row(
            "Pocket",
            self.pocket,
            help="The box goes around this pocket's alpha spheres, which fill it, rather than "
            "around the atoms lining it.",
        )
        self._fill_pockets()
        self.padding = QDoubleSpinBox()
        self.padding.setRange(0.0, 20.0)
        self.padding.setSingleStep(0.5)
        self.padding.setSuffix(" Å")
        self.padding.setValue(PADDING)
        where.row("Padding", self.padding, help="Room left around those atoms on every side.")
        self.center = [_number(-999.0, 999.0) for _ in range(3)]
        where.row("Center", inline(*self.center))
        self.size = [_number(1.0, 100.0, 20.0) for _ in range(3)]
        where.row("Size", inline(*self.size))

        method = self.section("Method")
        self.engine = Segmented(ENGINES, _last_engine)
        method.row(
            "Engine",
            self.engine,
            help="AutoDock Vina, which ships with chemsuite, or gnina, which runs the same "
            "search with a convolutional network scoring and reordering the poses. Gnina is "
            "installed separately and set up under Settings ▸ External.",
        )
        why = gnina_config.ready_problem(_user_settings())
        self.engine.set_enabled(GNINA_ENGINE, not why, why)
        self.scoring = Segmented(SCORING, _last.scoring)
        method.row(
            "Scoring",
            self.scoring,
            help="Vina's own function, or Vinardo (Quiroga & Villarreal, 2016), which scores "
            "hydrophobic contacts and hydrogen bonds differently.",
        )
        self.cnn_scoring = Segmented(CNN_SCORING, _last_gnina.cnn_scoring)
        method.row(
            "CNN scoring",
            self.cnn_scoring,
            help="Rescore: gnina's search is Vina's, and the network scores and reorders the "
            "poses it found. None: the search alone, with no network and no CNN numbers, which "
            "is about 15% faster.",
        )
        self.pose_order = Segmented(POSE_ORDER, _last_gnina.pose_sort_order)
        method.row(
            "Pose order",
            self.pose_order,
            help="Which number ranks a ligand's poses: the network's score (0 to 1), its "
            "predicted affinity, or the Vina energy. The two engines disagree about which pose "
            "is best, which is the point of the network.",
        )
        self.flexible = flexres.FlexResChoice()
        self.flexible.from_selection.clicked.connect(self._flex_from_selection)
        self.flexible.near.clicked.connect(self._flex_near_box)
        method.row(
            "Flexible Side Chains",
            self.flexible.field(),
            help="Side chains Vina may turn while it docks, by residue. Selection takes what "
            "is picked in the viewer; Near Box takes the side chains reaching into the search "
            f"box, nearest first, at most {flexres.MAX_FLEXIBLE}. Scores from a flexible run "
            "are not comparable with a rigid one.",
        )
        self.exhaustiveness = QSpinBox()
        self.exhaustiveness.setRange(1, 64)
        self.exhaustiveness.setValue(_last.exhaustiveness)
        method.row(
            "Exhaustiveness",
            self.exhaustiveness,
            help="How hard the search tries. Doubling it roughly doubles the time.",
        )
        self.poses = QSpinBox()
        self.poses.setRange(1, 20)
        self.poses.setValue(_last.poses)
        method.row("Poses", self.poses, help="At most this many per ligand, best first.")
        self.conformers = QSpinBox()
        self.conformers.setRange(1, MAX_CONFORMERS)
        self.conformers.setValue(DEFAULT_CONFORMERS)
        method.row(
            "Conformers",
            self.conformers,
            help="How many conformers of each ligand are docked: the first of the ones it "
            "carries, or that many generated for a ligand that carries none, such as a SMILES "
            "or a flat drawing. Each one is a whole Vina search, and Vina turns the rotatable "
            "bonds itself, so more than one is worth docking only for the geometry it holds "
            "fixed, such as a saturated ring's pucker.",
        )

        self.control = QComboBox()
        self._control_protein = object()  # no protein's ligands listed yet
        self._method_section = method
        method.row(
            "Control",
            self.control,
            help="Redock one of the protein's own ligands alongside the run, from its pose in "
            "the structure, and measure how far the best pose lands from where it started: "
            f"under {control_tools.SUCCESS_RMSD:.0f} Å says these settings can find a pose "
            "that is known to be right.",
        )
        self._fill_control()

        more = self._more = self.section("More Options", collapsed=True)
        self.energy_range = QDoubleSpinBox()
        self.energy_range.setRange(0.5, 20.0)
        self.energy_range.setSingleStep(0.5)
        self.energy_range.setSuffix(" kcal/mol")
        self.energy_range.setValue(_last.energy_range)
        more.row(
            "Energy range",
            self.energy_range,
            help="Keep only poses this close to the best one found.",
        )
        self.min_rmsd = QDoubleSpinBox()
        self.min_rmsd.setRange(0.0, 10.0)
        self.min_rmsd.setSingleStep(0.5)
        self.min_rmsd.setSuffix(" Å")
        self.min_rmsd.setValue(_last_gnina.min_rmsd)
        more.row(
            "Min RMSD",
            self.min_rmsd,
            help="How far apart two poses must be to both be kept. Gnina thins redundant "
            "poses by distance, as Vina does by energy: it has no energy range at all.",
        )
        self.gpu = QCheckBox()  # the row's label says it; a second one would be helper text
        self.gpu.setChecked(_last_gnina.gpu)
        more.row(
            "GPU",
            self.gpu,
            help="Gnina runs on an NVIDIA card where it finds one. Without it the same ligand "
            "took 92 s against 70 s, so a GPU is worth having and is not required.",
        )
        self.seed = QSpinBox()
        self.seed.setRange(0, 2**31 - 1)
        self.seed.setValue(_last.seed)
        more.row("Seed", self.seed, help="The same seed docks the same way every time.")

        saving = self.section("Command Line", collapsed=True)
        self.write = Segmented(WRITE, EVERYTHING)
        saving.row(
            "Write",
            self.write,
            help="Everything needed to dock (the config, the receptor, a file per ligand, the "
            "manifest and a run script), the receptor and the config, or the config alone, "
            "which holds the search box and the conditions.",
        )

        self.write.changed.connect(lambda *_: self.refresh())
        self.engine.changed.connect(lambda *_: self._engine_changed())
        self.protein.currentIndexChanged.connect(lambda *_: self._update())
        self.source.changed.connect(lambda *_: self._update())
        self.padding.valueChanged.connect(lambda *_: self._update())
        self.rows.changed.connect(lambda *_: self.refresh())
        self.where.changed.connect(lambda *_: self._update())
        self.text.textChanged.connect(lambda *_: self.refresh())
        self.path.textChanged.connect(lambda *_: self.refresh())
        if not ctx.bridge.structure_columns():  # nothing to dock from the table
            self.where.set_value(dock.TEXT)
            self.where.set_enabled(dock.TABLE, False, "No table with a structure column is open.")
        if pocket is not None:  # Dock here…, from the Pockets pane
            self._fill_pockets()
            at = self.pocket.findData(pocket[1])
            if at >= 0:
                self.pocket.setCurrentIndex(at)
                self.source.set_value(POCKET)
        self.pocket.currentIndexChanged.connect(lambda *_: self._update())
        self._engine_changed()
        self._update()

    # -- the engine ---------------------------------------------------------------------------
    def gnina_chosen(self) -> bool:
        return self.engine.value() == GNINA_ENGINE

    def _engine_changed(self) -> None:
        """Only the chosen engine's settings are shown. Gnina has no scoring function to pick
        and no energy range at all; Vina has no network."""
        with_cnn = self.gnina_chosen()
        for field, shown in (
            (self.scoring, not with_cnn),
            (self.cnn_scoring, with_cnn),
            (self.pose_order, with_cnn),
        ):
            self._method_section.set_row_visible(field, shown)
        for field, shown in (
            (self.energy_range, not with_cnn),
            (self.min_rmsd, with_cnn),
            (self.gpu, with_cnn),
        ):
            self._more.set_row_visible(field, shown)
        self.refresh()

    # -- the box ------------------------------------------------------------------------------
    def _atoms(self) -> tuple[Structure | None, np.ndarray | None]:
        """The atoms the box is built around: the structure and a mask, or (structure, None)
        when the source has nothing to offer."""
        protein = self.protein.currentData()
        s = structure_of(self.ctx, protein) if isinstance(protein, str) else None
        if s is None:
            return None, None
        source = self.source.value()
        if source == WHOLE:
            return s, np.ones(s.n_atoms, bool)
        workspace = macromolecule_workspace(self.ctx)
        if not workspace.started:
            return s, None
        session = workspace.session()
        if source == FOCUSED:
            focused = session.focused_residue()
            if focused is None or focused[0] != protein:
                return s, None
            return s, s.residue_of == focused[1]
        shown = session.display(protein)
        if shown is None or not shown.selected.any():
            return s, None
        return s, np.asarray(shown.selected, bool)

    # -- the flexible side chains ---------------------------------------------------------------
    def _structure(self) -> Structure | None:
        protein = self.protein.currentData()
        return structure_of(self.ctx, protein) if isinstance(protein, str) else None

    def _flex_from_selection(self) -> None:
        s, protein = self._structure(), self.protein.currentData()
        if s is None or not isinstance(protein, str):
            return
        workspace = macromolecule_workspace(self.ctx)
        shown = workspace.session().display(protein) if workspace.started else None
        if shown is None or not shown.selected.any():
            self.report("Nothing is selected in the viewer")
            return
        self.flexible.fill(s, flexres.from_mask(s, np.asarray(shown.selected, bool)))

    def _flex_near_box(self) -> None:
        s, box = self._structure(), self.box()
        if s is None or box is None:
            self.report("There is no search box to look near yet")
            return
        self.flexible.fill(s, flexres.near_box(s, box, float(self.flexible.within.value())))

    def box(self) -> Box | None:
        """The search box as the dialog stands, or None when it cannot be worked out yet."""
        if self.source.value() == TYPED:
            cx, cy, cz = (float(field.value()) for field in self.center)
            sx, sy, sz = (float(field.value()) for field in self.size)
            return Box((cx, cy, cz), (sx, sy, sz))
        if self.source.value() == POCKET:
            found = self._found_pockets()
            index = self.pocket.currentData()
            if not isinstance(index, int) or not 0 <= index < len(found):
                return None
            return box_tools.from_points(
                pockets.box_points(found[index]), padding=float(self.padding.value())
            )
        s, atoms = self._atoms()
        if s is None or atoms is None or not atoms.any():
            return None
        return box_tools.from_atoms(s, atoms, padding=float(self.padding.value()))

    def source_of(self) -> dock.LigandSource:
        """Where this run's ligands come from, as the bridge takes it."""
        kind = self.where.value()
        if kind == dock.TEXT:
            return dock.LigandSource(dock.TEXT, text=self.text.toPlainText())
        if kind == dock.FILE:
            return dock.LigandSource(dock.FILE, path=self.path.text().strip())
        return dock.LigandSource(
            dock.TABLE, column=self.structure.currentText(), oids=self.rows.oids()
        )

    def browse(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Ligands", self.path.text(), FILE_FILTER)
        if path:
            self.path.setText(path)

    def _fill_control(self) -> None:
        """The chosen protein's own ligands, to redock as the run's control; the row is there
        only when that protein has one."""
        protein = self.protein.currentData()
        if protein == self._control_protein:
            return
        self._control_protein = protein
        kept = self.control.currentData()
        self.control.clear()
        self.control.addItem("None", None)
        for ref in refs_in(self.ctx.store.assets):
            if ref.protein == protein:
                self.control.addItem(ref.label, ref)
        if isinstance(kept, LigandRef):  # the same ligand stays chosen where it is still there
            self.control.setCurrentIndex(max(0, self.control.findData(kept)))
        self._method_section.set_row_visible(self.control, self.control.count() > 1)

    def _fill_pockets(self) -> None:
        """The chosen protein's found pockets, best first; the one chosen stays chosen where it
        is still there. A protein edited since its search offers none: what it found is no
        longer what is there."""
        protein = self.protein.currentData()
        if protein == self._pocket_protein:
            return
        self._pocket_protein = protein
        kept = self.pocket.currentData()
        self.pocket.clear()
        for index, one in enumerate(self._found_pockets()):
            volume = one.measures.get("volume", 0.0)
            self.pocket.addItem(f"{one.name}  {volume:,.0f} Å³", index)
        if isinstance(kept, int):
            self.pocket.setCurrentIndex(max(0, self.pocket.findData(kept)))

    def _found_pockets(self) -> tuple[KeptPocket, ...]:
        """The pockets the chosen protein was found to have, none where it has not been
        searched, is not open, or has been edited since."""
        protein = self.protein.currentData()
        workspace = macromolecule_workspace(self.ctx)
        if not isinstance(protein, str) or not workspace.started:
            return ()
        record = workspace.pockets.of(protein)
        shown = workspace.session().display(protein)
        if record is None or shown is None or pockets.stale(record, shown.structure):
            return ()
        return record.found

    def _update(self) -> None:
        self._fill_control()
        self._fill_pockets()
        found = self._found_pockets()
        self.source.set_enabled(
            POCKET,
            bool(found),
            "No pockets have been found in this protein (Structure ▸ Find Pockets…).",
        )
        self._box_section.set_row_visible(self.pocket, self.source.value() == POCKET)
        kind = self.where.value()
        for field, shown in (
            (self.structure, kind == dock.TABLE),
            (self.rows, kind == dock.TABLE),
            (self.text, kind == dock.TEXT),
            (self.file_field, kind == dock.FILE),
        ):
            self.inputs.set_row_visible(field, shown)
        typed = self.source.value() == TYPED
        box = self.box()
        if box is not None and not typed:  # show what the chosen atoms give
            for field, value in zip(self.center, box.center, strict=True):
                field.setValue(value)
            for field, value in zip(self.size, box.size, strict=True):
                field.setValue(value)
        for field in (*self.center, *self.size):
            field.setReadOnly(not typed)
            field.setEnabled(typed)
        self.padding.setEnabled(not typed)
        self.refresh()

    # -- running ------------------------------------------------------------------------------
    def options(self) -> EngineSettings:
        """What to ask of the chosen engine: Vina's settings, or gnina's. Which kind they are
        is what sends the run to one program or the other (``dock.run``)."""
        return self.gnina_options() if self.gnina_chosen() else self.vina_options()

    def vina_options(self) -> vina.Options:
        return vina.Options(
            scoring=self.scoring.value(),
            exhaustiveness=int(self.exhaustiveness.value()),
            poses=int(self.poses.value()),
            energy_range=float(self.energy_range.value()),
            seed=int(self.seed.value()),
        )

    def gnina_options(self) -> gnina.Options:
        return gnina.Options(
            cnn_scoring=self.cnn_scoring.value(),
            pose_sort_order=self.pose_order.value(),
            exhaustiveness=int(self.exhaustiveness.value()),
            poses=int(self.poses.value()),
            min_rmsd=float(self.min_rmsd.value()),
            seed=int(self.seed.value()),
            gpu=self.gpu.isChecked(),
        )

    def remember(self) -> None:
        """Keep both engines' settings for the session, whichever ran: a chemist who tries
        gnina and goes back to Vina finds the exhaustiveness they typed still there."""
        global _last, _last_gnina, _last_engine
        _last = self.vina_options()
        _last_gnina = self.gnina_options()
        _last_engine = self.engine.value()

    def ligand_problem(self) -> str:
        """Why there is nothing to dock, or ``""``. A file is checked by its name only: reading
        it is the job's work, not the dialog's."""
        kind = self.where.value()
        if kind == dock.TEXT:
            if not self.text.toPlainText().strip():
                return "There are no molecules to dock"
            if not self._molecules():
                return "None of those lines is a structure"
            return ""
        if kind == dock.FILE:
            path = self.path.text().strip()
            if not path:
                return "There is no file to dock"
            if not Path(path).is_file():
                return "That file was not found"
            if not readable(path):
                return "chemsuite cannot read that kind of file"
            return ""
        if not self.structure.currentText():
            return "There is no structure column"
        if not self.rows.count():
            return "There are no rows to dock"
        return ""

    def _molecules(self) -> int:
        """How many of the pasted lines are structures."""
        return sum(1 for _n, mol in named_structures(self.text.toPlainText()) if mol is not None)

    def problem(self) -> str:
        if self.protein.count() == 0:
            return "There are no proteins in this document"
        trouble = self.ligand_problem()
        if trouble:
            return trouble
        protein = self.protein.currentData()
        trouble = dock.docking_problem(structure_of(self.ctx, protein))
        if trouble:
            return trouble
        if isinstance(protein, str) and (trouble := left_out_problem(self.ctx, protein)):
            return trouble
        if self.box() is None:
            source = dict(SOURCES)[self.source.value()]
            return f"There is nothing to put a box around ({source.lower()})"
        return self.flexible.problem(self._structure())

    def verb(self) -> str:
        kind = self.where.value()
        if kind == dock.TEXT:
            return f"Dock {self._molecules():,} Molecules"
        if kind == dock.FILE:  # how many it holds is known only once the job has read it
            return "Dock File"
        return f"Dock {self.rows.count():,} Rows"

    # -- saving for the command line -----------------------------------------------------------
    def save_problem(self) -> str:
        """Why this run cannot be written out, or ``""``. Less is needed than to dock: the
        config alone wants only a box, so the search box can be saved before the protein is
        prepared. Only a Vina run can be written: what is saved is ``vina.conf`` and a script
        calling Vina over the ligand files, which is not gnina's spelling of anything."""
        if self.gnina_chosen():
            return "Only a Vina run can be saved as files"
        scope = self.write.value()
        if self.box() is None:
            source = dict(SOURCES)[self.source.value()]
            return f"There is nothing to put a box around ({source.lower()})"
        if scope == CONFIG:
            return ""
        if self.protein.count() == 0:
            return "There are no proteins in this document"
        protein = self.protein.currentData()
        trouble = dock.docking_problem(structure_of(self.ctx, protein))
        if trouble:
            return trouble
        if isinstance(protein, str) and (trouble := left_out_problem(self.ctx, protein)):
            return trouble
        if scope == EVERYTHING:
            trouble = self.ligand_problem()
            if trouble:
                return trouble.replace(" to dock", " to save")
        return ""

    def refresh(self) -> None:
        super().refresh()
        problem = self.save_problem()
        self.save_button.setEnabled(not problem)
        self.save_button.setToolTip(
            problem or "Write this run as files to dock with AutoDock Vina at the command line"
        )

    def _save(self) -> None:
        global _last_folder
        problem = self.save_problem()
        if problem:
            self.report(problem)
            return
        folder = QFileDialog.getExistingDirectory(self, "Save Docking Files To", _last_folder)
        if not folder:
            return
        _last_folder = folder
        protein = self.protein.currentData()
        box = self.box()
        if box is None:
            return
        if not isinstance(protein, str):
            protein = ""
        scope = self.write.value()
        s = included_of(self.ctx, protein) if protein else None
        if scope != CONFIG and s is None:
            self.report("There is no such protein in this document")
            return
        dock.save_input(
            self.ctx,
            protein,
            s,
            self.source_of(),
            box,
            self.vina_options(),  # only a Vina run is written (:meth:`save_problem`)
            folder,
            receptor=scope != CONFIG,
            ligands=scope == EVERYTHING,
            conformers=int(self.conformers.value()),
            flexres=self.flexible.residues(s),
            control=self.control_ligand(),
        )

    def run(self):
        global _last_file
        self.remember()
        options = self.options()
        protein = self.protein.currentData()
        s = included_of(self.ctx, protein)
        box = self.box()
        if not isinstance(protein, str) or s is None or box is None:
            return None
        source = self.source_of()
        if source.kind == dock.FILE:
            _last_file = source.path
        return dock.dock_ligands(self.ctx, protein, s, source, box, options,
                                 conformers=int(self.conformers.value()),
                                 flexres=self.flexible.residues(s),
                                 control=self.control_ligand())  # fmt: skip

    def control_ligand(self) -> dock.Control | None:
        """The protein's ligand to redock as the run's control, if one is chosen and it is
        still in the document."""
        ref = self.control.currentData()
        if not isinstance(ref, LigandRef):
            return None
        mol = mol_in(self.ctx.store.assets, ref, ccd(self.ctx, offline=True))
        return None if mol is None else dock.Control(ref.label, mol)


class RescoreDialog(ToolDialog):
    """Score poses that already exist, where they stand."""

    def __init__(self, ctx: ViewerContext) -> None:
        super().__init__(dialog_parent(ctx), "Rescore Poses", guide="rescore-poses")
        self.ctx = ctx

        inputs = self.section("Input")
        self.protein = QComboBox()
        for id, name in proteins(ctx):
            self.protein.addItem(name, id)
        chosen = shown_protein(ctx)
        if chosen is not None and self.protein.findData(chosen) >= 0:
            self.protein.setCurrentIndex(self.protein.findData(chosen))
        inputs.row("Protein", self.protein)
        self.source = Segmented(POSE_SOURCE, KEPT if self._runs() else TABLE)
        inputs.row(
            "Poses",
            self.source,
            help="The poses of a docking run kept with the protein, or a structure column of "
            "the table.",
        )
        self.run_choice = QComboBox()
        inputs.row("Run", self.run_choice, help="Which of the protein's runs to score again.")
        self.structure = QComboBox()
        self.structure.addItems(ctx.bridge.structure_columns())
        default = ctx.bridge.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        inputs.row("Column", self.structure, help="Each one is scored exactly where it sits.")
        self.rows = inputs.row("Rows", LinkedRowsChoice(ctx.bridge))
        self.inputs = inputs

        method = self.section("Method")
        self.scoring = Segmented(RESCORING, vina.VINA)
        method.row(
            "Scoring",
            self.scoring,
            help="Vina and Vinardo score the pose against the receptor; Gnina scores it with "
            "its convolutional network, about a second and a half a pose; MM/GBSA evaluates a "
            "force field over the whole prepared complex, which costs far more and gives a "
            "ΔE, not an affinity.",
        )
        why = gnina_config.ready_problem(_user_settings())
        self.scoring.set_enabled(GNINA, not why, why)
        self.protein.currentIndexChanged.connect(lambda *_: self._protein_changed())
        self.source.changed.connect(lambda *_: self._source_changed())
        self.scoring.changed.connect(lambda *_: self._scoring_changed())
        self.run_choice.currentIndexChanged.connect(lambda *_: self.refresh())
        self.rows.changed.connect(lambda *_: self.refresh())
        self._protein_changed()

    def _mmgbsa(self) -> bool:
        return self.scoring.value() == MMGBSA

    def _gnina(self) -> bool:
        return self.scoring.value() == GNINA

    def _scoring_changed(self) -> None:
        """MM/GBSA scores poses in the prepared protein, so the table's rows are not a source
        for it: the choice is taken away rather than explained."""
        self.source.set_enabled(TABLE, not self._mmgbsa(),
                                "MM/GBSA scores poses kept with the protein")  # fmt: skip
        self._source_changed()

    def _protein_changed(self) -> None:
        self._fill_runs()
        self._gbsa_offered()
        self._source_changed()

    def _gbsa_offered(self) -> None:
        """MM/GBSA is offered only where it can run: the protein prepared, as it was prepared,
        and an OpenMM environment set up (``gbsa.problem``)."""
        protein = self.protein.currentData()
        why = gbsa.problem(self.ctx, protein) if isinstance(protein, str) else "No protein"
        self.scoring.set_enabled(MMGBSA, not why, why)
        self._scoring_changed()

    def _runs(self) -> tuple:
        """The chosen protein's docking runs, oldest first."""
        protein = self.protein.currentData()
        if not isinstance(protein, str):
            return ()
        return macromolecule_workspace(self.ctx).runs(protein)

    def _fill_runs(self) -> None:
        """List the protein's runs, newest first, the one in the Poses panel chosen."""
        from chemsuite.apps.viewer.ui.poses import PosesPanel

        shown = self.ctx.find_panel(PosesPanel.tool_id, front=False)
        runs = self._runs()
        chosen = runs[-1].number if runs else None
        if isinstance(shown, PosesPanel) and shown.run in runs:
            chosen = shown.run.number
        self.run_choice.blockSignals(True)
        self.run_choice.clear()
        for run in reversed(runs):
            self.run_choice.addItem(f"{run.label} · {len(run.poses)} poses", run.number)
        self.run_choice.setCurrentIndex(max(self.run_choice.findData(chosen), 0))
        self.run_choice.blockSignals(False)

    def _kept(self) -> list:
        """The poses of the chosen run, if any."""
        number = self.run_choice.currentData()
        run = next((run for run in self._runs() if run.number == number), None)
        return list(run.poses) if run is not None else []

    def _from_table(self) -> bool:
        return self.source.value() == TABLE

    def _source_changed(self) -> None:
        """Only the chosen source's fields are shown."""
        table = self._from_table()
        for field in (self.structure, self.rows):
            self.inputs.set_row_visible(field, table)
        self.inputs.set_row_visible(self.run_choice, not table)
        self.refresh()

    def problem(self) -> str:
        if self.protein.count() == 0:
            return "There are no proteins in this document"
        if self._from_table():
            if not self.structure.currentText():
                return "There is no structure column"
            if not self.rows.count():
                return "There are no rows to score"
        elif not self._kept():
            return "This protein has no docked poses: dock into it first (Simulation ▸ Dock…)"
        protein = self.protein.currentData()
        if self._mmgbsa():
            return gbsa.problem(self.ctx, protein)
        if self._gnina() and (why := gnina_config.ready_problem(_user_settings())):
            return why
        trouble = dock.docking_problem(structure_of(self.ctx, protein))
        if trouble or not isinstance(protein, str):
            return trouble
        return left_out_problem(self.ctx, protein)

    def verb(self) -> str:
        if self._from_table():
            return f"Rescore {self.rows.count():,} Rows"
        return f"Rescore {len(self._kept()):,} Poses"

    def run(self):
        protein = self.protein.currentData()
        s = included_of(self.ctx, protein)
        if not isinstance(protein, str) or s is None:
            return None
        if self._mmgbsa():
            return gbsa.rescore_kept(self.ctx, protein, self._kept())
        options: EngineSettings = (
            gnina.Options(cnn_scoring=gnina.RESCORE)
            if self._gnina()
            else vina.Options(scoring=self.scoring.value())
        )
        if not self._from_table():
            return dock.rescore_kept(self.ctx, protein, s, self._kept(), options)
        return dock.dock_rows(
            self.ctx,
            protein,
            s,
            self.structure.currentText(),
            self.rows.oids(),
            None,
            options,
            rescore=True,
        )


def _number(low: float, high: float, value: float = 0.0) -> QDoubleSpinBox:
    field = QDoubleSpinBox()
    field.setRange(low, high)
    field.setDecimals(2)
    field.setSuffix(" Å")
    field.setValue(value)
    return field


def open_dock(ctx: ViewerContext, pocket: tuple[str, int] | None = None):
    return ctx.show_dialog(DockDialog(ctx, pocket))


def open_rescore(ctx: ViewerContext):
    return ctx.show_dialog(RescoreDialog(ctx))
