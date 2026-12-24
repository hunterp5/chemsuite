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
"""The Protein Viewer panel: layout and wiring only.

The viewer is a workspace of its own, in a window of its own (``ToolContext.add_window``) whose
menu bar is :mod:`.menubar` (files, copying, selecting, display, ligand work, the camera). The
selection field runs across the top; below, the proteins list beside the 3D view (with the
models bar under it while a shown protein has several models). The sequence has a window of
its own (the Sequence menu). Everything reads and changes one
:class:`~.session.WorkbenchSession`.

In the view a click selects an atom (on a cartoon, where no atom is drawn, its residue), a
double-click the residue, Alt-click (Option) the chain; Shift adds and Ctrl (Cmd) toggles; a
click on nothing clears the selection; Esc clears it too. While measuring, clicks pick atoms
instead and Esc stops. The selection can be deleted, its atoms given another element or
charge, and its residues or chain renamed or renumbered (Edit menu), each one undoable step
of the document. A focused ligand keeps a slab (a slice of
depth around its pocket) as the camera moves. When the computer cannot draw 3D, the view's
place says why and the rest keeps working.

The panel follows the table: when the current row names a protein (``Protein``) and one of its
ligands (``Ligand ID``), that ligand is focused, so stepping through ligand rows walks the
pockets.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence

import numpy as np
from PySide6.QtCore import QEvent, QPoint, Qt, Signal
from PySide6.QtGui import QGuiApplication, QKeySequence, QShortcut
from PySide6.QtWidgets import (
    QGridLayout,
    QLabel,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.viewer.ligands import molecules
from chemsuite.apps.viewer.look import scene as scenes
from chemsuite.apps.viewer.structure import io as protein_io
from chemsuite.apps.viewer.structure.edit import EditError
from chemsuite.apps.viewer.structure.model import LIGAND
from chemsuite.apps.viewer.workspace import conservation
from chemsuite.apps.viewer.workspace.alignments import Alignments
from chemsuite.apps.viewer.workspace.maps import Maps
from chemsuite.apps.viewer.workspace.pharmacophores import Pharmacophores
from chemsuite.apps.viewer.workspace.session import ADD, SET, TOGGLE, WorkbenchSession
from chemsuite.chem.molview.camera import Camera
from chemsuite.core.assets import AssetHost
from chemsuite.ui.shell import graphics
from chemsuite.ui.shell.job_host import JobHost
from chemsuite.ui.shell.jobs_ui import JobsIndicator
from chemsuite.ui.shell.log_window import JOBS, show_log
from chemsuite.ui.shell.metrics import GAP, splitter
from chemsuite.ui.widgets.panel import ToolPanel
from chemsuite.ui.widgets.status_strip import StatusStrip

from . import menubar, menus
from .builds import Builder, Run
from .density import DensityLayers
from .edit_bonds import EditableBonds
from .host import LinkedRow
from .models_bar import ModelsBar
from .panes import Panes
from .pocket import PocketCamera
from .section import SideColumn
from .sequence_view import SequenceView, SequenceWindow
from .session import SessionSignals
from .surface_layers import SurfaceLayers
from .torsions import LigandTorsions
from .tree import StructureTree
from .view_stack import ViewStack

TOOL_ID = "protein"
CARTOON = "cartoon"
LINES = "interactions"
PHARM = "pharmacophore"  # the layer the document's pharmacophores are drawn as
ANNOTATIONS = "annotations"  # and the points a feature can be placed on by hand
CELL = "cell"  # a simulation's periodic box
#: Å of surroundings kept in view when a residue is framed (:meth:`MacromoleculePanel.frame_atoms`)
AROUND = 8.0
#: the commands a tool gives the viewer (see :mod:`.menubar`)
OPEN, FETCH, EXTRACT = menubar.OPEN, menubar.FETCH, menubar.EXTRACT
PROFILE, REMOVE, SHOW_TABLE = menubar.PROFILE, menubar.REMOVE, menubar.SHOW_TABLE
PREPARE, DOCK, RESCORE = menubar.PREPARE, menubar.DOCK, menubar.RESCORE
STRAIN = menubar.STRAIN
PHARMACOPHORE = menubar.PHARMACOPHORE
PHARMACOPHORES = menubar.PHARMACOPHORES
INSPECT, MINIMIZE = menubar.INSPECT, menubar.MINIMIZE
SIMULATE, SIMULATIONS = menubar.SIMULATE, menubar.SIMULATIONS
SYSTEMS, BUILD_SYSTEM = menubar.SYSTEMS, menubar.BUILD_SYSTEM
RESTRAINTS = menubar.RESTRAINTS
ALIGN, SUPERPOSE = menubar.ALIGN, menubar.SUPERPOSE
REGIONS, SURFACES = menubar.REGIONS, menubar.SURFACES
FIND_POCKETS, POCKETS = menubar.FIND_POCKETS, menubar.POCKETS
EDITOR = menubar.EDITOR
OPEN_MAP, FETCH_MAP = menubar.OPEN_MAP, menubar.FETCH_MAP
OPEN_FILES, OPEN_RECENT = menubar.OPEN_FILES, menubar.OPEN_RECENT
RENAME, DUPLICATE, NEW, SAVE_SESSION, SAVE_AS, CLEAR = (
    menubar.RENAME,
    menubar.DUPLICATE,
    menubar.NEW,
    menubar.SAVE_SESSION,
    menubar.SAVE_AS,
    menubar.CLEAR,
)
THEME, BACKGROUNDS = menubar.THEME, menubar.BACKGROUNDS
DEFAULT_BACKGROUND = menubar.DEFAULT_BACKGROUND
#: what a click in the view selects
ATOM, RESIDUE, CHAIN = "atom", "residue", "chain"


class MacromoleculePanel(ToolPanel):
    #: an annotation point was clicked: its index in :meth:`show_annotations`, where on screen
    annotationClicked = Signal(int, QPoint)

    def __init__(
        self,
        host: AssetHost,
        parent: QWidget | None = None,
        *,
        session: WorkbenchSession | None = None,
        current: Callable[[], int | None] | None = None,
        watch_current: Callable[[Callable[[int | None], None]], Callable[[], None]] | None = None,
        commands: menubar.Commands | None = None,
        run: Run | None = None,
        linked: LinkedRow | None = None,
        alignments: Alignments | None = None,
        pharmacophores: Pharmacophores | None = None,
        maps: Maps | None = None,
        panes: Panes | None = None,
        jobs: JobHost | None = None,
    ) -> None:
        super().__init__(parent)
        self.tool_id = TOOL_ID
        #: the viewer's own jobs: they report at its foot and are listed in its own Log (None:
        #: it runs none)
        self.jobs = jobs
        self.linked = linked
        #: the panes its window can hold (View ▸ Panels)
        self.panes: Panes = panes or (lambda: ())
        #: the document's kept alignments, for the Sequence window (None: none are kept)
        self.alignments = alignments
        #: the document's pharmacophores, drawn in their proteins' pockets (None: none are kept)
        self.pharmacophores = pharmacophores
        #: the document's density maps, each drawn as a layer of its own (None: none are kept)
        self.maps = maps
        self._pharmacophores_lit: tuple[tuple[str, int], ...] = ()
        #: the annotation points shown (who shows them decides which), their radii and the lit
        self._annotations: tuple[tuple, np.ndarray, tuple[int, ...]] = ((), np.zeros(0), ())
        self._stop_pharmacophores: Callable[[], None] = lambda: None
        if pharmacophores is not None:
            self._stop_pharmacophores = pharmacophores.changed.connect(self.draw_pharmacophores)
        #: the panel made its session (no document keeps one for it): it closes it too
        self._owns_session = session is None
        if session is None:
            session = WorkbenchSession(
                host,
                deferred=run is not None,
                relabel=linked.relabel if linked is not None else None,
                count_named=linked.naming if linked is not None else None,
            )
        self.session = session
        #: the session's events as Qt signals, for this window's widgets
        self.signals = SessionSignals(session, self)
        #: builds the slow parts in the background while the window is open
        self.builder = Builder(session, run, self) if run is not None else None
        if self.builder is not None:
            session.schedule = self.builder.schedule
        self.view = None
        self.overlay = None
        self._view_page: QWidget | None = None
        self._problem_page: QLabel | None = None
        commands = dict(commands or {})
        self.commands = commands
        self._fitted: set[str] = set()  # proteins the camera has been fitted to
        self.background = DEFAULT_BACKGROUND
        self.pocket_camera = PocketCamera(self)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

        self.tree = StructureTree(self.signals)
        self.tree.focusRequested.connect(self.frame_selection)
        for key, signal in ((REMOVE, self.tree.removeRequested),
                            (RENAME, self.tree.renameRequested),
                            (DUPLICATE, self.tree.duplicateRequested)):  # fmt: skip
            if key in self.commands:
                signal.connect(self.commands[key])
        self.tree.offer(rename=RENAME in self.commands, duplicate=DUPLICATE in self.commands,
                        delete=REMOVE in self.commands)  # fmt: skip
        self.tree.partRequested.connect(self.part_command)
        self._sequence_window: SequenceWindow | None = None
        self._sequence_state: dict = {}  # saved, for the window when it is first made
        self.views = ViewStack()
        if OPEN_FILES in commands:
            self.views.setAcceptDrops(True)
            self.views.filesDropped.connect(commands[OPEN_FILES])
        self.empty = QWidget()  # an empty workspace: File ▸ Open… or Fetch Structure…
        self.views.addWidget(self.empty)
        self.models_bar = ModelsBar(self.signals)
        middle = QWidget()
        stack = QVBoxLayout(middle)
        stack.setContentsMargins(0, 0, 0, 0)
        stack.setSpacing(0)
        stack.addWidget(self.views, 1)
        # Ligand ▸ Torsions: its pane sits under the view, and a picked bond's strain profile is
        # scanned off the window's thread
        self.torsions = LigandTorsions(self, run)
        #: the bonds the Editor pane can reorder, collared in the view while it is open
        self.bonds = EditableBonds(self)
        self.atom_detail = ""  # the status strip's line for the atom under the pointer
        stack.addWidget(self.torsions.pane)
        stack.addWidget(self.models_bar)
        # the workbench says what it is doing at its own foot, not in the window's status bar:
        # what just happened at the left, what the pointer is over at the right
        self.status = StatusStrip()
        self.jobs_indicator: JobsIndicator | None = None
        if jobs is not None:
            self.jobs_indicator = JobsIndicator(jobs.runner)
            self.jobs_indicator.clicked.connect(lambda: show_log(jobs.runner, JOBS))
            self.status.set_jobs(self.jobs_indicator)
            jobs.attach(self, lambda text, _ms: self.status.setText(text))

        self.structures = SideColumn("Structures", "The proteins in the viewer, with their "
                                     "chains, ligands and other parts. Click to hide the list",
                                     self.tree)  # fmt: skip
        self.structures.folding.connect(self._structures_folding)
        self.structures.folded.connect(self._structures_folded)
        self.columns = splitter(Qt.Orientation.Horizontal)
        self.columns.addWidget(self.structures)
        self.columns.addWidget(middle)
        self.columns.setStretchFactor(1, 1)
        self.columns.setCollapsible(0, False)  # hidden by folding, which leaves its strip
        self.columns.setSizes([264, 636])
        self._open_sizes = self.columns.sizes()  # what unfolding the list goes back to
        layout = QVBoxLayout(self)
        # no margins: the workbench fills its window, so a pane docked beside it meets the
        # view at the separator's hairline rather than across a band of empty space
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.menu_bar = menubar.build(self, commands)
        layout.addWidget(self.columns, 1)
        layout.addWidget(self.status)

        QShortcut(QKeySequence(Qt.Key.Key_Escape), self, self._escape)
        QShortcut(QKeySequence.StandardKey.Close, self, self.close_viewer)
        QShortcut(QKeySequence("["), self, lambda: self.models_bar.step(-1))
        QShortcut(QKeySequence("]"), self, lambda: self.models_bar.step(1))
        frame = QShortcut(QKeySequence(Qt.Key.Key_F), self, lambda: self.frame_selection())
        frame.setContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)  # text fields keep "f"
        self.signals.selectionChanged.connect(self.bonds.draw)  # which bonds wear a collar
        self.signals.sceneChanged.connect(self._redraw)
        self.signals.lookChanged.connect(self._relook)
        self.signals.proteinsChanged.connect(self._proteins_changed)
        self.signals.hovered.connect(self._hovered)
        self._make_view()
        self.density = DensityLayers(self, maps, run) if maps is not None else None
        self._redraw()
        self.surface_layers = SurfaceLayers(self, run)
        self._show_page()
        self._stop_watching = watch_current(self.follow_row) if watch_current else lambda: None
        self._stop_rows: Callable[[], None] = lambda: None
        if current is not None:
            self.follow_row(current())
            if linked is not None:
                self._stop_rows = linked.watch(lambda oids: self._row_edited(current(), oids))
            self.signals.edited.connect(lambda: self._structure_edited(current()))

        QWidget.setTabOrder(self.tree, self.views)

    def _structures_folding(self, on: bool) -> None:
        if on:
            self._open_sizes = self.columns.sizes()

    def _structures_folded(self, on: bool) -> None:
        """The 3D view takes the width the list gives up, and gives it back."""
        # nothing to drag while folded: the strip meets the view with no gap between them
        self.columns.setHandleWidth(0 if on else GAP)
        # (Qt lays a handle of no width over its neighbors' edges, where it would take clicks)
        self.columns.handle(1).setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents, on)
        width = self.structures.maximumWidth() if on else self._open_sizes[0]
        self.columns.setSizes([width, max(sum(self.columns.sizes()) - width, 1)])

    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange:
            self._apply_background()  # light or dark, when following the theme

    # how the view draws: background, projection, depth cue (View menu; saved)
    def set_background(self, key: str) -> None:
        self.background = key if key in BACKGROUNDS else THEME
        self._apply_background()

    def _apply_background(self) -> None:
        if self.view is not None:
            color = BACKGROUNDS[self.background][1]
            self.view.set_background(color or self.palette().base().color())
        if self.overlay is not None:
            self.overlay.update()  # labels take the background's colors

    @property
    def orthographic(self) -> bool:
        return self.view is not None and self.view.camera.orthographic

    def set_orthographic(self, on: bool) -> None:
        if self.view is not None:
            self.view.camera.orthographic = on
            self.view.camera_changed()

    @property
    def depth_cue(self) -> bool:
        return self.view is None or self.view.depth_cue

    def set_depth_cue(self, on: bool) -> None:
        if self.view is not None:
            self.view.set_depth_cue(on)

    def export_image(self) -> None:
        from .export import ExportImageDialog

        ExportImageDialog(self).open()

    def copy_image(self) -> bool:
        from .export import copy_image

        return copy_image(self)

    def _escape(self) -> None:
        if self.session.measuring:
            self.session.measure(0)
        elif not self.torsions.unpick():
            self.session.clear_selection()

    def title(self) -> str:
        return "Protein Viewer"

    def close_viewer(self) -> None:
        """Close the viewer's window."""
        self.window().close()

    def toggle_full_screen(self) -> None:
        window = self.window()
        if window is self:
            return  # not in a window of its own
        window.showNormal() if window.isFullScreen() else window.showFullScreen()

    # what the middle shows: the view, why there is none, or nothing (no structures)
    def _show_page(self) -> None:
        if not self.session.displays:
            self.views.setCurrentWidget(self.empty)
        elif self._problem_page is not None:
            self.views.setCurrentWidget(self._problem_page)
        elif self._view_page is not None:
            self.views.setCurrentWidget(self._view_page)

    # the 3D view, or why there is none
    def _make_view(self) -> None:
        if reason := graphics.problem():
            self._no_view(reason)
            return
        from .overlay import MacromoleculeOverlay
        from .view import MacromoleculeView

        self.view = MacromoleculeView()
        self.view.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self._apply_background()
        self.view.failed.connect(lambda: self._no_view(graphics.NO_GPU))
        self.view.atomHovered.connect(self.session.hover)
        self.view.atomClicked.connect(self._clicked)
        self.view.atomDoubleClicked.connect(self._double_clicked)
        self.view.annotationClicked.connect(self.annotationClicked)
        self.view.collarClicked.connect(self._collar_clicked)
        self.view.collarHovered.connect(self._collar_hovered)
        self.view.contextRequested.connect(self._context_menu)
        self.pocket_camera.watch(self.view)
        self.overlay = MacromoleculeOverlay(self.view, self.signals)
        page = QWidget()
        grid = QGridLayout(page)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.addWidget(self.view, 0, 0)
        grid.addWidget(self.overlay, 0, 0)
        self.views.addWidget(page)
        self._view_page = page

    def _no_view(self, reason: str) -> None:
        graphics.set_problem(reason)
        label = QLabel(f"⚠ {reason}")
        label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        label.setWordWrap(True)
        self.views.addWidget(label)
        self._problem_page = label
        if self.view is not None:
            self.view.hide()
            self.overlay.hide()
            self.view = None
        self._show_page()

    # redrawing
    def _redraw(self) -> None:
        if self.view is None:
            return
        from .view import ATOM

        scene = self.session.scene
        view = self.view
        view.set_pick_points(
            scene.pick_atoms, scene.pick_centers, np.full(len(scene.pick_atoms), 1.2)
        )
        view.set_mesh(CARTOON, scene.cartoon, scene.cartoon_look)
        view.set_mesh(LINES, scene.lines, scene.lines_look, owner=ATOM)
        self.draw_cells()
        self.draw_pharmacophores()
        self.draw_annotations()
        drawn = [d for d in scene.displays if d is not self.session.pose
                 and not self.session.solvation.holds(d)]  # fmt: skip
        new = {d.id for d in drawn} - self._fitted
        view.set_scene(scene.geometry, scene.sphere_look, scene.cylinder_look)
        self.torsions.draw()
        self.bonds.draw()  # after the torsions: one of the two owns the collar layer
        if new:
            if not self._fitted:
                view.orient()
            view.fit()
            self._fitted |= new
        self.pocket_camera.apply()  # a focused pocket moves with the model shown

    def draw_cells(self) -> None:
        """Draw the periodic box of each simulation shown over a visible protein."""
        if self.view is None:
            return
        from chemsuite.apps.viewer.look import cell as cells
        from chemsuite.apps.viewer.look import mesh as meshes

        drawn = [cells.drawn(vectors, center, transform)
                 for vectors, center, transform in self.session.solvation.cells(
                     self.session.displays)]  # fmt: skip
        mesh = meshes.join([m for m, _look in drawn])
        look = (np.concatenate([look for _m, look in drawn]) if drawn
                else np.zeros((0, meshes.LOOK_FLOATS), np.float32))  # fmt: skip
        self.view.set_mesh(CELL, mesh, look)

    def shown_pharmacophores(self) -> list:
        """What the pharmacophore layer draws: a ``look.pharmacophore.Shown`` for each kept
        hypothesis that is shown and whose protein is shown."""
        from chemsuite.apps.viewer.look import pharmacophore as looks

        if self.pharmacophores is None:
            return []
        here = {d.id for d in self.session.displays if d.visible}
        return [
            looks.Shown(one.id, one.hypothesis, one.hidden)
            for one in self.pharmacophores
            if one.visible and one.protein in here
        ]

    def draw_pharmacophores(self) -> None:
        """Draw the visible proteins' pharmacophores as their own layer (the store changed, or
        a protein appeared or went). Selecting rows in the Pharmacophores panel lights them:
        the mesh carries no atom, so the view's hover cannot touch it."""
        if self.view is None or self.pharmacophores is None:
            return
        from chemsuite.apps.viewer.look import pharmacophore as looks

        mesh, look = looks.drawn(self.shown_pharmacophores(), self._pharmacophores_lit)
        self.view.set_mesh(PHARM, mesh, look, transparent=True)

    def light_pharmacophores(self, lit: Sequence[tuple[str, int]]) -> None:
        """Light the features *lit* names, (hypothesis id, feature index) each (the selection
        in the Pharmacophores panel)."""
        self._pharmacophores_lit = tuple(lit)
        self.draw_pharmacophores()

    def show_annotations(
        self, points: Sequence, radii: np.ndarray, lit: Sequence[int] = ()
    ) -> None:
        """Draw *points* (``pharmacophore.annotate.Annotation`` each) as their own layer, each
        picked by a click before any atom (:attr:`annotationClicked`); *lit* numbers the ones
        drawn lit. Which points these are is the caller's to say; none clears them."""
        self._annotations = (tuple(points), np.asarray(radii, float), tuple(lit))
        self.draw_annotations()

    def annotations(self) -> tuple:
        """The annotation points shown, in the order :attr:`annotationClicked` numbers them."""
        return self._annotations[0]

    def lit_annotations(self) -> tuple[int, ...]:
        return self._annotations[2]

    def draw_annotations(self) -> None:
        if self.view is None:
            return
        from chemsuite.apps.viewer.look import pharmacophore as looks

        points, radii, lit = self._annotations
        mesh, look = looks.annotations_drawn(points, radii, lit)
        self.view.set_mesh(ANNOTATIONS, mesh, look, transparent=True)
        centers = np.array([p.center for p in points], float).reshape(-1, 3)
        self.view.set_annotation_points(centers, radii)

    def _relook(self) -> None:
        if self.view is None:
            return
        scene = self.session.scene
        self.view.set_look(scene.sphere_look, scene.cylinder_look)
        self.view.set_mesh_look(CARTOON, scene.cartoon_look)

    def _proteins_changed(self) -> None:
        self._fitted &= {d.id for d in self.session.displays if d.visible}
        self._show_page()

    # the camera
    def frame_selection(self) -> None:
        """Fit the selection (everything, when nothing is selected) to the view."""
        if self.view is None:
            return
        positions = self._selected_positions()
        if not len(positions):
            self.view.fit()
            return
        self.view.frame(positions, np.full(len(positions), 1.5))

    def center_selection(self) -> None:
        """Bring the selection to the middle of the view, at the zoom it has."""
        if self.view is not None:
            self.view.center(self._selected_positions())

    def _selected_positions(self) -> np.ndarray:
        points = [d.xyz[d.selected] for d in self.session.displays if d.visible]
        return np.concatenate([np.zeros((0, 3)), *points])

    def frame_atoms(self, positions: np.ndarray) -> None:
        """Bring these atoms (a residue, or the two either side of a gap) to the middle of the
        view, with at least :data:`AROUND` Å of their surroundings: a report line zooms to
        its residue, never to a side chain filling the screen."""
        if self.view is None or not len(positions):
            return
        center = positions.mean(axis=0)
        reach = np.linalg.norm(positions - center, axis=1)
        self.view.frame(positions, np.maximum(1.5, AROUND - reach))

    def reset_view(self) -> None:
        if self.view is not None:
            self.view.reset_view()

    # picking in the view: an atom, its residue or its chain
    def _mask(self, atom: int, scope: str):
        found = self.session.scene.locate(atom)
        if found is None or found[0] is self.session.pose:  # a pose is not selected
            return None
        if self.session.solvation.holds(found[0]):  # nor is a simulation's added water
            return None
        shown, index = found
        s = shown.structure
        if scope == ATOM and shown.styles[index] == scenes.HIDDEN:
            scope = RESIDUE  # a cartoon picked through its trace: no atom is drawn there
        if scope == ATOM:
            mask = np.zeros(s.n_atoms, bool)
            mask[index] = True
        elif scope == CHAIN:
            mask = s.atom_chain == s.atom_chain[index]
        else:
            mask = s.residue_of == s.residue_of[index]
        return {shown.id: mask & shown.active}

    def _clicked(self, atom: int, modifiers) -> None:
        if self.session.pick(atom):  # measuring
            return
        mode = SET
        if modifiers & Qt.KeyboardModifier.ShiftModifier:
            mode = ADD
        elif modifiers & Qt.KeyboardModifier.ControlModifier:
            mode = TOGGLE
        scope = CHAIN if modifiers & Qt.KeyboardModifier.AltModifier else ATOM
        masks = self._mask(atom, scope)
        if masks is None:
            if mode == SET:
                self.session.clear_selection()
            return
        self.session.select(masks, mode)

    # the collar layer: the torsion grades, or the bonds the Editor pane can reorder
    def _collar_clicked(self, index: int) -> None:
        self.bonds.clicked(index) if self.bonds.on else self.torsions.clicked(index)

    def _collar_hovered(self, index: int) -> None:
        self.bonds.hovered(index) if self.bonds.on else self.torsions.hovered(index)

    def show_torsions(self, on: bool) -> None:
        """Ligand ▸ Torsions. The view has one collar layer, so the Editor's bonds give it up
        while the grades are shown."""
        if on:
            self.bonds.set_on(False)
        self.torsions.set_on(on)

    def edit_bonds(self, on: bool) -> None:
        """Collar the bonds that can be reordered (the Editor pane opened or closed); the
        torsion grades give up the collar layer while they are shown."""
        if on:
            self.torsions.set_on(False)
        self.bonds.set_on(on)

    def _double_clicked(self, atom: int) -> None:
        masks = self._mask(atom, RESIDUE)
        if masks is not None:
            self.session.select(masks, SET)

    # editing (Edit menu): each edit is one undoable step of the document
    def delete_selection(self) -> int:
        """Delete the selected atoms; how many went (the status line says why none did)."""
        named = sum(self.session.rows_naming(d.id, d.selected)
                    for d in self.session.displays if d.visible)  # fmt: skip
        try:
            count = self.session.delete_selected()
        except EditError as error:
            self.status.setText(f"⚠ {error}")
            return 0
        if count:
            said = f"Deleted {count} atom{'s' if count != 1 else ''}"
            if named:
                said += f"; {named} table row(s) name a residue that lost atoms"
            self.status.setText(said)
        return count

    def set_element(self, symbol: str) -> bool:
        return self._edit(self.session.set_element, symbol)

    def set_charge(self, charge: int) -> bool:
        return self._edit(self.session.set_charge, charge)

    def _edit(self, edit: Callable[..., None], *args) -> bool:
        try:
            edit(*args)
        except EditError as error:
            self.status.setText(f"⚠ {error}")
            return False
        return True

    def undo(self) -> str | None:
        """Undo the viewer's last step (the table has its own)."""
        label = self.session.store.undo()
        self.status.setText(f"Undid {label}" if label else "")
        return label

    def redo(self) -> str | None:
        label = self.session.store.redo()
        self.status.setText(f"Redid {label}" if label else "")
        return label

    def rename_residue(self):
        from . import edit_dialogs

        return edit_dialogs.rename_residue(self)

    def rename_chain(self):
        from . import edit_dialogs

        return edit_dialogs.rename_chain(self)

    def part_command(self, command: str, protein: str, expression: str, what: str, kind: str):
        """A part's command from the proteins list (rename, duplicate, delete)."""
        from . import edit_dialogs

        return edit_dialogs.part_command(self, command, protein, expression, what, kind)

    def renumber(self):
        from . import edit_dialogs

        return edit_dialogs.renumber(self)

    # the Sequence window
    @property
    def sequence_window(self) -> SequenceWindow:
        """The Sequence window, made when first asked for."""
        if self._sequence_window is None:
            window = SequenceWindow(self.signals, self, self.alignments)
            window.strip.residueHovered.connect(self._sequence_hovered)
            for key in (QKeySequence.StandardKey.Delete, QKeySequence(Qt.Key.Key_Backspace)):
                QShortcut(QKeySequence(key), window, self.delete_selection)
            QShortcut(QKeySequence(QKeySequence.StandardKey.Undo), window, self.undo)
            QShortcut(QKeySequence(QKeySequence.StandardKey.Redo), window, self.redo)
            QShortcut(QKeySequence(Qt.Key.Key_Escape), window, self.session.clear_selection)
            self._sequence_window = window
            window.set_state(self._sequence_state)
        return self._sequence_window

    @property
    def sequence(self) -> SequenceView:
        return self.sequence_window.view

    def show_sequence(self, on: bool = True) -> None:
        window = self.sequence_window
        if not on:
            window.hide()
            return
        window.show()
        window.raise_()
        window.activateWindow()

    def sequence_shown(self) -> bool:
        return self._sequence_window is not None and self._sequence_window.isVisible()

    def sequence_hidden_kinds(self) -> set[int]:
        """The kind rows (waters, ions…) the Sequence window leaves out."""
        if self._sequence_window is not None:
            return set(self._sequence_window.strip.hidden_kinds)
        return {int(k) for k in self._sequence_state.get("hidden", []) if isinstance(k, int)}

    def hide_sequence_kind(self, kind: int, hidden: bool) -> None:
        self.sequence_window.set_hidden(kind, hidden)

    def show_alignment(self, id: str | None) -> None:
        """Show kept alignment *id* in the Sequence window (None: the chains), and open it."""
        self.sequence_window.set_alignment(id)
        if id is not None:
            self.show_sequence()

    def sequence_alignment(self) -> str | None:
        """The kept alignment the Sequence window shows, if any."""
        if self._sequence_window is not None:
            shown = self._sequence_window.strip.shown_alignment()
            return shown.id if shown is not None else None
        saved = self._sequence_state.get("alignment")
        return saved if isinstance(saved, str) else None

    def sequence_conservation(self) -> bool:
        if self._sequence_window is not None:
            return self._sequence_window.strip.conservation
        return self._sequence_state.get("conservation") is not False

    def show_conservation(self, on: bool) -> None:
        self.sequence_window.set_conservation(on)

    def color_by_conservation(self) -> int:
        """Color the residues of the alignment the Sequence window shows by conservation;
        returns how many were colored."""
        id = self.sequence_alignment()
        found = self.alignments.get(id) if self.alignments is not None and id else None
        if found is None:
            return 0
        count = conservation.color_by_conservation(self.session, found)
        self.status.setText(
            f"Colored {count:,} residues by conservation ({found.title})"
            if count
            else "Conservation needs two of the aligned chains shown"
        )
        return count

    def _context_menu(self, atom: int, where) -> None:
        menu = menus.context_menu(
            self.session,
            atom,
            self,
            frame=self.frame_selection,
            center=self.center_selection,
            copy_as=self.copy_selection,
            panel=self,
        )
        menu.exec(where)

    # the table's current row: its ligand, in its pocket
    def follow_row(self, oid: int | None) -> bool:
        """Focus the pose or ligand that row *oid* names, if its protein is shown here."""
        if self.linked is None:
            return False
        if self.linked.follow(self.session, oid):
            return True
        missing = self.linked.missing(self.session, oid)
        if missing:
            self.status.setText(f"Structure {missing} is not in this document")
        return False

    def _structure_edited(self, oid: int | None) -> None:
        if not self.session.focus_area:  # a residue focused to work on it stays in focus
            self.follow_row(oid)

    def _row_edited(self, oid: int | None, oids: np.ndarray) -> None:
        if oid is not None and oid in oids:
            self.follow_row(oid)

    # copying
    def copy_selection(self, fmt: str) -> str:
        """Copy the selected atoms as PDB or mmCIF text (each protein with a selection), or the
        selected ligands as SMILES."""
        text = self.selected_smiles() if fmt == menus.SMILES else self.selection_text(fmt)
        if text:
            QGuiApplication.clipboard().setText(text)
        return text

    def selection_text(self, fmt: str) -> str:
        """The selected atoms of every shown protein as one PDB or mmCIF file; chains whose ID
        another protein took first are renamed, and the status line says so."""
        shown = [d for d in self.session.displays if d.visible and d.selected.any()]
        if not shown:
            return ""
        text, renamed = protein_io.to_text_many([(d.structure, d.selected) for d in shown], fmt)
        if renamed:
            said = ", ".join(f"{shown[k].name} {old} → {new}"
                             for (k, old), new in renamed.items())  # fmt: skip
            self.status.setText(f"Chains renamed: {said}")
        return text

    def selected_smiles(self) -> str:
        """The ligands with a selected atom as SMILES, one a line, protonated as the structure
        holds them: once the protein has been prepared that is the protomer Prepare chose,
        charges and all."""
        lines = []
        for shown in self.session.displays:
            if shown.visible and shown.selected.any():
                s = shown.structure
                chosen = np.unique(s.residue_of[shown.selected])
                chosen = chosen[s.res_kind[chosen] == LIGAND]
                lines += [molecules.smiles_of(s, int(residue)) for residue in chosen]
        return "\n".join(line for line in lines if line)

    # hover: the view and the sequence light up the residue; the strip's right zone names the
    # atom, so what the pointer is over never overwrites what just happened
    def _hovered(self, protein: str, atom: int) -> None:
        shown = self.session.shown(protein)
        if shown is None:
            self._atom_detail("")
            self._light(None, -1)
            return
        s = shown.structure
        b = f"  B {s.b[atom]:.1f}" if s.b[atom] else ""
        contacts = self.session.interactions_of(protein, atom)
        more = "".join(f"  ·  {c}" for c in contacts[:2])
        self._atom_detail(f"{shown.name}  {s.atom_label(atom)}{b}{more}")
        self._light(shown, int(s.residue_of[atom]))

    def _atom_detail(self, text: str) -> None:
        """The atom under the pointer's line; a torsion collar under it goes first."""
        self.atom_detail = text
        if self.torsions.hovering < 0:
            self.status.set_detail(text)

    def _sequence_hovered(self, protein: str, residue: int) -> None:
        shown = self.session.display(protein)
        self._light(shown, residue)
        if shown is not None and residue >= 0:
            said = f"{shown.name}  {shown.structure.residue_label(residue)}"
        else:
            said = ""
        self.status.set_detail(said)
        if self._sequence_window is not None:
            self._sequence_window.status.setText(said)

    def _light(self, shown, residue: int) -> None:
        if self.view is None:
            return
        if shown is None or residue < 0 or shown not in self.session.scene.displays:
            self.view.set_hover([])
            return
        span = shown.structure.atoms_of(residue)
        scene = self.session.scene
        atoms = scene.global_atoms(shown, np.arange(span.start, span.stop))
        self.view.set_hover(atoms, scene.global_residues(shown, np.array([residue])))

    # saving
    def view_state(self) -> dict:
        """How the view draws: background, depth cue and camera (the document's protein
        workspace keeps them)."""
        state = {"background": self.background, "depth_cue": self.depth_cue}
        state.update(self.torsions.state())
        if self.view is not None:
            state["camera"] = self.view.camera.state()  # orthographic or not, too
        return state

    def set_view_state(self, state: Mapping) -> None:
        self.set_background(str(state.get("background", DEFAULT_BACKGROUND)))
        self.set_depth_cue(state.get("depth_cue") is not False)
        self.torsions.set_state(state)
        camera = state.get("camera")
        if isinstance(camera, dict) and self.view is not None:
            self.view.set_camera(Camera.from_state(camera))
            self._fitted = {d.id for d in self.session.displays if d.visible}

    def state(self) -> dict:
        """The window's layout (column sizes, the Sequence window). A panel with a session of
        its own adds the session and the view; a document's workspace saves those itself."""
        folded = self.structures.is_folded()
        state = {
            "columns": self._open_sizes if folded else self.columns.sizes(),
            "structures_folded": folded,
            "sequence": (
                self._sequence_window.state()
                if self._sequence_window is not None
                else self._sequence_state
            ),
        }
        if self._owns_session:
            state["session"] = self.session.state()
            state.update(self.view_state())
        return state

    def set_state(self, state: Mapping) -> None:
        session = state.get("session")
        if isinstance(session, dict):
            self.session.set_state(session)
        sizes = state.get("columns")
        if isinstance(sizes, list) and len(sizes) == self.columns.count():
            self.columns.setSizes([int(v) for v in sizes])
        self.structures.fold(state.get("structures_folded") is True)
        if self.structures.is_folded() and isinstance(sizes, list) and len(sizes) == 2:
            self._open_sizes = [int(v) for v in sizes]  # as saved, not as laid out so far
        sequence = state.get("sequence")
        self._sequence_state = dict(sequence) if isinstance(sequence, dict) else {}
        if self._sequence_window is not None or self._sequence_state.get("open") is True:
            self.sequence_window.set_state(self._sequence_state)
        if any(key in state for key in ("background", "depth_cue", "camera")):
            self.set_view_state(state)

    def close_panel(self) -> None:
        """Let go of the session and the document: its window calls this when closed, then
        deletes the panel, so nothing may still call into it. A session the document keeps
        lives on, for the window to attach to when it opens again."""
        if self.jobs is not None:
            self.jobs.detach(self)  # they go on, and report to the next viewer
        self._stop_watching()
        self._stop_watching = lambda: None
        self._stop_rows()
        self._stop_rows = lambda: None
        self._stop_pharmacophores()
        self._stop_pharmacophores = lambda: None
        if self.density is not None:
            self.density.close()
        self.surface_layers.close()
        if self._sequence_window is not None:
            self._sequence_state = self._sequence_window.state()
            self._sequence_window.hide()
        self.signals.close()
        if self.builder is not None:
            self.builder.cancel_all()
            if self.session.schedule == self.builder.schedule:
                self.session.schedule = None
        if self._owns_session:
            self.session.close()

    def closeEvent(self, event) -> None:
        self.close_panel()
        super().closeEvent(event)
