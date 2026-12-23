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
"""The Protein Viewer's menu bar: the viewer is a window of its own, so everything it
does is here (and in the right-click menus), not in toolbar buttons.

The menus go by what is being worked on:

- File: a new session; open (recent files too) and fetch structures, sessions and maps;
  import a pharmacophore; save the session; Export (the structures, the selection, an image, a
  pharmacophore); clear the session.
- Edit: undo and redo the viewer's own steps; copy the selection; the Editor pane (elements,
  charges, groups, bond orders); delete the selection, rename or renumber its residues or chain.
- Select: everything, kinds, chains, around the selection, saved selections.
- Display: everything drawn. Show, Hide, Color, Label (on the selection); Hydrogens, Surfaces,
  Density; measurements.
- Structure: what is done to a protein (Prepare…, Superpose…), each in its tool's own dialog.
- Ligand: a ligand in its pocket (focus), its interactions and torsions,
  pharmacophores, and ligands and their interactions to the table.
- Simulation: dock ligands and rescore poses; build a system, restrain it, simulate it;
  the systems and runs made.
- View: the camera and background, which panels show, the table's window, full screen.
- Sequence (pinned at the right): the Sequence window, alignments, which kind rows show.
- Log (a button at the far right; in a Window menu on macOS): the viewer's own jobs and messages.

Menus are filled when they open, so they always match the session. A menu's on/off items leave
it open (:mod:`.toggle_menu`).
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QActionGroup, QColor, QKeySequence
from PySide6.QtWidgets import QFileDialog, QHBoxLayout, QMenu, QMenuBar, QToolButton, QWidget

from chemsuite.apps.viewer.chem import interactions as contacts
from chemsuite.apps.viewer.structure import io as protein_io
from chemsuite.apps.viewer.structure.sequence import KIND_ROWS
from chemsuite.core.settings import VIEWER_RECENT
from chemsuite.ui.shell import recent
from chemsuite.ui.shell.log_button import LogButton, as_menu_title
from chemsuite.ui.shell.log_window import show_log

from . import density_menu, menus, panes, pharmacophore_files, select_menu
from .toggle_menu import ToggleMenu

if TYPE_CHECKING:
    from chemsuite.apps.viewer.workspace.session import WorkbenchSession

    from .panel import MacromoleculePanel

#: View ▸ Background: the theme's (light or dark), or a fixed colour for figures
THEME = "theme"
BACKGROUNDS = {
    THEME: ("Theme", None),
    "white": ("White", QColor(255, 255, 255)),
    "grey": ("Grey", QColor(128, 128, 128)),
    "black": ("Black", QColor(0, 0, 0)),
}
#: a new viewer's background
DEFAULT_BACKGROUND = "black"

#: the commands a tool hands the panel (each opens its own dialog or job)
OPEN = "open"
OPEN_FILES = "open_files"  # files dropped on the view: (paths)
OPEN_RECENT = "open_recent"  # a file opened or saved before (File ▸ Open Recent): (path)
FETCH = "fetch"
OPEN_MAP = "open_map"  # a density map file over a protein (File ▸ Open Map…)
FETCH_MAP = "fetch_map"  # a protein's deposited density map (File ▸ Fetch Map…)
EXTRACT = "extract"
LIGAND = "ligand"  # add one ligand's row: (protein id, residue)
PROFILE = "profile"  # each ligand row's interactions, as columns
REMOVE = "remove"  # delete a structure: (structure id)
RENAME = "rename"  # rename a structure: (structure id)
DUPLICATE = "duplicate"  # copy a structure, look and all: (structure id)
NEW = "new"  # an empty session
SAVE_SESSION = "save_session"  # every structure and how it looks, to the session's file
SAVE_AS = "save_as"  # the same, to a file asked for
CLEAR = "clear"  # every structure removed: an empty workspace
PREPARE = "prepare"  # hydrogens, flips and protonation states (Structure ▸ Prepare…)
INSPECT = "inspect"  # every issue and choice, to tick and overrule (Structure ▸ Inspect…)
MINIMISE = "minimise"  # a prepared protein minimised, as a new one (Structure ▸ Minimise…)
SIMULATE = "simulate"  # molecular dynamics of a prepared protein (Simulation ▸ Simulate…)
SIMULATIONS = "simulations"  # the document's MD runs, listed (Simulation ▸ Simulations)
SYSTEMS = "systems"  # the document's built MD systems, listed (Simulation ▸ Systems)
BUILD_SYSTEM = "build-system"  # a prepared protein solvated for MD (Simulation ▸ Build System…)
RESTRAINTS = "restraints"  # what holds atoms in MD runs, listed (Simulation ▸ Restraints)
DOCK = "dock"  # dock the table's ligands into a pocket (Simulation ▸ Dock…)
RESCORE = "rescore"  # score poses that already exist (Simulation ▸ Rescore Poses…)
PHARMACOPHORE = "pharmacophore"  # build one from the pocket (the Pharmacophores panel's Build…)
PHARMACOPHORES = "pharmacophores"  # the document's pharmacophores, listed (Ligand ▸ Pharmacophores)
ALIGN = "align"  # chains aligned and kept with the document (Sequence ▸ Align Sequences…)
SUPERPOSE = "superpose"  # proteins moved onto a reference (Structure ▸ Superpose Proteins…)
REGIONS = "regions"  # family landmarks found, listed and colored (Structure ▸ Annotate)
EDITOR = "editor"  # the pane that edits atoms, groups and bonds (Edit ▸ Editor)
SURFACES = "surfaces"  # the proteins' surfaces, made and listed (Display ▸ Surfaces)
SHOW_TABLE = "show_table"  # bring the document's table window forward
Commands = Mapping[str, Callable[..., object]]
MENUS = ("File", "Edit", "Select", "Display", "Structure", "Ligand", "Simulation", "View")
#: pinned at the right of the bar (after the other menus where the bar is the system's: macOS)
SEQUENCE = "Sequence"


class MenuBar(QMenuBar):
    """The viewer's menu bar, holding the Sequence menu apart from the others."""

    def __init__(self, parent) -> None:
        super().__init__(parent)
        self.sequence = QMenu(SEQUENCE, self)
        self.log_button: LogButton | None = None  # none on macOS, or with no jobs to log

    def menus(self) -> dict[str, QMenu]:
        """Every menu by its title, the Sequence menu included."""
        found = {a.text(): a.menu() for a in self.actions() if a.menu() is not None}
        return {**found, SEQUENCE: self.sequence}


def build(panel: MacromoleculePanel, commands: Commands) -> MenuBar:
    """The menu bar; its window shows it (it stays hidden while the panel has no window)."""
    bar = MenuBar(panel)
    bar.hide()
    fills = (
        lambda m: _file(m, panel, commands),
        lambda m: _edit(m, panel, commands),
        lambda m: _select(m, panel),
        lambda m: _display(m, panel, commands),
        lambda m: _structure(m, panel, commands),
        lambda m: _ligand(m, panel, commands),
        lambda m: _simulation(m, panel, commands),
        lambda m: _view(m, panel, commands),
    )
    filled = []
    for title, fill in zip(MENUS, fills, strict=True):
        menu = ToggleMenu(title, bar)
        bar.addMenu(menu)
        menu.setToolTipsVisible(True)
        menu.aboutToShow.connect(lambda m=menu, f=fill: (m.clear(), f(m)))
        filled.append((menu, fill))
    _pin_right(bar, panel)
    bar.sequence.setToolTipsVisible(True)
    bar.sequence.aboutToShow.connect(
        lambda: (bar.sequence.clear(), _sequence(bar.sequence, panel, commands))
    )
    filled.append((bar.sequence, lambda m: _sequence(m, panel, commands)))

    def refresh() -> None:
        """Fill the closed menus again, so their shortcuts are enabled as the session allows
        (a disabled action's shortcut does nothing)."""
        for menu, fill in filled:
            if not menu.isVisible():
                menu.clear()
                fill(menu)

    # through the window's own SessionSignals, not the session's plain events: those outlive
    # the window, and a closed window's deleted menus must not be filled again
    signals = panel.signals
    for signal in (signals.selectionChanged, signals.proteinsChanged, signals.sceneChanged):
        signal.connect(refresh)
    refresh()
    return bar


def _pin_right(bar: MenuBar, panel: MacromoleculePanel) -> None:
    """The Sequence menu and then the Log button at the far right, in the bar's corner; where
    the system draws the bar (macOS, which has no corner), the last menus: Sequence, and a
    Window menu holding Log. A viewer with no jobs of its own has no Log."""
    jobs, indicator = panel.jobs, panel.jobs_indicator
    log = QAction("Log", bar)
    if jobs is not None:
        log.triggered.connect(lambda: show_log(jobs.runner))
    if bar.isNativeMenuBar():
        bar.addMenu(bar.sequence)
        if jobs is not None:
            bar.addMenu("Window").addAction(log)
        return
    sequence = QToolButton()
    sequence.setText(SEQUENCE)
    sequence.setMenu(bar.sequence)
    sequence.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
    buttons = [sequence]
    if indicator is not None:
        bar.log_button = LogButton(log, indicator)
        buttons.append(bar.log_button)
    corner = QWidget(bar)
    row = QHBoxLayout(corner)
    row.setContentsMargins(0, 0, 8, 2)  # level with the menu titles, as in the table's window
    row.setSpacing(2)
    for button in buttons:
        as_menu_title(button)
        row.addWidget(button)
    bar.setCornerWidget(corner, Qt.Corner.TopRightCorner)


def _command(menu: QMenu, title: str, commands: Commands, key: str, *args):
    action = menu.addAction(title, lambda: commands[key](*args) if key in commands else None)
    action.setEnabled(key in commands)
    return action


def _file(menu: QMenu, panel: MacromoleculePanel, commands: Commands) -> None:
    shown = panel.session.displays
    _command(menu, "New", commands, NEW).setShortcut(QKeySequence.StandardKey.New)
    _command(menu, "Open…", commands, OPEN).setShortcut(QKeySequence.StandardKey.Open)
    before = menu.addMenu("Open Recent")
    before.setEnabled(OPEN_RECENT in commands)
    # filled as it opens, not with this menu, which is filled at every change of the selection
    before.aboutToShow.connect(lambda: recent.fill(before, VIEWER_RECENT, commands[OPEN_RECENT]))
    _command(menu, "Fetch Structure…", commands, FETCH).setShortcut(QKeySequence("Ctrl+Shift+O"))
    open_map = _command(menu, "Open Map…", commands, OPEN_MAP)
    open_map.setToolTip("A CCP4 or MRC density map, drawn over one of the structures")
    open_map.setEnabled(OPEN_MAP in commands and bool(shown))
    fetch_map = _command(menu, "Fetch Map…", commands, FETCH_MAP)
    fetch_map.setToolTip("A structure's deposited map: from PDBe for X-ray, EMDB for cryo-EM")
    fetch_map.setEnabled(FETCH_MAP in commands and bool(shown))
    _, why = pharmacophore_files.protein_in_hand(panel)
    opening = menu.addAction(
        "Import Pharmacophore…",
        lambda: pharmacophore_files.import_file(panel, then=_shows(commands, PHARMACOPHORES)),
    )
    opening.setToolTip("A MOE .ph4 or LigandScout .pml, kept with the protein in hand")
    opening.setEnabled(not why and panel.pharmacophores is not None)
    menu.addSeparator()
    save = _command(menu, "Save", commands, SAVE_SESSION)
    save.setShortcut(QKeySequence.StandardKey.Save)
    save.setToolTip("Every structure, how it looks, selections, focus, labels, measurements, "
                    "reports and poses, in one session file")  # fmt: skip
    _command(menu, "Save As…", commands, SAVE_AS).setShortcut(QKeySequence("Ctrl+Shift+S"))
    _export(menu.addMenu("Export"), panel)
    menu.addSeparator()
    clear = _command(menu, "Clear Session…", commands, CLEAR)
    clear.setToolTip("Remove every structure: an empty workspace")
    clear.setEnabled(CLEAR in commands and bool(shown))


def _export(menu: QMenu, panel: MacromoleculePanel) -> None:
    """File ▸ Export: the structures, the selection, an image, or a pharmacophore the document
    keeps (one entry each; the Pharmacophores panel need not be open)."""
    menu.setToolTipsVisible(True)
    structures = menu.addAction("Structures…", lambda: save_structures(panel))
    structures.setToolTip("Every shown structure in one PDB or mmCIF file")
    structures.setEnabled(any(d.visible for d in panel.session.displays))
    selection = menu.addAction("Selection…", lambda: save_selection(panel))
    selection.setToolTip("The selected atoms as a PDB or mmCIF file")
    selection.setEnabled(panel.session.selected_count() > 0)
    image = menu.addAction("Image…", panel.export_image)
    image.setShortcut(QKeySequence("Ctrl+E"))
    image.setEnabled(panel.view is not None and bool(panel.session.displays))
    kept = pharmacophore_files.exportable(panel)
    exporting = menu.addMenu("Pharmacophore")
    exporting.setEnabled(bool(kept))
    for one in kept:
        exporting.addAction(one.name, lambda id=one.id: pharmacophore_files.export(panel, id))


def _shows(commands: Commands, key: str):
    """The command *key*, for a caller that runs it only if it finished its own work."""
    if key not in commands:
        return None
    return lambda: commands[key]()


def _edit(menu: QMenu, panel: MacromoleculePanel, commands: Commands) -> None:
    selected = panel.session.selected_count() > 0
    history = panel.session.store.history
    undo = menu.addAction(_step("Undo", history.undo_label), panel.undo)
    undo.setShortcut(QKeySequence.StandardKey.Undo)
    undo.setEnabled(history.can_undo)
    redo = menu.addAction(_step("Redo", history.redo_label), panel.redo)
    redo.setShortcut(QKeySequence.StandardKey.Redo)
    redo.setEnabled(history.can_redo)
    menu.addSeparator()
    copy = menu.addAction("Copy", lambda: panel.copy_selection(protein_io.PDB))
    copy.setShortcut(QKeySequence.StandardKey.Copy)
    copy.setToolTip("Copy the selected atoms as PDB text")
    copy.setEnabled(selected)
    copying = menu.addMenu("Copy Selection As")
    copying.addAction("PDB", lambda: panel.copy_selection(protein_io.PDB))
    copying.addAction("mmCIF", lambda: panel.copy_selection(protein_io.MMCIF))
    copying.setEnabled(selected)
    image = menu.addAction("Copy Image", panel.copy_image)
    image.setShortcut(QKeySequence("Ctrl+Shift+C"))
    image.setEnabled(panel.view is not None and bool(panel.session.displays))
    menu.addSeparator()
    editor = _command(menu, "Editor", commands, EDITOR)
    editor.setToolTip("Edit the structure in hand: the selected atoms' element and charge, a "
                      "functional group in place of an atom, and a bond's order")  # fmt: skip
    menu.addSeparator()
    menus.fill_edit(menu, panel)


def _step(verb: str, label: str | None) -> str:
    return f"{verb} {label}" if label else verb


def _select(menu: QMenu, panel: MacromoleculePanel) -> None:
    session = panel.session
    everything = menu.addAction("All", lambda: session.select_text("all"))
    everything.setShortcut(QKeySequence.StandardKey.SelectAll)
    menu.addSeparator()
    select_menu.fill(menu, session, panel, panel.status.setText)
    menu.addSeparator()
    clear = menu.addAction("Clear Selection", session.clear_selection)
    clear.setEnabled(session.selected_count() > 0)


def _display(menu: QMenu, panel: MacromoleculePanel, commands: Commands) -> None:
    session = panel.session
    menus.fill_show(menu.addMenu("Show"), session)
    menus.fill_hide(menu.addMenu("Hide"), session)
    conservation = panel.color_by_conservation if panel.sequence_alignment() else None
    menus.fill_colour(menu.addMenu("Color"), session, panel, conservation)
    menus.fill_label(menu.addMenu("Label"), session)
    menu.addSeparator()
    menus.fill_hydrogens(menu.addMenu("Hydrogens"), session)
    kept = _command(menu, "Surfaces", commands, SURFACES)
    kept.setToolTip("Make surfaces of proteins, chains, selections and ligand pockets, and show, "
                    "color and change each on its own")  # fmt: skip
    density = ToggleMenu("Density", menu)
    menu.addMenu(density)
    density_menu.fill_density(density, panel)
    menu.addSeparator()
    menus.fill_measure(menu.addMenu("Measure"), session)


def _interactions(menu: ToggleMenu, session: WorkbenchSession) -> None:
    """Ligand ▸ Interactions: whether they are drawn, and which types."""
    menu.setToolTipsVisible(True)
    shown = menu.toggle(
        "Show Interactions",
        lambda: session.show_interactions(not session.interactions_shown),
        session.interactions_shown,
        lambda: session.interactions_shown,
    )
    shown.setToolTip(
        "Show the interactions of the selection, or of every ligand when nothing is selected"
    )
    strength = menu.toggle(
        "Show Strength",
        lambda: session.show_interaction_strength(not session.interaction_strength_shown),
        session.interaction_strength_shown,
        lambda: session.interaction_strength_shown,
    )
    strength.setToolTip(
        "A collar on each interaction line, longer the nearer it is to its type's ideal "
        "distance and angle (0 to 1; compares interactions of one type, not an energy)"
    )
    menu.addSeparator()
    for kind, title in contacts.NAMES.items():
        menu.toggle(
            title,
            lambda k=kind: session.show_interaction_kind(k, not session.interaction_kind_shown(k)),
            session.interaction_kind_shown(kind),
            lambda k=kind: session.interaction_kind_shown(k),
        )


def _view(menu: ToggleMenu, panel: MacromoleculePanel, commands: Commands) -> None:
    menu.addAction("Frame Selection", panel.frame_selection).setToolTip(
        "Fit the selection (everything, when nothing is selected) to the view (F)"
    )
    center = menu.addAction("Center Selection", panel.center_selection)
    center.setToolTip("Bring the selection to the middle of the view without zooming")
    center.setEnabled(panel.session.selected_count() > 0)
    menu.addAction("Reset View", panel.reset_view)
    menu.addSeparator()
    background = menu.addMenu("Background")
    group = QActionGroup(background)
    for key, (title, _colour) in BACKGROUNDS.items():
        action = background.addAction(title, lambda k=key: panel.set_background(k))
        action.setCheckable(True)
        action.setChecked(panel.background == key)
        group.addAction(action)
    ortho = menu.toggle("Orthographic", lambda: panel.set_orthographic(not panel.orthographic),
                        panel.orthographic)  # fmt: skip
    ortho.setToolTip("Parallel projection: no perspective, sizes compare across depth")
    cue = menu.toggle("Depth Cue", lambda: panel.set_depth_cue(not panel.depth_cue),
                      panel.depth_cue)  # fmt: skip
    cue.setToolTip("Fade what lies further back into the background (fog)")
    for action in (ortho, cue):
        action.setEnabled(panel.view is not None)
    menu.addSeparator()
    section = panel.structures
    structures = panes.Pane("Structures List", not section.is_folded(), True,
                            lambda: section.fold(not section.is_folded()))  # fmt: skip
    shown = ToggleMenu("Panels", menu)
    menu.addMenu(shown)
    panes.fill(shown, [structures, *panel.panes()])
    _command(menu, "Show Table", commands, SHOW_TABLE)
    menu.addSeparator()
    full = menu.addAction("Full Screen", panel.toggle_full_screen)
    full.setShortcut(QKeySequence.StandardKey.FullScreen)
    full.setCheckable(True)
    full.setChecked(panel.window().isFullScreen())


def _structure(menu: QMenu, panel: MacromoleculePanel, commands: Commands) -> None:
    """What the app's tools do to a protein. Each opens a dialog of the tool's own, so the
    workbench only says the command's name."""
    prepare = _command(menu, "Prepare…", commands, PREPARE)
    prepare.setEnabled(PREPARE in commands and bool(panel.session.displays))
    prepare.setToolTip("Hydrogens, missing side chains, flips, His states and protonation")
    inspect = _command(menu, "Inspect…", commands, INSPECT)
    inspect.setEnabled(INSPECT in commands and bool(panel.session.displays))
    inspect.setToolTip("Everything a preparation would find and decide, to tick and overrule "
                       "before it is applied")  # fmt: skip
    relax = _command(menu, "Minimize…", commands, MINIMISE)
    relax.setEnabled(MINIMISE in commands and bool(panel.session.displays))
    relax.setToolTip("Relax a prepared protein in OpenMM, added as a new protein")
    menu.addSeparator()
    several = len(panel.session.displays) >= 2
    superpose = _command(menu, "Superpose Proteins…", commands, SUPERPOSE)
    superpose.setEnabled(SUPERPOSE in commands and several)
    superpose.setToolTip("Move proteins onto a reference chain by their sequences, with their "
                         "docked poses and the ligands of their rows")  # fmt: skip
    regions = _command(menu, "Annotate", commands, REGIONS)
    regions.setEnabled(REGIONS in commands and bool(panel.session.displays))
    regions.setToolTip("Find protein kinase domains in the chains, color their landmarks "
                       "(P-loop, gatekeeper, hinge, DFG…) and list them under the proteins, "
                       "each to color and select")  # fmt: skip


def _ligand(menu: QMenu, panel: MacromoleculePanel, commands: Commands) -> None:
    """A ligand in its pocket, its interactions and torsions, and what goes to the table."""
    session = panel.session
    menus.fill_focus(menu.addMenu("Focus"), session)
    menu.addSeparator()
    interactions = ToggleMenu("Interactions", menu)
    menu.addMenu(interactions)
    _interactions(interactions, session)
    torsions = menu.addAction("Torsions", lambda: panel.show_torsions(not panel.torsions.on))
    torsions.setCheckable(True)
    torsions.setChecked(panel.torsions.on)
    torsions.setToolTip(
        "Grade each ligand's rotatable bonds against crystal statistics: green, amber or red. "
        "Click a collar for the bond's histogram"
    )
    menu.addSeparator()
    kept = _command(menu, "Pharmacophores", commands, PHARMACOPHORES)
    kept.setEnabled(PHARMACOPHORES in commands)
    kept.setToolTip("The pharmacophores kept with this document, drawn in their pockets; "
                    "click a visible ligand's annotation points to place features "
                    "by hand")  # fmt: skip
    menu.addSeparator()
    have = bool(session.displays)
    _command(menu, "Ligands to Table", commands, EXTRACT).setEnabled(EXTRACT in commands and have)
    _command(menu, "Interactions to Table", commands, PROFILE).setEnabled(
        PROFILE in commands and have
    )


def _simulation(menu: QMenu, panel: MacromoleculePanel, commands: Commands) -> None:
    """Docking, then molecular dynamics in the order it is done, then what was made."""
    dock = _command(menu, "Dock…", commands, DOCK)
    dock.setEnabled(DOCK in commands and bool(panel.session.displays))
    dock.setToolTip("Dock the table's ligands into a pocket with AutoDock Vina; the poses "
                    "are listed beside the pocket")  # fmt: skip
    rescore = _command(menu, "Rescore Poses…", commands, RESCORE)
    rescore.setEnabled(RESCORE in commands and bool(panel.session.displays))
    rescore.setToolTip("Score poses that already exist where they stand")
    menu.addSeparator()
    build = _command(menu, "Build System…", commands, BUILD_SYSTEM)
    build.setEnabled(BUILD_SYSTEM in commands and bool(panel.session.displays))
    build.setToolTip("Put a prepared protein in a box of water and ions of your choosing, to "
                     "look at and simulate")  # fmt: skip
    held = _command(menu, "Restraints", commands, RESTRAINTS)
    held.setEnabled(RESTRAINTS in commands)
    held.setToolTip("Atoms held in place, frozen or held at a distance in every MD run of "
                    "their protein, from the selection")  # fmt: skip
    simulate = _command(menu, "Simulate…", commands, SIMULATE)
    simulate.setEnabled(SIMULATE in commands and bool(panel.session.displays))
    simulate.setToolTip("Molecular dynamics of a prepared protein in a box of water, in OpenMM; "
                        "the run is listed in the Simulations pane")  # fmt: skip
    menu.addSeparator()
    systems = _command(menu, "Systems", commands, SYSTEMS)
    systems.setEnabled(SYSTEMS in commands)
    systems.setToolTip("The solvated systems built in this document, each one's box and solvent "
                       "to draw over its protein")  # fmt: skip
    runs = _command(menu, "Simulations", commands, SIMULATIONS)
    runs.setEnabled(SIMULATIONS in commands)
    runs.setToolTip("The MD runs made in this document: how each went, and Stop for one running")


def _sequence(menu: QMenu, panel: MacromoleculePanel, commands: Commands) -> None:
    shown = panel.sequence_shown()
    viewer = menu.addAction("Sequence Viewer", lambda: panel.show_sequence(not shown))
    viewer.setShortcut(QKeySequence("Ctrl+Shift+L"))
    viewer.setCheckable(True)
    viewer.setChecked(shown)
    viewer.setToolTip("A window with each chain's sequence, and a row each for the ligands, "
                      "additives, ions and waters")  # fmt: skip
    menu.addSeparator()
    align = _command(menu, "Align Sequences…", commands, ALIGN)
    align.setEnabled(ALIGN in commands and bool(panel.session.displays))
    align.setToolTip("Align chains of the proteins, two or many; the alignment is kept and "
                     "shown in the Sequence window")  # fmt: skip
    kept = list(panel.alignments) if panel.alignments is not None else []
    chosen = panel.sequence_alignment()
    alignment = menu.addMenu("Alignment")
    alignment.setEnabled(bool(kept))
    alignment.menuAction().setToolTip(
        "Show a kept alignment in place of the chains (Align Sequences…, or a superposition, "
        "keeps one)"
    )
    group = QActionGroup(alignment)
    for id, title in [(None, "None"), *((a.id, a.title) for a in kept)]:
        action = alignment.addAction(title, lambda i=id: panel.show_alignment(i))
        action.setCheckable(True)
        action.setChecked(id == chosen)
        group.addAction(action)
    conservation = menu.addAction("Show Conservation",
                                  lambda: panel.show_conservation(not on))  # fmt: skip
    on = panel.sequence_conservation()
    conservation.setCheckable(True)
    conservation.setChecked(on)
    conservation.setEnabled(chosen is not None)
    conservation.setToolTip("A row under the alignment, each column's bar as tall as the "
                            "column is conserved (Jensen–Shannon divergence)")  # fmt: skip
    menu.addSeparator()
    rows = ToggleMenu("Rows", menu)
    menu.addMenu(rows)
    hidden = panel.sequence_hidden_kinds()
    for kind, title in KIND_ROWS.items():
        rows.toggle(
            title,
            lambda k=kind: panel.hide_sequence_kind(k, k not in panel.sequence_hidden_kinds()),
            kind not in hidden,
        )


def save_selection(panel: MacromoleculePanel, path: str | None = None) -> str:
    """Write the selected atoms to a PDB or mmCIF file (by its suffix); returns the path."""
    if path is None:
        path, _ = QFileDialog.getSaveFileName(
            panel, "Save Selection", "selection.pdb", "PDB (*.pdb);;mmCIF (*.cif)"
        )
    if not path:
        return ""
    text = panel.selection_text(protein_io.format_of(path))
    _write(panel, path, text)
    return path


def save_structures(panel: MacromoleculePanel, path: str | None = None) -> str:
    """Write every shown structure to one PDB or mmCIF file (by its suffix): one structure
    whole (every model and alternate location); several as one model, chains whose ID another
    took first renamed. Returns the path."""
    shown = [d for d in panel.session.displays if d.visible]
    if not shown:
        return ""
    if path is None:
        name = shown[0].name if len(shown) == 1 else "structures"
        path, _ = QFileDialog.getSaveFileName(
            panel, "Export Structures", f"{name}.cif", "mmCIF (*.cif);;PDB (*.pdb)"
        )
    if not path:
        return ""
    text, renamed = protein_io.to_text_many(
        [(d.structure, None) for d in shown], protein_io.format_of(path)
    )
    _write(panel, path, text)
    if renamed:
        said = ", ".join(f"{shown[k].name} {old} → {new}" for (k, old), new in renamed.items())
        panel.status.setText(f"Saved with chains renamed: {said}")
    return path


def _write(panel: MacromoleculePanel, path: str, text: str) -> None:
    try:
        protein_io.write_text(path, text)
    except OSError as error:
        panel.status.setText(f"Could not save {Path(path).name}: {error.strerror or error}")
