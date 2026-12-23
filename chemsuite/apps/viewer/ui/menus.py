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
"""The protein viewer's menus: Show, Hide, Color and Label (on the selection), Hydrogens (for
every protein), Focus and Measure, and the right-click menu on an atom.

Every menu acts on the session's selection; the right-click menu's Select first offers what was
clicked (its residue, chain or surroundings), so the rest of it then applies there, and its
Focus looks at what was clicked or at the selection. It calls what was clicked by its kind
(:func:`.tree.residue_word`: a ligand is never a residue). Its Delete entries act on what was
clicked at once (:func:`_delete_entries`); Edit is the Edit menu's editing of the selection
(:func:`fill_edit`). An atom's element and charge, functional groups
and bond orders are the Editor pane's, not a menu's (:mod:`.editor`).
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

import numpy as np
from PySide6.QtGui import QActionGroup, QColor, QKeySequence
from PySide6.QtWidgets import QColorDialog, QMenu, QWidget

from chemsuite.apps.viewer.ligands import interactions as contacts
from chemsuite.apps.viewer.look import colors, scene
from chemsuite.apps.viewer.structure.io import MMCIF, PDB
from chemsuite.apps.viewer.structure.model import LIGAND, Structure
from chemsuite.apps.viewer.structure.select import SelectionError, chain_word
from chemsuite.apps.viewer.workspace import focus as focusing
from chemsuite.apps.viewer.workspace import residue_groups as kept
from chemsuite.apps.viewer.workspace.session import (
    ADD,
    ATOM_LABEL,
    RESIDUE_LABEL,
    SET,
    WorkbenchSession,
)
from chemsuite.chem.molview.geometry import HYDROGENS

from . import residue_groups
from .toggle_menu import ToggleMenu
from .tree import residue_expression, residue_word

if TYPE_CHECKING:
    from chemsuite.apps.viewer.look.display import Display

    from .panel import MacromoleculePanel

    Clicked = tuple[Display, int]  # an atom: its display, and its index there

SMILES = "smiles"  # Copy Selection As ▸, beside the PDB and MMCIF of a structure file
MEASURES = (("Distance", 2), ("Angle", 3), ("Dihedral", 4))
SHOW_STYLES = (
    ("Wire", scene.WIRE),
    ("Sticks", scene.STICK),
    ("Ball and Stick", scene.BALL_AND_STICK),
    ("Spacefill", scene.SPACEFILL),
)


def fill_show(menu: QMenu, session: WorkbenchSession) -> None:
    menu.clear()
    for title, style in SHOW_STYLES:
        menu.addAction(title, lambda s=style: session.show_as(s))
    menu.addSeparator()
    menu.addAction("Cartoon", lambda: session.show_cartoon(True))
    menu.addAction("Surface", lambda: session.show_surface(True))
    _need_selection(menu, session)


def fill_hide(menu: QMenu, session: WorkbenchSession) -> None:
    menu.clear()
    menu.addAction("Atoms", lambda: session.show_as(scene.HIDDEN))
    menu.addAction("Cartoon", lambda: session.show_cartoon(False))
    menu.addAction("Surface", lambda: session.show_surface(False))
    _need_selection(menu, session)


def fill_color(
    menu: QMenu,
    session: WorkbenchSession,
    parent: QWidget,
    conservation: Callable[[], None] | None = None,
) -> None:
    """The Color menu; *conservation* (when given) colors by the alignment the Sequence window
    shows."""
    menu.clear()
    menu.setToolTipsVisible(True)
    selected = session.selected_count() > 0
    for key, title in colors.SCHEMES.items():
        menu.addAction(f"By {title}", lambda k=key: session.color_by(k, everything=not selected))
    by = menu.addAction("By Conservation", conservation or (lambda: None))
    by.setEnabled(conservation is not None)
    by.setToolTip("Color the aligned residues by how conserved their column is, in nine "
                  "grades from teal (variable) to maroon (conserved), for the alignment the "
                  "Sequence window shows")  # fmt: skip
    menu.addSeparator()
    pick = menu.addAction("Color…", lambda: _pick_color(session, parent))
    pick.setEnabled(selected)


def fill_label(menu: QMenu, session: WorkbenchSession) -> None:
    menu.clear()
    selected = session.selected_count() > 0
    menu.addAction("Residues", lambda: session.label(RESIDUE_LABEL)).setEnabled(selected)
    menu.addAction("Atoms", lambda: session.label(ATOM_LABEL)).setEnabled(selected)
    menu.addSeparator()
    menu.addAction("Clear Labels", session.clear_labels).setEnabled(bool(session.labels))


def fill_hydrogens(menu: QMenu, session: WorkbenchSession) -> None:
    menu.clear()
    group = QActionGroup(menu)
    for key, title in HYDROGENS.items():
        action = menu.addAction(title, lambda k=key: session.show_hydrogens(k))
        action.setCheckable(True)
        action.setChecked(session.hydrogens == key)
        group.addAction(action)


def fill_focus(menu: QMenu, session: WorkbenchSession) -> None:
    """One entry per ligand of the visible proteins: focus it in its pocket."""
    several = len([d for d in session.displays if d.visible]) > 1
    for protein, residue in session.ligands():
        shown = session.display(protein)
        label = shown.structure.residue_label(residue)
        title = f"{shown.name}  {label}" if several else label
        action = menu.addAction(title, lambda p=protein, r=residue: session.focus(p, r))
        action.setCheckable(True)
        action.setChecked(session.focused_residue() == (protein, residue))
    if not menu.actions():
        menu.addAction("No Ligands").setEnabled(False)


def fill_measure(menu: QMenu, session: WorkbenchSession) -> None:
    group = QActionGroup(menu)
    for title, atoms in MEASURES:
        action = menu.addAction(title, lambda n=atoms: session.measure(n))
        action.setCheckable(True)
        action.setChecked(session.measuring == atoms)
        group.addAction(action)
    menu.addSeparator()
    stop = menu.addAction("Stop Measuring", lambda: session.measure(0))
    stop.setEnabled(bool(session.measuring))
    clear = menu.addAction("Clear Measurements", session.clear_measurements)
    clear.setEnabled(bool(session.measurements))


def _label_here(menu: QMenu, session: WorkbenchSession, protein: str, structure, atom: int) -> None:
    mask = np.zeros(structure.n_atoms, bool)
    mask[atom] = True
    word = residue_word(structure, int(structure.residue_of[atom]))
    for title, kind in ((word, RESIDUE_LABEL), ("Atom", ATOM_LABEL)):
        menu.addAction(title, lambda k=kind: session.label(k, {protein: mask}))


def fill_interactions(menu: ToggleMenu, session: WorkbenchSession) -> None:
    """Interactions ▸ (Ligand and right-click menus): whether they are drawn, and which types."""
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
    own = menu.toggle(
        "Show Protein Interactions",
        lambda: session.show_protein_interactions(not session.protein_interactions_shown),
        session.protein_interactions_shown,
        lambda: session.protein_interactions_shown,
    )
    own.setToolTip(
        "Show the interactions within the protein: those of the selected residues, or of every "
        "residue when none is selected. While something is focused, only its surroundings'"
    )
    backbone = menu.toggle(
        "Backbone Hydrogen Bonds",
        lambda: session.show_backbone_hbonds(not session.backbone_hbonds_shown),
        session.backbone_hbonds_shown,
        lambda: session.backbone_hbonds_shown,
    )
    backbone.setToolTip(
        "Include the hydrogen bonds between backbones, which hold helices and sheets, among "
        "the protein interactions"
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


def _pick_color(session: WorkbenchSession, parent: QWidget) -> None:
    color = QColorDialog.getColor(QColor(46, 200, 74), parent, "Color")
    if color.isValid():
        session.color((color.redF(), color.greenF(), color.blueF()))


def _need_selection(menu: QMenu, session: WorkbenchSession) -> None:
    enabled = session.selected_count() > 0
    for action in menu.actions():
        action.setEnabled(enabled)


def context_menu(
    session: WorkbenchSession,
    atom: int,
    parent: QWidget,
    *,
    frame: Callable[[], None],
    center: Callable[[], None],
    copy_as=None,
    panel: MacromoleculePanel | None = None,
) -> QMenu:
    """The right-click menu for scene atom ``atom`` (-1: empty space): what to select and look
    at, how the selection looks, what the clicked atom offers, then copying and editing."""
    menu = QMenu(parent)
    found = session.scene.locate(atom)
    if found is not None and found[0] is session.pose:
        found = None  # a pose's atoms: the menu for empty space
    if found is not None:
        title = menu.addAction(found[0].structure.atom_label(found[1]))
        title.setEnabled(False)
        menu.addSeparator()
    selected = session.selected_count() > 0
    _select_here(menu.addMenu("Select"), session, found)
    _focus_here(menu.addMenu("Focus"), session, found)
    centered = menu.addAction("Center", center)
    centered.setToolTip("Bring the selection to the middle of the view without zooming")
    centered.setEnabled(selected)
    framed = menu.addAction("Frame Selection", frame)
    framed.setToolTip("Fit the selection to the view (F)")
    framed.setEnabled(selected)
    menu.setToolTipsVisible(True)
    menu.addSeparator()
    fill_show(menu.addMenu("Render Style"), session)
    fill_hide(menu.addMenu("Hide"), session)
    aligned = panel is not None and panel.sequence_alignment()
    conservation = panel.color_by_conservation if aligned else None
    fill_color(menu.addMenu("Color"), session, parent, conservation)
    interactions = ToggleMenu("Interactions", menu)
    menu.addMenu(interactions)
    fill_interactions(interactions, session)
    if not _only_ligands(session):
        residue_groups.fill(menu.addMenu("Residue Group"), session, parent)
    menu.addSeparator()
    if found is not None:
        _atom_here(menu, session, found)
        menu.addSeparator()
    if copy_as is not None:
        fill_copy(menu.addMenu("Copy Selection As"), session, copy_as)
    if panel is not None and found is not None:
        fill_edit(menu.addMenu("Edit Selection"), panel, shortcuts=False)
        _delete_entries(menu, panel, found)
    return menu


def fill_copy(menu: QMenu, session: WorkbenchSession, copy_as: Callable[[str], object]) -> None:
    """Copy Selection As ▸ (Edit and right-click menus); SMILES is for ligands alone."""
    menu.setToolTipsVisible(True)
    menu.addAction("PDB", lambda: copy_as(PDB))
    menu.addAction("mmCIF", lambda: copy_as(MMCIF))
    smiles = menu.addAction("SMILES", lambda: copy_as(SMILES))
    smiles.setToolTip("Copy the selected ligands as SMILES, one a line")
    smiles.setEnabled(_only_ligands(session))
    menu.setEnabled(session.selected_count() > 0)


def _only_ligands(session: WorkbenchSession) -> bool:
    """Whether something is selected, and all of it is ligands."""
    chosen = kept.selected(session)
    return bool(chosen) and all(
        (session.display(protein).structure.res_kind[residues] == LIGAND).all()
        for protein, residues in chosen.items()
    )


def _delete_entries(menu: QMenu, panel: MacromoleculePanel, found: Clicked) -> None:
    """Delete what was clicked: a ligand, water, ion or additive whole; a residue or one atom of
    it, unless the selection is a ligand, which they would not act on."""
    shown, index = found
    word = residue_word(shown.structure, int(shown.structure.residue_of[index]))
    if word == "Residue":
        if _only_ligands(panel.session):
            return
        menu.addAction("Delete Atom", lambda: _delete_here(panel, shown.id, index, False))
    menu.addAction(f"Delete {word}", lambda: _delete_here(panel, shown.id, index, True))


def _expressions(structure: Structure, index: int) -> tuple[str, str]:
    """What selects an atom's residue, and its chain."""
    residue = int(structure.residue_of[index])
    c = int(structure.chain_of[residue])
    chain = chain_word(str(structure.chain_name[c]), str(structure.chain_segment[c]))
    return residue_expression(structure, residue), chain


def _select_here(menu: QMenu, session: WorkbenchSession, found: Clicked | None) -> None:
    """Select ▸: what was clicked (alone, or added to the selection), or everything."""
    if found is None:
        menu.addAction("All", lambda: session.select_text("all"))
    else:
        shown, index = found
        residue, chain = _expressions(shown.structure, index)
        word = residue_word(shown.structure, int(shown.structure.residue_of[index]))

        def pick(expression: str, mode: str = SET) -> None:
            try:
                session.select_text(expression, mode, protein=shown.id)
            except SelectionError:
                return

        menu.addAction(word, lambda: pick(residue))
        menu.addAction("Chain", lambda: pick(chain))
        menu.addAction("Residues Within 5 Å", lambda: pick(f"byres within 5 of ({residue})"))
        menu.addSeparator()
        menu.addAction(f"Add {word}", lambda: pick(residue, ADD))
        menu.addAction("Add Chain", lambda: pick(chain, ADD))
    menu.addSeparator()
    clear = menu.addAction("Clear Selection", session.clear_selection)
    clear.setEnabled(session.selected_count() > 0)


def _focus_here(menu: QMenu, session: WorkbenchSession, found: Clicked | None) -> None:
    """Focus ▸: the ligand or residue clicked, its chain, or the selection."""
    if found is not None:
        shown, index = found
        s = shown.structure
        residue, chain = s.residue_of == s.residue_of[index], s.atom_chain == s.atom_chain[index]
        menu.addAction(residue_word(s, int(s.residue_of[index])),
                       lambda: focusing.on_atoms(session, {shown.id: residue}))  # fmt: skip
        menu.addAction("Chain", lambda: focusing.on_atoms(session, {shown.id: chain}))
    chosen = menu.addAction("Selection", lambda: focusing.on_atoms(
        session, {d.id: d.selected for d in session.displays if d.visible}))  # fmt: skip
    chosen.setEnabled(session.selected_count() > 0)
    menu.addSeparator()
    clear = menu.addAction("Clear Focus", session.clear_focus)
    clear.setEnabled(session.has_focus)


def _atom_here(menu: QMenu, session: WorkbenchSession, found: Clicked) -> None:
    """What the clicked atom offers: labels and its alternate locations."""
    shown, index = found
    structure = shown.structure
    residue = int(structure.residue_of[index])
    _label_here(menu.addMenu("Label"), session, shown.id, structure, index)
    alternates = sorted(set(structure.altloc[structure.altloc_span(residue)].tolist()) - {""})
    if alternates:
        alt = menu.addMenu("Alternate Location")
        place = int(structure.altloc_group[residue])
        current = shown.altlocs.get(place, structure.default_altlocs.get(residue, ""))
        for letter in alternates:
            action = alt.addAction(
                letter, lambda x=letter: session.choose_altloc(shown.id, residue, x)
            )
            action.setCheckable(True)
            action.setChecked(letter == current)


def fill_edit(menu: QMenu, panel: MacromoleculePanel, *, shortcuts: bool = True) -> None:
    """Delete the selection, rename or renumber its residues or chain: each one undoable step
    of the document. Elements, charges, groups and bond orders are the Editor pane's
    (:mod:`.editor`)."""
    session = panel.session
    selected = session.selected_count() > 0
    delete = menu.addAction("Delete", panel.delete_selection)
    if shortcuts:
        delete.setShortcuts([QKeySequence(QKeySequence.StandardKey.Delete),
                             QKeySequence("Backspace")])  # fmt: skip
    delete.setToolTip("Delete the selected atoms (each with its alternate locations)")
    delete.setEnabled(selected)
    menu.addSeparator()
    residues = session.selected_residues()
    word = "Residue"
    if residues is not None:
        shown, rows = residues
        word = residue_word(shown.structure, int(rows[0])) if len(rows) == 1 else "Residues"
    rename = menu.addAction(f"Rename {word}…", panel.rename_residue)
    rename.setEnabled(residues is not None)
    chain = menu.addAction("Rename Chain…", panel.rename_chain)
    chain.setEnabled(session.selected_chain() is not None)
    renumber = menu.addAction("Renumber Residues…", panel.renumber)
    renumber.setEnabled(session.selected_chain() is not None)


def _delete_here(panel: MacromoleculePanel, protein: str, index: int, residue: bool) -> None:
    """Select the clicked atom (or its residue), then delete it."""
    shown = panel.session.display(protein)
    if shown is None:
        return
    s = shown.structure
    if residue:
        mask = s.residue_of == s.residue_of[index]
    else:
        mask = np.zeros(s.n_atoms, bool)
        mask[index] = True
    panel.session.select({protein: mask & shown.active}, SET)
    panel.delete_selection()
