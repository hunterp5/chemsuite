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
"""The viewer's Select menu: the usual picks (ligands, binding site, waters…), chains, Around,
saved selections, Save Selection and Residue Group.

Each pick selects by an expression (:mod:`chemsuite.macromolecule.structure.select`); a mistake
(a name Save Selection cannot take) goes to the status line the menu is given.
"""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtGui import QAction
from PySide6.QtWidgets import QInputDialog, QMenu, QWidget

from chemsuite.macromolecule.structure.select import SelectionError, chain_title, chain_word
from chemsuite.macromolecule.workspace.session import WorkbenchSession

from . import residue_groups

#: the Select menu's quick picks: title, expression
PICKS = (
    ("Ligands", "ligand"),
    ("Binding Site", "byres (polymer within 5 of ligand)"),
    ("Ligands and Binding Site", "ligand or byres (polymer within 5 of ligand)"),
    (None, None),
    ("Protein", "protein"),
    ("Backbone", "backbone"),
    ("Side Chains", "sidechain"),
    ("Waters", "water"),
    ("Ions", "ion"),
    ("Hetero Atoms", "hetero"),
    ("Hydrogens", "hydrogen"),
)
SITE = "byres (polymer within 5 of ligand)"
#: Select ▸ Around: distances (Å), and how the surroundings are taken
AROUND = (3, 5, 8, 10)
AROUND_KINDS = (
    ("Residues", "byres (within {} of $selection)"),
    ("Atoms", "within {} of $selection"),
)


def fill(
    menu: QMenu, session: WorkbenchSession, parent: QWidget, say: Callable[[str], None]
) -> None:
    """Add the quick picks, chains, Around, saved selections and Save Selection to *menu*;
    *say* shows a mistake."""

    def pick(expression: str) -> None:
        try:
            session.select_text(expression)
        except SelectionError as error:
            say(f"⚠ {error}")

    for title, expression in PICKS:
        if title is None:
            menu.addSeparator()
            continue
        action = QAction(title, menu)
        action.triggered.connect(lambda _=False, e=expression: pick(e))
        menu.addAction(action)
    chains = menu.addMenu("Chain")
    names = sorted({(str(n), str(g)) for d in session.displays if d.visible
                    for n, g in zip(d.structure.chain_name, d.structure.chain_segment,
                                    strict=True)})  # fmt: skip
    for name, segment in names:
        chains.addAction(chain_title(name, segment),
                         lambda n=name, g=segment: pick(chain_word(n, g)))  # fmt: skip
    chains.setEnabled(bool(names))
    around = menu.addMenu("Around")
    for kind, template in AROUND_KINDS:
        if around.actions():
            around.addSeparator()
        for distance in AROUND:
            expression = template.format(distance)
            around.addAction(f"{kind} Within {distance} Å", lambda e=expression: pick(e))
    around.menuAction().setToolTip("Add what lies near the selection to it")
    around.setEnabled(session.selected_count() > 0)
    menu.addSeparator()
    saved = menu.addMenu("Saved Selections")
    for name in sorted(session.named):
        saved.addAction(name, lambda n=name: pick(f"${n}"))
    saved.setEnabled(bool(session.named))
    save = menu.addAction("Save Selection…", lambda: save_selection(session, parent, say))
    save.setEnabled(session.selected_count() > 0)
    residue_groups.fill(menu.addMenu("Residue Group"), session, parent)


def save_selection(session: WorkbenchSession, parent: QWidget, say: Callable[[str], None]) -> None:
    name, ok = QInputDialog.getText(parent, "Save Selection", "Name:")
    if not ok or not name.strip():
        return
    try:
        session.save_selection(name.strip())
    except SelectionError as error:
        say(f"⚠ {error}")
