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
"""The Browser's sites-of-metabolism overlay: the row shown scored atom by atom.

The toggle and the isoform box sit on the toolbar, the ranked atoms under the view, and the
scores shade and label the drawing. The model scores the molecule as it is browsed — nothing
has to be run first and nothing is written to the table — so the overlay shows what
Chemistry ▸ Calculate ▸ Sites of Metabolism never can: *every* atom, each isoform's own
ranking, and the applicability of each atom rather than the top one's alone.

One molecule costs about a millisecond for all nine isoforms at once, which is why the
isoform box is free to switch: the row is scored once and kept
(:data:`REMEMBERED` molecules), and the box only chooses which ranking is read back.

Atoms are named as the tool's columns name them — the element and the atom's index in the
molecule, ``C7``, counting from zero — so a site read here is the site that column holds.

The overlay marks the 2D drawing, so it is there in 2D only; switched on, it is there again on
coming back from 3D.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QComboBox, QSplitter, QToolBar, QWidget
from rdkit import Chem

from chemsuite.apps.table.metabolism import COMMON_ISOFORMS, ISOFORMS
from chemsuite.apps.table.metabolism.predict import atom_name
from chemsuite.ui.shell.metrics import splitter as make_splitter

from ..widgets.result_table import ResultTable

if TYPE_CHECKING:
    from chemsuite.apps.table.metabolism.sites import MetaboliteSite

#: Rows kept scored: stepping through a series and back finds them ready, and a molecule's
#: nine rankings are a few hundred bytes.
REMEMBERED = 64
#: Atoms marked on the drawing at most, best first. The list under it holds every atom; a
#: label on all two dozen of them would bury the molecule.
MARKED = 5
#: Marked with the best atom: those scoring at least this share of it. A molecule whose
#: second atom scores a fiftieth of the first has one site, and marking five says otherwise.
FLOOR = 0.1
#: Columns of the ranked list; named as the tool's columns are.
HEADERS = ("Atom", "Score", "Applicability")


class SitesBar:
    """The overlay's controls and its scores. *changed* is called when the toggle or the
    isoform box moves; *picked* is called with the atom chosen in the list, or -1."""

    def __init__(
        self,
        bar: QToolBar,
        add: Callable[..., QAction],
        changed: Callable[..., None],
        picked: Callable[[int], None],
    ) -> None:
        self.action = add(
            "sites",
            "Sites of Metabolism",
            "score every atom of the row shown for one P450 isoform, and mark the best of "
            "them on the structure",
            changed,
            checkable=True,
        )
        self.isoform = QComboBox()
        for name in ISOFORMS:
            self.isoform.addItem(f"CYP{name}", name)
        self.isoform.setCurrentIndex(self.isoform.findData(COMMON_ISOFORMS[0]))
        self.isoform.setToolTip("The isoform whose ranking is shown")
        self.isoform.currentIndexChanged.connect(changed)
        # a widget in a toolbar is shown and hidden through the action that holds it
        self._isoform_action = bar.addWidget(self.isoform)
        self.list = ResultTable(HEADERS)
        self.list.horizontalHeader().setStretchLastSection(True)
        self.list.setToolTip(
            "Every atom of the row shown, ranked for this isoform; pick one to emphasize it "
            "on the structure"
        )
        self.list.itemSelectionChanged.connect(lambda: picked(self.picked_atom()))
        self.list.hide()
        self._scored: dict[object, dict[str, list[MetaboliteSite]]] = {}
        self._filling = False
        self._offered = True  # the Browser draws in 2D

    # -- the panel's surface ----------------------------------------------------------------
    def beside(self, view: QWidget) -> QSplitter:
        """*view* above the ranked atoms, the boundary between them dragged to resize."""
        split = make_splitter(Qt.Orientation.Vertical)
        split.setChildrenCollapsible(False)
        split.addWidget(view)
        split.addWidget(self.list)
        split.setStretchFactor(0, 1)
        return split

    @property
    def on(self) -> bool:
        """Switched on, and in 2D."""
        return self._offered and self.action.isChecked()

    def offer(self, two_d: bool) -> None:
        """Show the toggle in 2D and hide it, with all it brings, in 3D."""
        self._offered = two_d
        self.action.setVisible(two_d)
        self.set_visible()

    def set_visible(self) -> None:
        """The list and the isoform box are there only while the overlay is on."""
        self.list.setVisible(self.on)
        self._isoform_action.setVisible(self.on)

    def picked_atom(self) -> int:
        """The atom picked in the list, or -1: its index in the molecule, not in the list."""
        if self._filling:
            return -1
        rows = {index.row() for index in self.list.selectionModel().selectedRows()}
        atoms = [self.list.row_data(row) for row in sorted(rows)]
        return int(atoms[0]) if len(atoms) == 1 and atoms[0] is not None else -1

    # -- scoring --------------------------------------------------------------------------
    def isoform_name(self) -> str:
        return self.isoform.currentData() or COMMON_ISOFORMS[0]

    def ranked(self, key: object, mol: Chem.Mol | None) -> list[MetaboliteSite]:
        """Every atom of *mol*, best first for the chosen isoform ([] when it cannot be
        scored). *key* says which row and column this is, for the kept scores."""
        if mol is None or not self.on:
            return []
        if key not in self._scored:
            self._scored[key] = self._score(mol)
            while len(self._scored) > REMEMBERED:
                del self._scored[next(iter(self._scored))]
        return self._scored[key].get(self.isoform_name(), [])

    @staticmethod
    def _score(mol: Chem.Mol) -> dict[str, list[MetaboliteSite]]:
        from chemsuite.apps.table.metabolism.sites import predict_sites

        try:
            return predict_sites(mol, ISOFORMS)
        except (ValueError, RuntimeError, ArithmeticError, KeyError, IndexError):
            return {}  # a structure the features cannot be read from: the overlay stays empty

    def forget(self, keep: Callable[[object], bool] | None = None) -> None:
        """Drop the kept scores (those of rows *keep* rejects, when it is given): the
        structures changed under them."""
        if keep is None:
            self._scored.clear()
        else:
            self._scored = {k: v for k, v in self._scored.items() if keep(k)}

    # -- what the drawing and the list show --------------------------------------------------
    def marks(
        self, ranked: Sequence[MetaboliteSite], mol: Chem.Mol | None, picked: int = -1
    ) -> tuple[list[tuple[int, float]], dict[int, str]]:
        """The atoms to shade (``(atom, score)``, best first) and the names written beside
        them: at most :data:`MARKED`, and only those near the best (:data:`FLOOR`), with the
        atom *picked* in the list added after them wherever it comes in the ranking.

        The name is what the drawing cannot otherwise say — which atom of the list this is.
        The score is said by the shading, and exactly by the list.
        """
        top = ranked[0].score if ranked else 0.0
        best = [site for site in ranked[:MARKED] if site.score > 0 and site.score >= top * FLOOR]
        if picked not in {site.atom for site in best}:
            best += [site for site in ranked if site.atom == picked]
        scores = [(site.atom, site.score) for site in best]
        return scores, {site.atom: atom_name(mol, site.atom) for site in best}

    def fill(self, ranked: Sequence[MetaboliteSite], mol: Chem.Mol | None) -> None:
        """Show *ranked* in the list, keeping the atom picked where it is still there."""
        if not self.on:
            return
        picked = self.picked_atom()
        self._filling = True
        rows = (
            [
                [atom_name(mol, site.atom), round(site.score, 3), round(site.domain, 2)]
                for site in ranked
            ]
            if mol is not None
            else []
        )
        self.list.fill(rows, [site.atom for site in ranked])
        self._filling = False
        if picked >= 0 and picked in {site.atom for site in ranked}:
            self.select(picked)

    def select(self, atom: int) -> None:
        """Pick *atom*'s row in the list, without calling back."""
        self._filling = True
        for row in range(self.list.rowCount()):
            if self.list.row_data(row) == atom:
                self.list.selectRow(row)
                break
        self._filling = False
