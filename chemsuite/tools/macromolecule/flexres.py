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
"""Which side chains Vina may turn: the field in the Dock dialog, and how it is filled.

The residues live in one text field, as the labels the rest of the workbench uses
(``A/MET 790``), so what will be docked is always what the chemist can read and edit. The two
buttons beside it fill that field rather than hiding a second source of truth: **Selection**
takes what is picked in the viewer (the 3D view, the sequence strip and the tree all feed the
same atom mask), and **Near Box** takes the side chains reaching into the search box, nearest
first, as Gnina's ``--flexdist`` does.

Only an amino acid's side chain can turn, and not glycine's, alanine's or proline's
(:data:`~chemsuite.macromolecule.dock.pdbqt.RIGID_SIDE_CHAINS`); those are left out while
filling, and refused with a reason by :func:`.pdbqt.receptor` if typed in anyway.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from PySide6.QtWidgets import QDoubleSpinBox, QLineEdit, QToolButton, QWidget

from chemsuite.app.widgets.dialogs.kit import inline
from chemsuite.macromolecule.dock.box import Box
from chemsuite.macromolecule.dock.pdbqt import RIGID_SIDE_CHAINS
from chemsuite.macromolecule.structure.model import AMINO, Structure
from chemsuite.macromolecule.structure.select import select

#: how many side chains Vina is given at most: each one multiplies the search
MAX_FLEXIBLE = 8
#: how far beyond the search box a side chain may reach and still count, in Angstrom
NEAR = 3.0


def can_turn(s: Structure, residue: int) -> bool:
    """Has *residue* a side chain Vina could turn?"""
    if int(s.res_kind[residue]) != AMINO:
        return False
    return str(s.res_name[residue]).strip().upper() not in RIGID_SIDE_CHAINS


def labels_of(s: Structure, residues: Sequence[int]) -> list[str]:
    """*residues* as the labels the workbench shows, in their own order, without repeats."""
    return list(dict.fromkeys(s.residue_label(int(r)) for r in residues))


def parse(text: str) -> list[str]:
    """The labels typed into the field, in the order they were typed, without repeats."""
    return list(dict.fromkeys(part.strip() for part in text.split(",") if part.strip()))


def resolve(s: Structure, labels: Sequence[str]) -> tuple[list[int], list[str]]:
    """*labels* as residue indices in *s*, and the labels *s* has no residue for."""
    where = {s.residue_label(r): r for r in range(s.n_residues)}
    found = [where[label] for label in labels if label in where]
    return found, [label for label in labels if label not in where]


def from_mask(s: Structure, mask: np.ndarray) -> list[int]:
    """The side chains that could turn among the residues *mask* touches."""
    chosen = np.unique(s.residue_of[np.asarray(mask, bool)])
    return [int(r) for r in chosen if can_turn(s, int(r))]


def near_box(s: Structure, box: Box, within: float = NEAR, model: int = 0) -> list[int]:
    """The side chains reaching into *box* (grown by *within* Å), nearest its centre first.

    A residue counts when any of its side-chain atoms is inside, which is what makes a
    gatekeeper flexible without having to name it.
    """
    side = select(s, "sidechain", model=model)
    if not side.any():
        return []
    xyz = s.xyz(model)
    centre, half = np.asarray(box.centre, float), np.asarray(box.size, float) / 2.0 + within
    inside = side & np.all(np.abs(xyz - centre) <= half, axis=1)
    if not inside.any():
        return []
    residues = np.unique(s.residue_of[inside])
    far = []
    for residue in residues:
        if not can_turn(s, int(residue)):
            continue
        atoms = inside & (s.residue_of == residue)
        away = float(np.min(np.linalg.norm(xyz[atoms] - centre, axis=1)))
        far.append((away, int(residue)))
    return [residue for _away, residue in sorted(far)]


class FlexResChoice(QWidget):
    """The flexible side chains as one editable field, with the two ways of filling it."""

    def __init__(self) -> None:
        super().__init__()
        self.labels = QLineEdit()
        self.labels.setPlaceholderText("rigid")
        self.within = QDoubleSpinBox()
        self.within.setRange(0.0, 10.0)
        self.within.setSingleStep(0.5)
        self.within.setValue(NEAR)
        self.within.setSuffix(" Å")
        self.from_selection = QToolButton()
        self.from_selection.setText("Selection")
        self.near = QToolButton()
        self.near.setText("Near Box")
        self._field = inline(
            self.labels, self.from_selection, self.near, self.within, stretch=0, width=None
        )

    def field(self) -> QWidget:
        """The whole thing as one field for :meth:`Section.row`."""
        return self._field

    def value(self) -> list[str]:
        return parse(self.labels.text())

    def set_value(self, labels: Sequence[str]) -> None:
        self.labels.setText(", ".join(labels))

    def fill(self, s: Structure, residues: Sequence[int]) -> None:
        """Put *residues* in the field, at most :data:`MAX_FLEXIBLE` of them."""
        self.set_value(labels_of(s, list(residues)[:MAX_FLEXIBLE]))

    def problem(self, s: Structure | None) -> str:
        """What stops this run, or "" — too many side chains, or a residue that is not there."""
        labels = self.value()
        if len(labels) > MAX_FLEXIBLE:
            return f"At most {MAX_FLEXIBLE} side chains can be flexible ({len(labels)} named)"
        if s is None or not labels:
            return ""
        _found, missing = resolve(s, labels)
        if missing:
            return f"This protein has no residue {missing[0]}"
        return ""

    def residues(self, s: Structure | None) -> list[int]:
        """The flexible side chains as residue indices in *s*."""
        if s is None:
            return []
        found, _missing = resolve(s, self.value())
        return found
