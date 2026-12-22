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
"""The camera for a focused pocket: framed when focused, then a slab of depth around it and
fog through its back half as the camera turns, so the front of the pocket is sharp, its back
fades, and whatever lies in front of it or behind it is cut away."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from PySide6.QtCore import QObject

from chemsuite.app.render3d.rhi_view import NO_SLAB
from chemsuite.macromolecule.workspace.focus import in_view

if TYPE_CHECKING:
    from .panel import MacromoleculePanel

#: Å beyond the focused pocket kept in the slab
SLAB_PAD = 2.0
#: Å in front of what is focused that faded structure may still come
LIGAND_PAD = 1.5


class PocketCamera(QObject):
    def __init__(self, panel: MacromoleculePanel) -> None:
        super().__init__(panel)
        self.panel = panel
        panel.signals.focusChanged.connect(self.focus_changed)

    def watch(self, view) -> None:
        view.cameraMoved.connect(self.apply)

    def focus_changed(self) -> None:
        """Frame a newly focused pocket; without a focus, draw everything again."""
        view = self.panel.view
        if view is None:
            return
        found = in_view(self.panel.session)
        if found is None:
            self._release(view)
            return
        positions, _target = found
        view.frame(positions, np.full(len(positions), 1.5))
        self.apply()

    def apply(self) -> None:
        """Keep the slab and fog around the focused pocket where the camera now is."""
        view = self.panel.view
        found = in_view(self.panel.session)
        if view is None:
            return
        if found is None:
            if view.slab != NO_SLAB:  # the focused protein was removed or hidden
                self._release(view)
            return
        positions, target = found
        centre = positions.mean(axis=0)
        radius = float(np.linalg.norm(positions - centre, axis=1).max()) + SLAB_PAD
        _xy, depth = view.camera.project(centre[None], view.width(), view.height())
        middle = float(depth[0])
        near = max(middle - radius, 0.0)
        view.set_slab(near, middle + radius)
        view.set_fog((middle, middle + radius))
        view.set_ghost_near(self._front(view, target, near))

    @staticmethod
    def _release(view) -> None:
        """Draw everything again."""
        view.set_slab(*NO_SLAB)
        view.set_fog(None)
        view.set_ghost_near(0.0)

    def _front(self, view, target: np.ndarray, near: float) -> float:
        """The view depth just in front of what is focused: faded structure nearer the eye
        than this is cut, so a ribbon passing in front cannot hide it. The pocket's own
        residues are not faded, so they stay."""
        if not len(target):
            return 0.0
        _xy, depth = view.camera.project(target, view.width(), view.height())
        return max(float(depth.min()) - LIGAND_PAD, near)
