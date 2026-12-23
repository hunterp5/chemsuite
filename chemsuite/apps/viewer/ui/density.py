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
"""The document's density maps, each drawn as a layer of its own in the viewer.

The maps are the document's (:class:`~chemsuite.apps.viewer.workspace.maps.Maps`); here each is
read (once, then kept while the window is open), contoured around what its record says and
drawn as the layer ``density <key>``, outside ``Scene`` and ``Display``
(:mod:`chemsuite.apps.viewer.look.density` says why). Reading and contouring run as a quick
background job, the newest per map winning: a job handed an older version of the map's record,
or of what it is drawn around, is dropped when it arrives.

A map is not drawn while its protein is hidden or gone, while its file is missing, or while a
simulation plays over its protein: the frames are fitted, not in the crystal's frame, so the
density would be drawn against the wrong atoms. Why a map is not drawn is said once at the
workbench's foot.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import shiboken6
from PySide6.QtCore import QObject

from chemsuite.apps.viewer.density import read
from chemsuite.apps.viewer.density.grid import Map
from chemsuite.apps.viewer.look import contour
from chemsuite.apps.viewer.look import density as looks
from chemsuite.apps.viewer.look import mesh as meshes
from chemsuite.apps.viewer.structure.model import LIGAND
from chemsuite.apps.viewer.workspace.maps import ATOMS, FOLLOW, MapRecord, Maps

if TYPE_CHECKING:
    from .builds import Run
    from .panel import MacromoleculePanel

LAYER = "density {}"
PLAYING = "Density maps are hidden while a simulation plays over their protein."


def layer(key: str) -> str:
    return LAYER.format(key)


class DensityLayers(QObject):
    def __init__(self, panel: MacromoleculePanel, maps: Maps, run: Run | None) -> None:
        super().__init__(panel)
        self.panel = panel
        self.maps = maps
        self._run = run
        self._loaded: dict[tuple[str, bool], Map] = {}  # by (path, xray)
        self._jobs: dict[str, Any] = {}
        self._wanted: dict[str, tuple] = {}  # each map's newest request, to drop older results
        self._drawn: set[str] = set()
        self._said: dict[str, str] = {}  # what was last said about each map
        self._stop = maps.changed.connect(self._changed)
        signals = panel.signals
        signals.sceneChanged.connect(self.redraw)
        signals.proteinsChanged.connect(self.redraw)
        signals.selectionChanged.connect(self._selection_changed)
        self.redraw()

    def close(self) -> None:
        self._stop()
        self._stop = lambda: None
        for job in self._jobs.values():
            job.cancel()
        self._jobs.clear()

    # -- what to draw ---------------------------------------------------------------------
    def redraw(self) -> None:
        for record in self.maps:
            self._draw(record)
        for key in [k for k in self._drawn if self.maps.get(k) is None]:
            self._clear(key)
        kept = {(record.path, record.xray) for record in self.maps}
        for gone in [k for k in self._loaded if k not in kept]:
            del self._loaded[gone]  # a removed map's values are let go

    def _changed(self, key: str) -> None:
        record = self.maps.get(key) if key else None
        if record is None:
            self.redraw()  # forgotten, or every map cleared
        else:
            self._draw(record)

    def _selection_changed(self) -> None:
        for record in self.maps:
            if record.around == FOLLOW:
                self._draw(record)

    def points(self, record: MapRecord) -> np.ndarray:
        """Where *record*'s map is drawn around, in Å: the selection (else the focused ligand,
        else its protein's ligands, else its protein), the atoms chosen, or its protein."""
        session = self.panel.session
        shown = session.display(record.protein)
        if shown is None:
            return np.zeros((0, 3))
        if record.around == ATOMS:
            found = []
            for protein in {p for p, _uid in record.atoms}:
                display = session.display(protein)
                if display is not None and display.visible:
                    uids = [uid for p, uid in record.atoms if p == protein]
                    found.append(display.xyz[np.isin(display.structure.uid, uids)])
            return np.concatenate(found) if found else np.zeros((0, 3))
        if record.around == FOLLOW:
            selected = [d.xyz[d.selected] for d in session.displays
                        if d.visible and d.selected.any()]  # fmt: skip
            if selected:
                return np.concatenate(selected)
            focused = session.focused_residue()
            if focused is not None and focused[0] == record.protein:
                return shown.xyz[shown.structure.atoms_of(focused[1])]
            s = shown.structure
            ligand = s.res_kind[s.residue_of] == LIGAND
            if ligand.any():
                return shown.xyz[ligand]
        return np.asarray(shown.xyz)

    def why_not(self, record: MapRecord) -> str | None:
        """Why *record*'s map is not drawn now, or None when it is."""
        shown = self.panel.session.display(record.protein)
        if shown is None or not shown.visible or not record.visible:
            return ""  # nothing to say: the user hid it
        if shown.playing:
            return PLAYING
        if record.missing:
            return f"The map {record.name or record.key} is not on this computer: {record.path}"
        return None

    # -- drawing --------------------------------------------------------------------------
    def _draw(self, record: MapRecord) -> None:
        if self.panel.view is None:
            return
        why = self.why_not(record)
        if why is not None:
            self._wanted.pop(record.key, None)
            self._clear(record.key)
            if why:
                self._say(record.key, why)
            return
        points = self.points(record)
        if not len(points):
            self._wanted.pop(record.key, None)
            self._clear(record.key)
            return
        request = (record, points.tobytes())
        if self._wanted.get(record.key) == request:
            return
        self._wanted[record.key] = request
        cached = self._loaded.get((record.path, record.xray))
        work = _work(record, points, cached)
        alive = shiboken6.isValid

        def done(result: Any) -> None:
            if alive(self):
                self._done(record.key, request, result)

        if self._run is None:
            done(work(None))
            return
        old = self._jobs.pop(record.key, None)
        if old is not None:
            old.cancel()
        job = self._run(f"Drawing {record.name or 'a density map'}", work, done)
        if job is not None:
            self._jobs[record.key] = job
            job.done.connect(lambda: alive(self) and self._forget(record.key, job))

    def _forget(self, key: str, job: Any) -> None:
        if self._jobs.get(key) is job:
            del self._jobs[key]

    def _done(self, key: str, request: tuple, result: tuple) -> None:
        loaded, mesh, look, error = result
        record = request[0]
        if loaded is not None:
            self._loaded[(record.path, record.xray)] = loaded
        if self._wanted.get(key) is not request or self.panel.view is None:
            return  # a newer request is on its way, or the view has gone
        if error:
            self._clear(key)
            self._say(key, error)
            return
        self._said.pop(key, None)
        self.panel.view.set_mesh(
            layer(key),
            mesh,
            look,
            transparent=record.style != looks.SOLID,
            lines=record.style == looks.MESH,
        )
        self._drawn.add(key)

    def _clear(self, key: str) -> None:
        if key in self._drawn and self.panel.view is not None:
            self.panel.view.set_mesh(layer(key), meshes.Mesh.empty(), np.zeros((0, 5), np.float32))
        self._drawn.discard(key)

    def _say(self, key: str, text: str) -> None:
        if self._said.get(key) != text:
            self._said[key] = text
            self.panel.status.setText(text)

    def drawn(self) -> set[str]:
        """The keys of the maps drawn now."""
        return set(self._drawn)


def _work(record: MapRecord, points: np.ndarray, cached: Map | None) -> Callable[[Any], tuple]:
    """The background half: read the map unless *cached*, move it with its protein and contour
    it. Returns ``(map read or None, mesh, look, why it failed)``."""

    def work(_job: Any) -> tuple:
        loaded = None
        found = cached
        name = record.name or Path(record.path).name
        try:
            if found is None:
                found = loaded = read.read(Path(record.path), record.xray)
            alpha = looks.ALPHA if record.style == looks.TRANSPARENT else 1.0
            mesh, look = looks.drawn(
                found.moved(record.matrix), record.level, points, record.reach,
                record.color, record.difference, alpha,
            )  # fmt: skip
        except read.DensityError as err:
            return loaded, None, None, str(err)
        except contour.TooLarge:
            why = (
                f"{name} is too large to draw around so many atoms: carve it around the "
                "selection (Display ▸ Density)."
            )
            return loaded, None, None, why
        return loaded, mesh, look, ""

    return work
