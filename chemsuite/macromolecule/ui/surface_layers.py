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
"""The session's surfaces, each built in the background and drawn as a layer of its own.

What a surface is built from (its atoms, their positions, how it is made, what it is cut around)
is its :class:`Shape`. Only a new shape is built again: ticking, coloring and styles work on the
mesh there is, and two surfaces of one shape share it. The last mesh stays on screen until the
new one arrives.

One build runs per surface. A change of how it is made drops the one running for the new one; a
move of the atoms alone (a run playing) lets it finish and draws it before starting on where the
atoms are now, so a surface keeps up as well as it can instead of never arriving. A mesh whose
protein was edited meanwhile is dropped: its owners are the old structure's atoms.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

import numpy as np
import shiboken6
from PySide6.QtCore import QObject

from chemsuite.macromolecule.look import mesh as meshes
from chemsuite.macromolecule.look import skin
from chemsuite.macromolecule.look.display import Display
from chemsuite.macromolecule.look.scene import flags as flags_of
from chemsuite.macromolecule.look.surface import SurfaceOptions
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.workspace.surfaces import SurfaceRecord

if TYPE_CHECKING:
    from .builds import Run
    from .panel import MacromoleculePanel

BUILDING = "Building a surface"
COLORING = "Coloring a surface by electrostatics"


def layer(key: str) -> str:
    return f"surface {key}"


@dataclass(frozen=True, eq=False)
class Shape:
    """What a surface's mesh is made from."""

    structure: Structure  # the document's, whose atoms own the mesh
    place: tuple  # which of its positions: the model, or the run and frame playing
    atoms: bytes  # the indices covered
    options: SurfaceOptions
    near: tuple
    reach: float

    def same_but_moved(self, other: Shape) -> bool:
        return self.structure is other.structure and (
            (self.atoms, self.options, self.near, self.reach)
            == (other.atoms, other.options, other.near, other.reach)
        )

    def same(self, other: Shape) -> bool:
        return self.place == other.place and self.same_but_moved(other)


@dataclass(eq=False)
class Made:
    """A built mesh, the potential over it once asked for, and its dots once drawn."""

    shape: Shape
    mesh: meshes.Mesh
    potential: np.ndarray | None = None
    dots: tuple[meshes.Mesh, np.ndarray] | None = field(default=None)

    def drawn(self, style: str) -> tuple[meshes.Mesh, np.ndarray | None]:
        if style != skin.DOTS or not len(self.mesh):
            return self.mesh, None
        if self.dots is None:
            self.dots = skin.drawn(self.mesh, style)
        return self.dots


@dataclass(eq=False)
class Drawn:
    """What the view has of a surface."""

    source: meshes.Mesh  # before its owners were numbered as the scene's
    offset: int
    lines: bool
    mesh: meshes.Mesh
    look: np.ndarray


def shape_of(record: SurfaceRecord, shown: Display) -> Shape:
    place = (shown.played, shown.frame) if shown.playing else ("", shown.model)
    atoms = np.flatnonzero(record.mask(shown)).tobytes()
    return Shape(shown.structure, place, atoms, record.options, record.near,
                 record.reach if record.near else 0.0)  # fmt: skip


class SurfaceLayers(QObject):
    def __init__(self, panel: MacromoleculePanel, run: Run | None) -> None:
        super().__init__(panel)
        self.panel = panel
        self.session = panel.session
        self.surfaces = panel.session.surfaces
        self._run = run
        self._made: dict[str, Made] = {}
        self._running: dict[str, tuple[Shape, bool, Any]] = {}  # shape, potential too, job
        self._drawn: dict[str, Drawn] = {}
        #: what a surface's last build was of, when it failed or was canceled: not tried again
        self._gave_up: dict[str, tuple[Shape, bool]] = {}
        self._stop = self.surfaces.changed.connect(self._changed)
        panel.signals.sceneChanged.connect(self.redraw)
        panel.signals.lookChanged.connect(self.redraw)
        self.redraw()

    def close(self) -> None:
        self._stop()
        self._stop = lambda: None
        for _shape, _potential, job in self._running.values():
            job.cancel()
        self._running.clear()

    def busy(self) -> bool:
        return bool(self._running)

    def drawn(self, key: str) -> Drawn | None:
        """What the view has of the surface *key* (None: it is not drawn)."""
        return self._drawn.get(key)

    # -- drawing --------------------------------------------------------------------------------
    def redraw(self) -> None:
        for record in self.surfaces:
            self._draw(record)
        for key in {*self._made, *self._drawn, *self._running}:
            if self.surfaces.get(key) is None:
                self._forget(key)

    def _changed(self, key: str) -> None:
        record = self.surfaces.get(key) if key else None
        if record is None:
            self.redraw()
        else:
            self._draw(record)

    def _draw(self, record: SurfaceRecord) -> None:
        if self.panel.view is None:
            return
        key = record.key
        shown = self.session.display(record.protein)
        if shown is None or not shown.visible or not record.visible:
            self._clear(key)
            return
        shape = shape_of(record, shown)
        if not shape.atoms:
            self._clear(key)
            return
        made = self._find(key, shape)
        wants = record.scheme == skin.ELECTROSTATICS
        if made is None or (wants and made.potential is None):
            self._build(key, shape, made, wants)
        made = self._made.get(key)
        if made is None or made.shape.structure is not shown.structure:
            self._clear(key)  # nothing to show of this structure yet
            return
        self._show(record, shown, made)

    def _find(self, key: str, shape: Shape) -> Made | None:
        """The mesh of *shape*, this surface's or another's."""
        own = self._made.get(key)
        for made in ([own] if own is not None else []) + list(self._made.values()):
            if made.shape.same(shape):
                self._made[key] = made
                return made
        return None

    def _show(self, record: SurfaceRecord, shown: Display, made: Made) -> None:
        mesh, source = made.drawn(record.style)
        if not len(mesh):
            self._clear(record.key)
            return
        values = made.potential
        if values is not None and source is not None:
            values = values[source]
        # a pocket's wall belongs partly to residues past the focused site: it never fades
        flags = flags_of(shown.structure.n_atoms, shown.selected) if record.near else shown.flags()
        look = skin.look(shown.structure, mesh, flags, record.scheme, record.rgb,
                         record.transparency, values, record.own_colors())  # fmt: skip
        scene = self.session.scene
        offset = int(scene.atom_offsets[scene.displays.index(shown)])
        lines = record.style == skin.MESH
        old = self._drawn.get(record.key)
        view = self.panel.view
        if (old is not None and old.source is mesh and old.offset == offset
                and old.lines == lines):  # fmt: skip
            if not np.array_equal(old.look, look):
                old.look = look
                view.set_mesh_look(layer(record.key), look)
            return
        from .view import ATOM

        numbered = meshes.Mesh(mesh.vertices, mesh.triangles, mesh.owner + offset)
        self._drawn[record.key] = Drawn(mesh, offset, lines, numbered, look)
        view.set_mesh(layer(record.key), numbered, look, owner=ATOM, transparent=True,
                      lines=lines)  # fmt: skip

    def _clear(self, key: str) -> None:
        if self._drawn.pop(key, None) is not None and self.panel.view is not None:
            self.panel.view.remove_mesh(layer(key))

    def _forget(self, key: str) -> None:
        self._clear(key)
        self._made.pop(key, None)
        self._gave_up.pop(key, None)
        running = self._running.pop(key, None)
        if running is not None:
            running[2].cancel()

    # -- building -------------------------------------------------------------------------------
    def _build(self, key: str, shape: Shape, made: Made | None, potential: bool) -> None:
        """Start on *shape*'s mesh (or only the potential over the one *made*), unless that is
        running, or a build that only the atoms' positions tell from it is."""
        running = self._running.get(key)
        if running is not None:
            under_way, with_potential, job = running
            if under_way.same_but_moved(shape) and (with_potential or not potential):
                return
            del self._running[key]
            job.cancel()
        gave_up = self._gave_up.get(key)
        if gave_up is not None and gave_up[0].same(shape) and gave_up[1] == potential:
            return
        shown = self.session.display(self.surfaces.get(key).protein)
        work = _work(shape, shown, made, potential)
        if self._run is None:
            self._made[key] = work(None)
            return
        alive = shiboken6.isValid  # the viewer can close while the job runs
        started: list[Any] = []

        def done(result: Made) -> None:
            if alive(self) and started and self._is_running(key, started[0]):
                self._finished(key, result)

        def over() -> None:
            if alive(self) and self._is_running(key, started[0]):
                del self._running[key]
                self._gave_up[key] = (shape, potential)

        job = self._run(COLORING if made is not None else BUILDING, work, done)
        if job is None:
            return
        started.append(job)
        self._running[key] = (shape, potential, job)
        job.done.connect(over)

    def _is_running(self, key: str, job: Any) -> bool:
        running = self._running.get(key)
        return running is not None and running[2] is job

    def _finished(self, key: str, result: Made) -> None:
        del self._running[key]
        record = self.surfaces.get(key)
        if record is None:
            return
        shown = self.session.display(record.protein)
        if shown is None or shown.structure is not result.shape.structure:
            return
        self._made[key] = result
        self._draw(record)  # and starts again when something changed since


def _work(
    shape: Shape, shown: Display, made: Made | None, potential: bool
) -> Callable[[Any], Made]:
    """What builds *shape*, with copies of what it reads."""
    structure, model = shown.positioned()
    active = shown.included.copy() if potential else None  # the potential of what is there

    def work(_job: Any) -> Made:
        if made is not None:
            mesh = made.mesh
        else:
            near = np.array(shape.near) if shape.near else None
            atoms = np.frombuffer(shape.atoms, np.int64)
            mesh = skin.build(structure, atoms, model, shape.options, near, shape.reach)
        values = skin.potential(structure, mesh, model, active) if potential else None
        return Made(shape, mesh, values)

    return work
