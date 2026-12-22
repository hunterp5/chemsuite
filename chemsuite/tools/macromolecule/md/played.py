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

"""Playing an MD run over its protein (MD_PLAN, D2): reading its frames for the viewer.

A run's frames hold the solvated system's atoms, not the structure's, so they are mapped onto
the structure through the uids of the solvated system (``system.json`` in the run's folder,
written before the dynamics began, so a run still going can be played). The atoms the run added
— its waters and ions — are left out; the structure's atoms the run did not have (parts left out
of it) keep their own positions. A run whose atoms are not all in the structure any more (edited
or prepared again since) is refused with a sentence.

The frames are written unwrapped, so a complex drifts and tumbles through the box; each is fitted
on its α-carbons onto the structure as shown (a Kabsch fit, as
:func:`chemsuite.macromolecule.simulate.analyse.fitted` makes), which also lays the trajectory over
the crystal. A trajectory larger than :data:`MEMORY` keeps every s-th frame. A run still being
written grows as it goes (:func:`grow`).

Each frame's fit, box and complex center are kept too, so the periodic box can be drawn as it
breathes (System Builder, S4). A run whose frames hold the whole box can be read with its solvent
as well (``solvent=True``): each water and ion goes to its image nearest the complex in that
frame's box, then moves with the frame's fit (:mod:`chemsuite.macromolecule.simulate.solvent`).
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from chemsuite.macromolecule.simulate import pipeline, trajectory
from chemsuite.macromolecule.simulate.periodic import box_vectors, nearest_images
from chemsuite.macromolecule.simulate.pipeline import SYSTEM
from chemsuite.macromolecule.simulate.solvent import Solvent, solvent_structure
from chemsuite.macromolecule.structure.model import AMINO, NUCLEIC, Structure
from chemsuite.macromolecule.workspace import played
from chemsuite.macromolecule.workspace.md_runs import RUNNING, MdRunRecord
from chemsuite.superpose import kabsch

from ..context import ViewerContext
from ..tool import macromolecule_workspace, say

#: the most memory a played trajectory may hold (bytes); past it, every s-th frame is kept
MEMORY = 512 * 1024 * 1024
#: frames read at a time, so a stride never holds the skipped frames all at once
CHUNK = 64
#: the fewest atoms a fit is made on
MIN_FIT = 3


class PlayError(ValueError):
    """A run that cannot be played over its structure; the message says why."""


@dataclass
class Chunk:
    """Frames read: the structure's positions, and each frame's fit (4×4, the run's frame onto
    the structure's), its box (None when the file stores none), the complex's center in the run's
    frame and, when the solvent is read, the solvent placed in the structure's frame."""

    positions: np.ndarray  # float32 (k, n, 3)
    transforms: np.ndarray  # (k, 4, 4)
    vectors: np.ndarray | None  # (k, 3, 3) Å
    centers: np.ndarray  # (k, 3) Å
    water: np.ndarray | None = None  # float32 (k, m, 3)


@dataclass
class Reader:
    """How a run's frames become positions of the structure's atoms."""

    path: Path
    structure: Structure
    base: np.ndarray  # float32 (n, 3): the structure as shown, for the atoms the run lacks
    read: np.ndarray  # int: the frame's atoms that are the structure's
    into: np.ndarray  # int: where each of those goes in the structure
    on: np.ndarray  # int, into ``read``: the atoms each frame is fitted on
    frame_ps: float
    stride: int = 1
    next: int = 0  # the next frame of the file to read
    solvent: Solvent | None = None  # the run's added atoms, when they are read too
    boxed: bool = False  # whether the file stores each frame's box
    #: every frame read so far: its fit, box and complex center (the box drawn as it breathes)
    cells: Chunk | None = None

    def chunk(self, xyz: np.ndarray, cell: np.ndarray | None) -> Chunk:
        """Frames of the atoms read (k, len(read) [+ the solvent's], 3) as a :class:`Chunk`."""
        k, n = len(xyz), len(self.read)
        out = np.repeat(self.base[None], k, axis=0)
        reference = self.base[self.into].astype(np.float64)
        transforms = np.zeros((k, 4, 4))
        centers = np.zeros((k, 3))
        vectors = box_vectors(cell) if cell is not None else None
        m = len(self.solvent.atoms) if self.solvent is not None else 0
        water = None if self.solvent is None else np.zeros((k, m, 3), np.float32)
        for f, frame in enumerate(xyz.astype(np.float64)):
            own = frame[:n]
            transform, _rmsd = kabsch.fit(own[self.on], reference[self.on])
            out[f, self.into] = own @ transform[:3, :3].T + transform[:3, 3]
            transforms[f], centers[f] = transform, own.mean(axis=0)
            if water is not None and vectors is not None:
                placed = nearest_images(frame[n:], self.solvent.starts, vectors[f], centers[f])
                water[f] = placed @ transform[:3, :3].T + transform[:3, 3]
        return Chunk(out, transforms, vectors, centers, water)

    def atoms(self) -> np.ndarray:
        """The frame's atoms read: the structure's, then the solvent's."""
        if self.solvent is None:
            return self.read
        return np.concatenate([self.read, self.solvent.atoms])

    def more(self) -> np.ndarray:
        """The frames written since the last read, as the structure's (k, n, 3)."""
        return self.more_chunk().positions

    def more_chunk(self) -> Chunk:
        """The frames written since the last read, with their boxes and fits."""
        whole = trajectory.count_frames(self.path)
        chunks = []
        atoms = self.atoms()
        while self.next < whole:
            last = min(self.next + CHUNK * self.stride, whole)
            got = trajectory.frames(self.path, first=self.next, last=last, atoms=atoms)
            cell = got.box[:: self.stride] if got.box is not None and self.boxed else None
            chunks.append(self.chunk(got.xyz[:: self.stride], cell))
            self.next += math.ceil((last - self.next) / self.stride) * self.stride
        if not chunks:  # none new: an empty chunk of the same shapes
            none = np.zeros((0, len(atoms), 3), np.float32)
            chunks = [self.chunk(none, np.zeros((0, 6)) if self.boxed else None)]
        made = Chunk(
            np.concatenate([c.positions for c in chunks]),
            np.concatenate([c.transforms for c in chunks]),
            np.concatenate([c.vectors for c in chunks]) if self.boxed else None,
            np.concatenate([c.centers for c in chunks]),
            np.concatenate([c.water for c in chunks]) if self.solvent is not None else None,
        )
        cells = self.cells
        joined = (made.transforms, made.vectors, made.centers) if cells is None else (
            np.concatenate([cells.transforms, made.transforms]),
            None if made.vectors is None else np.concatenate([cells.vectors, made.vectors]),
            np.concatenate([cells.centers, made.centers]),
        )  # fmt: skip
        self.cells = Chunk(np.zeros((0, 0, 3), np.float32), *joined)
        return made


def reader(
    record: MdRunRecord,
    s: Structure,
    model: int = 0,
    *,
    solvent: bool = False,
    memory: int | None = None,
) -> Reader:
    """How *record*'s frames map onto *s* (its *model* shown), with the solvent too when asked
    and the frames hold the whole box; every s-th frame is kept so they fit in *memory* bytes
    (:data:`MEMORY` by default; several runs read together share it). Raises :class:`PlayError`."""
    folder = Path(record.folder)
    path = record.trajectory
    if not path.is_file():
        raise PlayError(f"The frames of this run are not on this machine: {path}")
    try:
        system = _uids(json.loads((folder / SYSTEM).read_text(encoding="utf-8")))
        header = trajectory.read_header(path)
    except (OSError, ValueError) as err:
        raise PlayError(f"The run's files could not be read: {err}") from None
    # the frame's atoms: the solvated system's (a stripped run, the first of them)
    uid = np.full(header.n_atoms, trajectory.ADDED, np.int64)
    known = min(header.n_atoms, len(system))
    uid[:known] = system[:known]
    read = np.flatnonzero(uid != trajectory.ADDED)
    into = s.indices(uid[read])
    if not len(read) or (into < 0).any():
        raise PlayError("The structure has changed since this run: its atoms are not all there")
    on = _fit_atoms(s, into)
    water = _solvent(folder, header.n_atoms) if solvent else None
    atoms = s.n_atoms + (len(water.atoms) if water is not None else 0)
    whole = max(trajectory.count_frames(path), _expected(record))  # a live run will grow
    budget = MEMORY if memory is None else memory
    stride = max(1, math.ceil(whole * atoms * 12 / max(budget, 1)))
    frame_ps = header.interval_ps or float(record.protocol.get("frame_ps", 0.0) or 0.0)
    base = np.array(s.xyz(model), dtype=np.float32)
    return Reader(path, s, base, read, into, on, frame_ps * stride, stride, solvent=water,
                  boxed=header.has_box)  # fmt: skip


def _solvent(folder: Path, frame_atoms: int) -> Solvent | None:
    """The run's added atoms, when its frames hold every atom of its system; else None."""
    try:
        system, xyz = pipeline.read_system(folder)
    except (OSError, ValueError):
        return None
    if system.n_atoms != frame_atoms:  # the frames were written without the water
        return None
    return solvent_structure(system, xyz)


def whole_box(record: MdRunRecord) -> bool:
    """Whether the run's frames hold its water and ions, not the complex alone."""
    try:
        system = _uids(json.loads((Path(record.folder) / SYSTEM).read_text(encoding="utf-8")))
        header = trajectory.read_header(record.trajectory)
    except (OSError, ValueError):
        return False
    return header.n_atoms == len(system) and bool((system == trajectory.ADDED).any())


def _expected(record: MdRunRecord) -> int:
    """How many frames a run still going will have written when it ends (0 for one ended)."""
    if record.status != RUNNING:
        return 0
    produce, every = record.protocol.get("produce_ps"), record.protocol.get("frame_ps")
    numbers = all(isinstance(v, int | float) and not isinstance(v, bool) for v in (produce, every))
    return int(produce // every) if numbers and every > 0 else 0


def _uids(saved: object) -> np.ndarray:
    """The atom uids of a saved system spec (``atoms.uid``); :exc:`ValueError` otherwise."""
    atoms = saved.get("atoms") if isinstance(saved, dict) else None
    uid = atoms.get("uid") if isinstance(atoms, dict) else None
    if not isinstance(uid, list) or not all(type(u) is int for u in uid):
        raise ValueError("the system has no atom uids")
    return np.array(uid, dtype=np.int64)


def _fit_atoms(s: Structure, into: np.ndarray) -> np.ndarray:
    """Which of the run's atoms a frame is fitted on: the α-carbons (or nucleic C4'), or every
    heavy atom when there are too few."""
    residue = s.residue_of[into]
    trace = np.isin(s.name[into], ("CA", "C4'")) & np.isin(s.res_kind[residue], (AMINO, NUCLEIC))
    if trace.sum() >= MIN_FIT:
        return np.flatnonzero(trace)
    heavy = s.element[into] != 1
    return np.flatnonzero(heavy) if heavy.sum() >= MIN_FIT else np.arange(len(into))


# -- in the app ----------------------------------------------------------------------------------
#: the runs playing in this session, by run key
_PLAYING: dict[str, Reader] = {}
#: the runs whose frames are being read now
_LOADING: set[str] = set()
#: what each run playing shows of its box and solvent, by run key: (box, water)
_SHOW: dict[str, tuple[bool, bool]] = {}


def is_playing(ctx: ViewerContext, key: str) -> bool:
    session = macromolecule_workspace(ctx).session()
    return key in _PLAYING and played.playing(session, key) is not None


def can_play(ctx: ViewerContext, key: str) -> bool:
    """Whether the run *key* has a frame to show on this machine."""
    record = macromolecule_workspace(ctx).md_runs.get(key)
    if record is None or record.missing:
        return False
    try:
        return trajectory.count_frames(record.trajectory) > 0
    except (OSError, ValueError):
        return False


def toggle(ctx: ViewerContext, key: str) -> None:
    """Play the run *key* over its protein, or stop playing it."""
    if is_playing(ctx, key):
        stop(ctx, key)
    else:
        start(ctx, key)


def start(ctx: ViewerContext, key: str, frame: int = 0, *, solvent: bool = False) -> bool:
    """Read the run *key*'s frames in the background and play them over its protein, its
    solvent too when asked."""
    workspace = macromolecule_workspace(ctx)
    record = workspace.md_runs.get(key)
    asset = ctx.store.assets.get(record.protein) if record is not None else None
    session = workspace.session()
    shown = session.display(record.protein) if record is not None else None
    if record is None or asset is None or shown is None or key in _LOADING:
        return False
    # the structure shown, not one unpacked afresh: a reopened document keeps its proteins as
    # bytes, so each unpacking is a new object and "edited while read" below would always hold
    s = shown.structure
    try:
        made = reader(record, s, shown.model, solvent=solvent)
    except PlayError as err:
        played.unwant(session, record.protein)
        say(ctx, str(err))
        return False

    def work(_job) -> Chunk:
        return made.more_chunk()

    def given_up(*_args) -> None:
        _LOADING.discard(key)
        played.unwant(session, record.protein)

    def done(chunk: Chunk) -> None:
        _LOADING.discard(key)
        now = session.display(record.protein)
        if now is None or now.structure is not s or not len(chunk.positions):
            played.unwant(session, record.protein)
            return  # edited while it was read
        for other, reading in list(_PLAYING.items()):  # one run plays over a protein at a time
            if reading.structure is s and other != key:
                _PLAYING.pop(other)
                _SHOW.pop(other, None)
        _PLAYING[key] = made
        _cell(session, record.protein, key, made, chunk.water)
        played.play(session, record.protein, chunk.positions, made.frame_ps, key, frame)

    _LOADING.add(key)
    job = ctx.run(f"Reading the frames of {record.protein}…", work, done)
    job.failed.connect(given_up)
    job.cancelled.connect(given_up)
    return True


def stop(ctx: ViewerContext, key: str) -> bool:
    _PLAYING.pop(key, None)
    _SHOW.pop(key, None)
    session = macromolecule_workspace(ctx).session()
    protein = played.playing(session, key)
    if protein is not None:
        held = session.solvation.get(protein)
        if held is not None and held.source == key:
            session.solvation.remove(protein)
    return protein is not None and played.stop(session, protein)


def grow(ctx: ViewerContext, key: str) -> int:
    """Add the frames the run *key* has written since, if it is playing; how many came."""
    made = _PLAYING.get(key)
    session = macromolecule_workspace(ctx).session()
    protein = played.playing(session, key)
    if made is None or protein is None:
        return 0
    try:
        more = made.more_chunk()
    except (OSError, ValueError):
        return 0
    held = session.solvation.get(protein)
    if held is not None and held.source == key:
        if held.solvent is not None and more.water is not None and len(more.water):
            held.solvent.extend(more.water)
        _cells_of(held, made)
    return len(more.positions) if played.extend(session, protein, more.positions) else 0


# -- the box and solvent of a run playing ------------------------------------------------------
def _cells_of(held, made: Reader) -> None:
    """Give *held* every frame's cell the run's reader has read."""
    cells = made.cells
    if cells is not None and cells.vectors is not None:
        held.vectors, held.center, held.transform = cells.vectors, cells.centers, cells.transforms


def _cell(session, protein: str, key: str, made: Reader, water: np.ndarray | None) -> None:
    """Hold the box (and, when read, the solvent) of the run *key* over *protein*, drawn as
    :data:`_SHOW` asks; drop what another run left there."""
    from chemsuite.macromolecule.workspace.solvent import Shown, solvent_display

    held = session.solvation.get(protein)
    if held is not None and held.source != key:
        session.solvation.remove(protein)
    box, wet = _SHOW.get(key, (False, False))
    if made.cells is None or made.cells.vectors is None or not (box or wet):
        return
    shown = session.display(protein)
    display = None
    if made.solvent is not None and water is not None and len(water) and shown is not None:
        first = made.solvent.structure.with_coords(water[0])
        display = solvent_display(shown, first, water, made.frame_ps, key)
    held = Shown(key, display, made.cells.vectors, made.cells.centers, made.cells.transforms,
                 box, wet and display is not None, played=True)  # fmt: skip
    session.solvation.put(protein, held)


def can_show(ctx: ViewerContext, key: str) -> tuple[bool, bool]:
    """Whether the run *key*, playing, can show its box, and its solvent."""
    made = _PLAYING.get(key)
    if made is None or not is_playing(ctx, key) or not made.boxed:
        return False, False
    record = macromolecule_workspace(ctx).md_runs.get(key)
    return True, record is not None and whole_box(record)


def shown_run(ctx: ViewerContext, key: str) -> tuple[bool, bool]:
    """Whether the run *key*'s box and its solvent are drawn."""
    session = macromolecule_workspace(ctx).session()
    protein = played.playing(session, key)
    held = session.solvation.get(protein) if protein is not None else None
    if held is None or held.source != key:
        return False, False
    return held.box, held.water


def show_run(ctx: ViewerContext, key: str, *, box: bool, water: bool) -> bool:
    """Draw the box and the solvent of the run *key*, playing, as asked. The solvent is read
    the first time it is asked for (the frames read again, from the frame shown)."""
    workspace = macromolecule_workspace(ctx)
    session = workspace.session()
    made = _PLAYING.get(key)
    protein = played.playing(session, key)
    if made is None or protein is None:
        return False
    _SHOW[key] = (box, water)
    if water and made.solvent is None:
        record = workspace.md_runs.get(key)
        if record is None or not whole_box(record):
            return False
        frame = session.display(protein).frame
        return start(ctx, key, frame, solvent=True)
    held = session.solvation.get(protein)
    if held is None or held.source != key:
        _cell(session, protein, key, made, None)
    else:
        held.box, held.water = box, water and held.solvent is not None
        if not (held.box or held.water):
            session.solvation.remove(protein)
    session.built()  # redraw
    return True


def restore(ctx: ViewerContext) -> None:
    """Play the runs a reopened document was playing, from the frame it showed. Each stays
    wanted (and saved) until its frames are read or found missing."""
    session = macromolecule_workspace(ctx).session()
    for _protein, key, frame in played.wanted(session):
        start(ctx, key, frame)
