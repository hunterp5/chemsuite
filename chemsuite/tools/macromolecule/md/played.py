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
on its α-carbons onto the structure as shown
(:func:`chemsuite.macromolecule.simulate.analyse.fitted`), which also lays the trajectory over the
crystal. A trajectory larger than :data:`MEMORY` keeps every s-th frame. A run still being written
grows as it goes (:func:`grow`).
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from chemsuite.app.document.tools import ToolContext
from chemsuite.macromolecule.simulate import analyse, trajectory
from chemsuite.macromolecule.simulate.pipeline import SYSTEM
from chemsuite.macromolecule.structure import store
from chemsuite.macromolecule.structure.model import AMINO, NUCLEIC, Structure
from chemsuite.macromolecule.workspace import played
from chemsuite.macromolecule.workspace.md_runs import RUNNING, MdRunRecord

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

    def positions(self, xyz: np.ndarray) -> np.ndarray:
        """Frames of the run's atoms (k, len(read), 3), fitted, as frames of the structure."""
        out = np.repeat(self.base[None], len(xyz), axis=0)
        reference = self.base[self.into].astype(np.float64)
        for k, frame in enumerate(xyz):
            moved = analyse.fitted(frame.astype(np.float64), reference, self.on)
            out[k, self.into] = moved
        return out

    def more(self) -> np.ndarray:
        """The frames written since the last read, as the structure's (k, n, 3)."""
        whole = trajectory.count_frames(self.path)
        chunks = []
        while self.next < whole:
            last = min(self.next + CHUNK * self.stride, whole)
            got = trajectory.frames(self.path, first=self.next, last=last, atoms=self.read)
            chunks.append(self.positions(got.xyz[:: self.stride]))
            self.next += math.ceil((last - self.next) / self.stride) * self.stride
        if not chunks:
            return np.zeros((0, self.structure.n_atoms, 3), np.float32)
        return np.concatenate(chunks)


def reader(record: MdRunRecord, s: Structure, model: int = 0) -> Reader:
    """How *record*'s frames map onto *s* (its *model* shown). Raises :class:`PlayError`."""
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
    whole = max(trajectory.count_frames(path), _expected(record))  # a live run will grow
    stride = max(1, math.ceil(whole * s.n_atoms * 12 / MEMORY))
    frame_ps = header.interval_ps or float(record.protocol.get("frame_ps", 0.0) or 0.0)
    base = np.array(s.xyz(model), dtype=np.float32)
    return Reader(path, s, base, read, into, on, frame_ps * stride, stride)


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


def is_playing(ctx: ToolContext, key: str) -> bool:
    session = macromolecule_workspace(ctx).session()
    return key in _PLAYING and played.playing(session, key) is not None


def can_play(ctx: ToolContext, key: str) -> bool:
    """Whether the run *key* has a frame to show on this machine."""
    record = macromolecule_workspace(ctx).md_runs.get(key)
    if record is None or record.missing:
        return False
    try:
        return trajectory.count_frames(record.trajectory) > 0
    except (OSError, ValueError):
        return False


def toggle(ctx: ToolContext, key: str) -> None:
    """Play the run *key* over its protein, or stop playing it."""
    if is_playing(ctx, key):
        stop(ctx, key)
    else:
        start(ctx, key)


def start(ctx: ToolContext, key: str, frame: int = 0) -> bool:
    """Read the run *key*'s frames in the background and play them over its protein."""
    workspace = macromolecule_workspace(ctx)
    record = workspace.md_runs.get(key)
    asset = ctx.table.assets.get(record.protein) if record is not None else None
    session = workspace.session()
    shown = session.display(record.protein) if record is not None else None
    if record is None or asset is None or shown is None or key in _LOADING:
        return False
    s = store.as_structure(asset.payload)
    try:
        made = reader(record, s, shown.model)
    except PlayError as err:
        played.unwant(session, record.protein)
        say(ctx, str(err))
        return False

    def work(_job) -> np.ndarray:
        return made.more()

    def given_up(*_args) -> None:
        _LOADING.discard(key)
        played.unwant(session, record.protein)

    def done(frames: np.ndarray) -> None:
        _LOADING.discard(key)
        now = session.display(record.protein)
        if now is None or now.structure is not s or not len(frames):
            played.unwant(session, record.protein)
            return  # edited while it was read
        for other, reading in list(_PLAYING.items()):  # one run plays over a protein at a time
            if reading.structure is s and other != key:
                _PLAYING.pop(other)
        _PLAYING[key] = made
        played.play(session, record.protein, frames, made.frame_ps, key, frame)

    _LOADING.add(key)
    job = ctx.run(f"Reading the frames of {record.protein}…", work, done)
    job.failed.connect(given_up)
    job.cancelled.connect(given_up)
    return True


def stop(ctx: ToolContext, key: str) -> bool:
    _PLAYING.pop(key, None)
    session = macromolecule_workspace(ctx).session()
    protein = played.playing(session, key)
    return protein is not None and played.stop(session, protein)


def grow(ctx: ToolContext, key: str) -> int:
    """Add the frames the run *key* has written since, if it is playing; how many came."""
    made = _PLAYING.get(key)
    session = macromolecule_workspace(ctx).session()
    protein = played.playing(session, key)
    if made is None or protein is None:
        return 0
    try:
        more = made.more()
    except (OSError, ValueError):
        return 0
    return len(more) if played.extend(session, protein, more) else 0


def restore(ctx: ToolContext) -> None:
    """Play the runs a reopened document was playing, from the frame it showed. Each stays
    wanted (and saved) until its frames are read or found missing."""
    session = macromolecule_workspace(ctx).session()
    for _protein, key, frame in played.wanted(session):
        start(ctx, key, frame)
