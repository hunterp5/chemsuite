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

"""A run's frames playing over its protein (MD_PLAN, D2).

The frames are read, mapped onto the structure's atoms and fitted by the bridge
(``tools/macromolecule/md/played.py``), which knows the engine; here they are only handed to the
protein's :class:`~chemsuite.macromolecule.look.display.Display`, which keeps them beside its
structure, and the session is told the scene changed. Stepping a frame never moves a docking
pose: a pose's models are numbered apart from a run's frames.

These take the session as their first argument rather than living on it, as :mod:`.focus` does.
"""

from __future__ import annotations

import numpy as np


def play(session, protein: str, frames: np.ndarray, frame_ps: float, key: str,
         frame: int = 0, *, saved: bool = True) -> bool:  # fmt: skip
    """Play *frames* over *protein*, showing *frame*; False when there is no such protein.
    *saved* False keeps them out of the document's state (a PCA's mode)."""
    shown = session.display(protein)
    if shown is None:
        return False
    shown.play(frames, frame_ps, key, frame, saved=saved)
    session.touched()
    session._changed(rebuilt=True)
    return True


def extend(session, protein: str, more: np.ndarray) -> bool:
    """Add frames the run has written since to what *protein* plays."""
    shown = session.display(protein)
    if shown is None or not shown.extend(more):
        return False
    session.sceneChanged.emit()  # the frame shown is unchanged; the count is not
    return True


def set_frame(session, protein: str, frame: int) -> None:
    shown = session.display(protein)
    if shown is not None and shown.set_frame(frame):
        session.touched()
        session._changed(rebuilt=True)


def stop(session, protein: str) -> bool:
    """Back to *protein*'s own positions."""
    shown = session.display(protein)
    if shown is None or not shown.stop_playing():
        return False
    session.touched()
    session._changed(rebuilt=True)
    return True


def playing(session, key: str) -> str | None:
    """The protein playing the run *key*, or None."""
    for shown in session.displays:
        if shown.played == key:
            return shown.id
    return None


def wanted(session) -> list[tuple[str, str, int]]:
    """The runs saved as playing whose frames have not been read yet: (protein, key, frame)."""
    return [(d.id, *d.wanted) for d in session.displays if d.wanted is not None]


def unwant(session, protein: str) -> None:
    """Give up a saved run's playing (its frames are not on this machine)."""
    shown = session.display(protein)
    if shown is not None:
        shown.wanted = None
