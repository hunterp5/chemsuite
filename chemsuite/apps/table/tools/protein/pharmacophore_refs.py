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

"""The pharmacophores the open viewer keeps, for the table's 3D Pharmacophore Screen.

Beside :mod:`.ligand_refs`, and the same shape: the viewer has them only while it is open, a
closed session can be opened to get at them, and a viewer that went while it was being asked
answers nothing rather than raising.
"""

from __future__ import annotations

import json
from collections.abc import Callable

from chemsuite.apps.table.document.tool_api import ToolContext
from chemsuite.bridge.link import BridgeError
from chemsuite.bridge.protocols import PharmRef
from chemsuite.chem.pharmacophore.model import Hypothesis

from .table_host import linked_session


def pharmacophore_refs(ctx: ToolContext) -> list[PharmRef]:
    """Every pharmacophore of every protein in the open viewer, in order."""
    viewer = linked_session(ctx).companion.viewer
    try:
        return viewer.pharmacophore_refs() if viewer is not None else []
    except BridgeError:  # it went as it was asked
        return []


def hypothesis_of(ctx: ToolContext, ref: PharmRef) -> Hypothesis | None:
    """The pharmacophore itself, in its protein's frame; None if the viewer, the protein or the
    pharmacophore has gone, or what came back is not a hypothesis this chemsuite can read."""
    viewer = linked_session(ctx).companion.viewer
    try:
        text = viewer.pharmacophore(ref.protein, ref.id) if viewer is not None else None
    except BridgeError:
        return None
    if text is None:
        return None
    return read_hypothesis(text)


def read_hypothesis(text: str) -> Hypothesis | None:
    """A hypothesis from the JSON the viewer sent, or None when it cannot be read.

    The two programs are the same build, so this should not fail; it is read defensively because
    the message crossed a socket, and a screen refusing to start says more than a traceback.
    """
    try:
        return Hypothesis.from_json(json.loads(text))
    except (ValueError, TypeError, KeyError):
        return None


def is_closed(ctx: ToolContext) -> bool:
    """Whether the document has a session whose viewer is not open: its pharmacophores are to be
    had by opening it (:func:`open_viewer`)."""
    session = linked_session(ctx)
    return session.companion.viewer is None and session.path is not None


def open_viewer(ctx: ToolContext) -> None:
    linked_session(ctx).show()


def watch_viewer(ctx: ToolContext, callback: Callable[[], None]) -> Callable[[], None]:
    """Call *callback* when the viewer comes, goes or opens another session; returns what stops
    it."""
    return linked_session(ctx).watch(callback)
