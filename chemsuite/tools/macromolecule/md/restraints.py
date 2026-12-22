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

"""Simulation ▸ Restraints: the chemist's own restraints on MD runs, from the viewer's selection
(MD_PLAN, D3).

They are kept with the document (``MacromoleculeWorkspace.md_restraints``), listed in the
Restraints pane, drawn over the protein by the viewer's overlay, and handed to every Simulate
run of their protein (:func:`specs`, which Simulate checks first with :func:`problem`).
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

from chemsuite.core.wording import plural
from chemsuite.macromolecule.simulate.restraints import (
    DISTANCE_K,
    FREEZE_K,
    HOLD_K,
    TITLES,
    RestraintSpec,
)
from chemsuite.macromolecule.simulate.spec import SpecError
from chemsuite.macromolecule.structure import store
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.workspace.md_restraints import (
    DISTANCE,
    FREEZE,
    MdRestraints,
    Restraint,
    drawn,
)

from ..context import ViewerContext
from ..tool import macromolecule_workspace, say


def _restraints(ctx: ViewerContext) -> MdRestraints:
    return macromolecule_workspace(ctx).md_restraints


def _structure(ctx: ViewerContext, protein: str) -> Structure | None:
    """*protein*'s structure: the one shown, else its asset's (a reopened document keeps it as
    bytes, and each unpacking is a new object)."""
    asset = ctx.store.assets.get(protein)
    if asset is None:
        return None
    shown = macromolecule_workspace(ctx).session().display(protein)
    return shown.structure if shown is not None else store.as_structure(asset.payload)


# -- adding --------------------------------------------------------------------------------------
def add_from_selection(ctx: ViewerContext, kind: str) -> list[Restraint]:
    """Restraints of *kind* from the viewer: a hold or freeze on each protein's selected heavy
    atoms, a distance between two selected atoms (else the last two-atom measurement)."""
    if kind == DISTANCE:
        made = add_distance(ctx)
        return [made] if made is not None else []
    session = macromolecule_workspace(ctx).session()
    out = []
    for shown in session.displays:
        s = shown.structure
        heavy = shown.selected & shown.active & (s.element != 1)  # the atoms a run has
        if heavy.any():
            k = FREEZE_K if kind == FREEZE else HOLD_K
            out.append(_restraints(ctx).add(
                Restraint("", shown.id, kind, tuple(int(u) for u in s.uid[heavy]), k)
            ))  # fmt: skip
    if not out:
        say(ctx, "No heavy atom is selected")
    else:
        atoms = sum(len(r.uids) for r in out)
        say(ctx, f"{TITLES[kind]} on {plural(atoms, 'heavy atom')}")
    return out


def add_distance(ctx: ViewerContext) -> Restraint | None:
    """A distance between the two atoms selected, or else the last distance measured, its
    target the distance now."""
    session = macromolecule_workspace(ctx).session()
    pair = _selected_pair(session) or _measured_pair(session)
    if pair is None:
        say(ctx, "Select two atoms of one protein, or measure the distance between them, first")
        return None
    protein, uids = pair
    s = _structure(ctx, protein)
    if s is None:
        return None
    shown = session.display(protein)
    model = shown.model if shown is not None and shown.structure is s else 0
    at = s.xyz(model)[s.indices(np.array(uids))]
    now = round(float(np.linalg.norm(at[0] - at[1])), 1)
    made = _restraints(ctx).add(Restraint("", protein, DISTANCE, uids, DISTANCE_K, max(now, 0.1)))
    say(ctx, f"Distance held at {made.target:.1f} Å")
    return made


def _selected_pair(session) -> tuple[str, tuple[int, int]] | None:
    picked = [(d, np.flatnonzero(d.selected & d.active)) for d in session.displays
              if (d.selected & d.active).any()]  # fmt: skip
    if len(picked) != 1 or len(picked[0][1]) != 2:
        return None
    shown, atoms = picked[0]
    return shown.id, (int(shown.structure.uid[atoms[0]]), int(shown.structure.uid[atoms[1]]))


def _measured_pair(session) -> tuple[str, tuple[int, int]] | None:
    for points in reversed(session.measurements):
        if len(points) == 2 and points[0][0] == points[1][0] and points[0][1] != points[1][1]:
            return points[0][0], (int(points[0][1]), int(points[1][1]))
    return None


# -- naming and checking -------------------------------------------------------------------------
def describe(ctx: ViewerContext, restraint: Restraint) -> str:
    """The atoms *restraint* holds, in words."""
    s = _structure(ctx, restraint.protein)
    if s is None:
        return plural(len(restraint.uids), "atom")
    index = s.indices(np.array(restraint.uids))
    found = index[index >= 0]
    gone = len(index) - len(found)
    lost = f" ({gone} missing)" if gone else ""
    if not len(found):
        return f"{plural(len(index), 'atom')}, all missing"
    if restraint.kind == DISTANCE or len(found) == 1:
        return " – ".join(s.atom_label(int(i)) for i in found) + lost
    residues = np.unique(s.residue_of[found])
    first, last = s.residue_label(int(residues[0])), s.residue_label(int(residues[-1]))
    where = first
    if len(residues) > 1:
        where = f"{first} to {last}, {plural(len(residues), 'residue')}"
    return f"{plural(len(found), 'atom')} of {where}{lost}"


def specs(ctx: ViewerContext, protein: str) -> list[RestraintSpec]:
    """*protein*'s restraints as a run takes them. Raises :exc:`SpecError` for one a run cannot
    take."""
    return [RestraintSpec(r.kind, r.uids, r.k, r.target, r.tolerance, describe(ctx, r))
            for r in _restraints(ctx).of(protein)]  # fmt: skip


def problem(ctx: ViewerContext, protein: str, s: Structure) -> str:
    """Why *protein*'s restraints cannot hold a run of *s* (the structure the run is of, its
    excluded parts left out), or ""."""
    try:
        made = specs(ctx, protein)
    except SpecError as err:
        return str(err)
    active = s.active()  # the atoms a run is built of (``build.system_spec``)
    for spec in made:
        index = s.indices(np.array(spec.uids))
        gone = int((index < 0).sum() + (~active[index[index >= 0]]).sum())
        if gone:
            return f"{spec.title}: {plural(gone, 'atom')} not in the run"
    return ""


# -- the pane and the view -----------------------------------------------------------------------
def _panel(ctx: ViewerContext):
    from chemsuite.macromolecule.ui.restraints import RestraintsPanel

    panel = ctx.find_panel(RestraintsPanel.tool_id)
    return panel if isinstance(panel, RestraintsPanel) else None


def show_restraints(ctx: ViewerContext):
    """Open the Restraints pane (or bring the open one forward), beside the viewer."""
    from chemsuite.macromolecule.ui.restraints import RestraintsPanel

    from ..tool import TOOL_ID

    panel = _panel(ctx)
    if panel is None:
        panel = RestraintsPanel(
            _restraints(ctx),
            add=lambda kind: add_from_selection(ctx, kind),
            describe=lambda restraint: describe(ctx, restraint),
        )
        ctx.add_panel(panel, panel.title(), beside=ctx.find_panel(TOOL_ID))
    return panel


def restore_restraints(ctx: ViewerContext, state: dict):
    return show_restraints(ctx)


def draw_on(ctx: ViewerContext, overlay) -> Callable[[], None]:
    """Draw the document's restraints on the viewer's *overlay* (None with no 3D view);
    returns what stops it."""
    if overlay is None:
        return lambda: None
    kept = _restraints(ctx)
    session = macromolecule_workspace(ctx).session()
    overlay.marks = lambda: drawn(kept, session)
    stop = kept.changed.connect(lambda _key: overlay.update())

    def stopped() -> None:
        stop()
        overlay.marks = None

    return stopped
