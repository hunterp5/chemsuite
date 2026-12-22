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
"""The protein workbench's one source of truth: which proteins, how shown, what is selected.

Qt-free: it runs with no window (scripts, tests, later docking and MD drive it directly), and
outlives the viewer's window, which attaches to it when opened (``macromolecule/ui/session.py``
turns its events into Qt signals).

The proteins are the ``protein`` assets of an :class:`~chemsuite.core.assets.AssetHost` (a
table document, or a workspace's own store); the session follows them (a protein added,
replaced, removed or undone shows at once). Each has a
:class:`~chemsuite.macromolecule.look.display.Display`; the tree, the sequence strip, the selection
bar and the 3D view all read and change the session, never each other, and redraw on its
events (:class:`~.events.Event`):

- ``proteinsChanged``: proteins came or went, or one was shown or hidden;
- ``sceneChanged``: what is drawn changed (styles, cartoon, the model shown):
  geometry is rebuilt;
- ``lookChanged``: only colours or the selection changed: only the look is uploaded;
- ``selectionChanged``: the atom selection changed;
- ``hovered``: the atom under the pointer (the protein's id and atom index, or "" and -1);
- ``focusChanged``: a ligand or other atoms were focused, or the focus cleared (moves the camera);
- ``measurementsChanged``: a measurement was added or removed, or atoms picked for one;
- ``labelsChanged``: labels were added or cleared;
- ``edited``: a protein's structure was replaced (an edit here, or its undo): the viewer
  follows its current row again, so a pose is placed in the new structure.

``revision`` counts the changes worth saving (how proteins look, named selections, focus,
labels, measurements), not the atom selection or hover, so the document can tell it needs
saving.

Slow parts (interactions, large cartoons) are built off the GUI thread when the
session is ``deferred``: the viewer sets :attr:`schedule` (its builder's) while it is open;
the scene shows the last build until the new one arrives (:meth:`built`).

Selections are atom masks per protein. Saved ("named") selections, measurements, labels and
the focused ligand are kept as atom uids, so they survive edits of the structure.

Edits (delete, element, charge, rename, renumber: :mod:`chemsuite.macromolecule.structure.edit`)
replace the protein's asset, each one step of the host's history; the display of the edited
structure takes the old one's look atom by atom (:meth:`Display.carry`). Renaming a ligand
that table rows name renames it there too, in the same step, through ``relabel`` (the host's
:meth:`~chemsuite.macromolecule.ui.host.LinkedRow.relabel`).

A pose (a row's own 3D ligand that is not one of the protein's residues: docked, or moved in
the sketcher) is drawn by a display of its own, ``pose``, holding the protein and the pose
merged (:func:`chemsuite.macromolecule.chem.poses.merged`) with only the pose drawn, so its
interactions with the protein are found as for any ligand. It is not an asset and is not
saved: the table's current row brings it back.
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import replace

import numpy as np

from chemsuite.core.assets import Asset, AssetHost, PutAsset
from chemsuite.macromolecule.look import display as displays
from chemsuite.macromolecule.structure import edit as edits
from chemsuite.macromolecule.structure import parts, store
from chemsuite.macromolecule.structure.model import AROMATIC, LIGAND, Structure
from chemsuite.macromolecule.structure.select import Mask, SelectionError, select
from chemsuite.molview.measure import describe

from . import focus as focusing
from . import inspected, residue_groups, solvent, surfaces
from .events import Event
from .groups import Groups

KIND = "protein"
#: an asset's meta key naming the protein it was made from (a prepared or minimised copy)
DERIVED_FROM = "derived_from"
SET = "set"
ADD = "add"
TOGGLE = "toggle"
REMOVE = "remove"
Point = tuple[str, int]  # a protein id and an atom uid
#: in expressions, ``$selection`` is what is selected now
SELECTION = "selection"
ATOM_LABEL = "atom"
RESIDUE_LABEL = "residue"
#: how a bond's order reads in the history (Edit ▸ Undo) and the Editor pane
ORDER_NAMES = {1: "single", 2: "double", 3: "triple", AROMATIC: "aromatic"}


structure_of = store.as_structure  # an asset's structure, decoding stored bytes


#: the event names, as the Qt signals that mirror them are named
EVENTS = (
    "proteinsChanged",
    "sceneChanged",
    "lookChanged",
    "selectionChanged",
    "hovered",
    "focusChanged",
    "measurementsChanged",
    "labelsChanged",
    "edited",
)


class WorkbenchSession:
    def __init__(
        self,
        store: AssetHost,
        *,
        deferred: bool = False,
        relabel: Callable[[str, Mapping[str, str]], Sequence[object]] | None = None,
        count_named: Callable[[str, Collection[str]], int] | None = None,
    ) -> None:
        self.store = store
        self.proteinsChanged = Event()
        self.sceneChanged = Event()
        self.lookChanged = Event()
        self.selectionChanged = Event()
        self.hovered = Event()  # (protein id, atom index), or ("", -1)
        self.focusChanged = Event()
        self.measurementsChanged = Event()
        self.labelsChanged = Event()
        self.edited = Event()  # a protein's structure was replaced
        #: slow parts are built in the background (by :attr:`schedule`) rather than at once
        self.deferred = deferred
        #: starts the builds the shown displays wait for (the viewer's, while it is open)
        self.schedule: Callable[[Sequence[displays.Display]], None] | None = None
        #: counts changes worth saving (see the module docstring)
        self.revision = 0
        #: the host's LinkedRow.relabel and .naming, when a table document hosts the session
        self.relabel_rows = relabel
        self.count_named = count_named
        self.displays: list[displays.Display] = []
        self.named: dict[str, dict[str, list[int]]] = {}
        self.groups = Groups()  # the proteins list's groups (see .groups)
        self.focused: Point | None = None  # the focused ligand: one of its atoms
        self.focus_area: dict[str, list[int]] = {}  # or other atoms' uids, by protein
        self.pose: displays.Display | None = None  # a row's own pose, in its protein
        self.pose_row: int | None = None  # that row
        self.pose_smiles = ""  # the pose's SMILES, read only while there is a pose
        self._posed_in = None  # the protein's structure the pose was placed in
        self._pose_atoms: np.ndarray | None = None  # the pose's own atoms in its display
        self.inspection = inspected.Inspection()  # a report line's residue, looked at
        self.solvation = solvent.Solvation()  # a simulation's box and solvent, over its protein
        self.measurements: list[tuple[Point, ...]] = []
        self.measuring = 0  # how many atoms the next measurement takes (0: not measuring)
        self.surfaces = surfaces.Surfaces()  # kept over the proteins, any number each
        self.surfaces.changed.connect(lambda _key: self.touched())
        self.residue_groups = residue_groups.ResidueGroups()  # the user's, of any protein
        self.residue_groups.changed.connect(lambda _key: self.touched())
        #: what is labelled, in order: (protein, atom uid, ATOM_LABEL or RESIDUE_LABEL); a
        #: residue's label is kept on its first atom
        self.labels: dict[tuple[str, int, str], None] = {}
        self.picked: list[Point] = []
        self._scene: displays.Scene | None = None
        self._pending: dict[str, dict] = {}  # saved display state for proteins not loaded yet
        self._shown_assets: dict[str, Asset] = {}  # the asset each display was made from
        self._unsubscribe = store.subscribe_assets(self._on_assets_changed)
        self.reload()

    def close(self) -> None:
        """Stop following the host's assets (the document is closing)."""
        self._unsubscribe()
        self.schedule = None

    def touched(self) -> None:
        """Something worth saving changed."""
        self.revision += 1

    # proteins
    def reload(self) -> None:
        """Match the displays to the document's proteins, keeping how existing ones look."""
        assets = [a for a in self.store.assets.values() if a.kind == KIND]
        old = {d.id: d for d in self.displays}
        new: list[displays.Display] = []
        replaced = False
        for asset in assets:
            current = old.get(asset.id)
            was = self._shown_assets.get(asset.id)
            same = (was is not None and was.payload is asset.payload) or (
                current is not None and current.structure is asset.payload
            )  # assets are immutable: the same payload (renamed, parts left out) needs no new one
            if current is not None and same:
                current.name = asset.name
                _leave_out(current, parts.excluded(asset.meta, current.structure))
                new.append(current)
                continue
            structure = structure_of(asset.payload)
            shown = displays.Display(asset.id, asset.name, structure, deferred=self.deferred)
            state = self._pending.pop(asset.id, None)
            if state is not None:
                shown.set_state(state)
                surfaces.adopt(self.surfaces, shown, state)
            elif current is not None:
                shown.carry(current)  # replaced (an edit, or its undo): atoms keep their look
                replaced = True
            elif old:  # a new protein: the interaction types drawn are the menu's, for all
                shown.hidden_kinds = next(iter(old.values())).hidden_kinds
            _leave_out(shown, parts.excluded(asset.meta, structure))
            new.append(shown)
        self._swap_sources(old, new, assets)
        here = {asset.id for asset in assets}
        for gone in old.values():  # removed: kept, so an undo brings it back looking the same
            if gone.id not in here:
                self._pending[gone.id] = gone.state()
        self.displays = new
        self._shown_assets = {asset.id: asset for asset in assets}
        if self.focused is not None and self.display(self.focused[0]) is None:
            self.focused = None  # its protein was removed
        self.focus_area = {p: uids for p, uids in self.focus_area.items() if self.display(p)}
        if self.pose is not None:
            protein = self.display(self.pose.name)
            if protein is None or protein.structure is not self._posed_in:
                self.pose = self.pose_row = None
        self._scene = None
        self.proteinsChanged.emit()
        self.sceneChanged.emit()
        if replaced:
            self.edited.emit()

    def _swap_sources(
        self,
        old: Mapping[str, displays.Display],
        new: Sequence[displays.Display],
        assets: Sequence[Asset],
    ) -> None:
        """A protein made from another (a prepared or minimised copy) shows in its place: the
        source is hidden when the copy appears, and shown again when the copy goes (undone).
        Visibility is not part of the document's undo, so it follows here, both ways."""
        now = {d.id: d for d in new}
        for asset in assets:  # (none when the document opens: each keeps how it was saved)
            source = now.get(str(asset.meta.get(DERIVED_FROM, "")))
            if old and asset.id not in old and source is not None:
                source.visible = False
                self.groups.follow(source.id, asset.id)
                if not self.residue_groups.of(asset.id):  # one brought back has its own
                    self.residue_groups.follow(source.id, asset.id, colored=False)
        for gone, asset in self._shown_assets.items():
            was = old.get(gone)
            if gone in now or was is None or not was.visible:
                continue
            source, seen = str(asset.meta.get(DERIVED_FROM, "")), {gone}
            while source not in now and source in self._shown_assets and source not in seen:
                seen.add(source)  # a copy of a copy, both gone: back to what is left
                source = str(self._shown_assets[source].meta.get(DERIVED_FROM, ""))
            if source in now:
                now[source].visible = True

    def _on_assets_changed(self, _ids: tuple[str, ...]) -> None:
        self.reload()

    def display(self, protein: str) -> displays.Display | None:
        return next((d for d in self.displays if d.id == protein), None)

    def shown(self, id: str) -> displays.Display | None:
        """The protein's display, or the pose's (for hovering and measuring)."""
        if self.pose is not None and id == self.pose.id:
            return self.pose
        return self.display(id)

    def all_displays(self) -> list[displays.Display]:
        """The proteins' displays, the pose's, an inspected residue's ghost and the solvent
        shown of a simulation."""
        pose = [self.pose] if self.pose is not None else []
        return (self.displays + pose + self.inspection.drawn(self.displays)
                + self.solvation.drawn(self.displays))  # fmt: skip

    def set_visible(self, protein: str, visible: bool) -> None:
        self.set_visible_many([protein], visible)

    def set_visible_many(self, proteins: Sequence[str], visible: bool) -> None:
        """Show or hide *proteins*, telling the listeners once."""
        changed = [d for d in map(self.display, proteins) if d is not None and d.visible != visible]
        for shown in changed:
            shown.visible = visible
        if changed:
            self.touched()
            self._scene = None
            self.proteinsChanged.emit()
            self.sceneChanged.emit()

    # the scene the view draws
    @property
    def scene(self) -> displays.Scene:
        if self._scene is None:
            if self.pose is not None:
                protein = self.display(self.pose.name)
                self.pose.visible = protein is not None and protein.visible
            self._scene = displays.compose(self.all_displays())
            if self.schedule is not None:
                self.schedule(self._scene.displays)
        return self._scene

    def built(self) -> None:
        """A part built in the background arrived: draw it."""
        self._scene = None
        self.sceneChanged.emit()

    def _changed(self, rebuilt: bool) -> None:
        if rebuilt or self._scene is None:
            self._scene = None
            self.sceneChanged.emit()
        else:
            self._scene = displays.relook(self._scene)
            self.lookChanged.emit()

    # selection
    def selection(self) -> dict[str, Mask]:
        return {d.id: d.selected for d in self.displays}

    def selected_count(self) -> int:
        return int(sum(d.selected.sum() for d in self.displays if d.visible))

    def select(self, masks: Mapping[str, Mask], mode: str = SET) -> None:
        """Change the selection: ``masks`` per protein id (proteins left out count as
        nothing)."""
        for shown in self.displays:
            mask = masks.get(shown.id)
            mask = np.zeros(shown.structure.n_atoms, bool) if mask is None else mask
            if mode == SET:
                shown.selected = mask.copy()
            elif mode == ADD:
                shown.selected = shown.selected | mask
            elif mode == REMOVE:
                shown.selected = shown.selected & ~mask
            elif mode == TOGGLE:
                shown.selected = shown.selected ^ mask
        self._changed(rebuilt=False)
        self.selectionChanged.emit()

    def clear_selection(self) -> None:
        self.select({}, SET)

    def evaluate(self, text: str, protein: str | None = None) -> dict[str, Mask]:
        """What ``text`` selects in each visible protein, or in ``protein`` only (raises
        SelectionError)."""
        out = {}
        for shown in self.displays:
            if shown.visible and protein in (None, shown.id):
                named = self._named_masks(shown)
                s, model = shown.positioned()  # a run playing: the frame shown
                out[shown.id] = select(s, text, named=named, model=model) & shown.active
        return out

    def select_text(self, text: str, mode: str = SET, protein: str | None = None) -> int:
        """Select what ``text`` selects (in ``protein`` only, if given); returns how many
        atoms. Raises SelectionError."""
        masks = self.evaluate(text, protein)
        self.select(masks, mode)
        return int(sum(m.sum() for m in masks.values()))

    def save_selection(self, name: str) -> None:
        if not name.isidentifier():
            raise SelectionError(f"'{name}' is not a name (letters, digits and _)", 0)
        if name == SELECTION:
            raise SelectionError(f"'{name}' is taken: $selection is what is selected now", 0)
        self.named[name] = {
            d.id: d.structure.uid[d.selected].tolist() for d in self.displays if d.selected.any()
        }
        self.touched()

    def _named_masks(self, shown: displays.Display) -> dict[str, Mask]:
        out = {}
        for name, by_protein in self.named.items():
            mask = np.zeros(shown.structure.n_atoms, bool)
            indices = shown.structure.indices(np.array(by_protein.get(shown.id, []), np.int64))
            mask[indices[indices >= 0]] = True
            out[name] = mask
        out[SELECTION] = shown.selected.copy()
        return out

    # editing: each edit is one step of the document's history
    def edit(
        self, label: str, structures: Mapping[str, Structure], extra_ops: Sequence = ()
    ) -> None:
        """Replace proteins' structures (by protein id) in one undoable step, with
        *extra_ops* (rows renamed with a ligand)."""
        ops = []
        for protein, structure in structures.items():
            asset = self.store.assets.get(protein)
            shown = self.display(protein)
            if asset is not None and shown is not None and structure is not shown.structure:
                ops.append(PutAsset(protein, asset, replace(asset, payload=structure)))
        if ops:
            self.store.edit(label, [*ops, *extra_ops])

    def _chosen(self) -> list[displays.Display]:
        return [d for d in self.displays if d.visible and d.selected.any()]

    def delete_selected(self) -> int:
        """Delete the selected atoms (each with its other locations); how many went. Raises
        EditError."""
        chosen = self._chosen()
        made = {d.id: edits.delete(d.structure, d.selected) for d in chosen}
        count = sum(d.structure.n_atoms - made[d.id].n_atoms for d in chosen)
        where = f" from {chosen[0].name}" if len(chosen) == 1 else ""
        self.edit(f"Delete {_atoms(count)}{where}", made)
        return count

    def set_element(self, symbol: str) -> None:
        """Make the selected atoms *symbol*. Raises EditError."""
        chosen = self._chosen()
        made = {d.id: edits.set_element(d.structure, d.selected, symbol) for d in chosen}
        count = sum(int(d.selected.sum()) for d in chosen)
        self.edit(f"Make {_atoms(count)} {symbol.strip().capitalize()}", made)

    def set_charge(self, charge: int) -> None:
        """Give the selected atoms the formal charge *charge*. Raises EditError."""
        chosen = self._chosen()
        made = {d.id: edits.set_charge(d.structure, d.selected, charge) for d in chosen}
        count = sum(int(d.selected.sum()) for d in chosen)
        self.edit(f"Set the charge of {_atoms(count)} to {charge:+d}", made)

    def set_bond_order(self, protein: str, bond: tuple[int, int], order: int) -> None:
        """Make the bond between two atoms of *protein* single, double, triple or aromatic.
        Raises EditError."""
        shown = self.display(protein)
        if shown is None:
            raise edits.EditError("That structure is not in the viewer")
        made = edits.set_order(shown.structure, bond, order)
        a, b = (shown.structure.atom_label(int(x)) for x in bond)
        self.edit(f"Make {a}–{b} {ORDER_NAMES[order]}", {protein: made})

    def place_group(self, protein: str, atom: int, name: str) -> None:
        """Put group *name* in place of *atom* of *protein*. Raises EditError."""
        shown = self.display(protein)
        if shown is None:
            raise edits.EditError("That structure is not in the viewer")
        from chemsuite.macromolecule.structure import groups as group_edits

        where = shown.structure.atom_label(int(atom))
        made = group_edits.place(shown.structure, atom, name, model=shown.model)
        self.edit(f"Place {name.lower()} on {where}", {protein: made})

    def selected_atom(self) -> tuple[displays.Display, int] | None:
        """The protein and the one atom selected in it (None when the selection is not a
        single atom of one protein)."""
        chosen = self._chosen()
        if len(chosen) != 1:
            return None
        shown = chosen[0]
        found = np.flatnonzero(shown.selected)
        return (shown, int(found[0])) if len(found) == 1 else None

    def selected_bond(self) -> tuple[displays.Display, tuple[int, int], int] | None:
        """The protein, the two selected atoms and their bond's order, when exactly two atoms
        of one protein are selected and they are bonded (None otherwise)."""
        chosen = self._chosen()
        if len(chosen) != 1:
            return None
        shown = chosen[0]
        found = np.flatnonzero(shown.selected)
        if len(found) != 2:
            return None
        s = shown.structure
        low, high = int(found[0]), int(found[1])
        where = np.flatnonzero((s.bonds[:, 0] == low) & (s.bonds[:, 1] == high))
        if not len(where):
            return None
        return shown, (low, high), int(s.order[where[0]])

    def selected_residues(self) -> tuple[displays.Display, np.ndarray] | None:
        """The protein holding the whole selection, and the residues selected in it (None when
        nothing is selected, or more than one protein is)."""
        chosen = self._chosen()
        if len(chosen) != 1:
            return None
        shown = chosen[0]
        return shown, np.unique(shown.structure.residue_of[shown.selected])

    def selected_chain(self) -> tuple[displays.Display, int] | None:
        """The protein and chain holding the whole selection, if it is in one chain."""
        found = self.selected_residues()
        if found is None:
            return None
        shown, residues = found
        chains = np.unique(shown.structure.chain_of[residues])
        return (shown, int(chains[0])) if len(chains) == 1 else None

    def rename_residues(self, protein: str, residues: np.ndarray, name: str) -> None:
        """Raises EditError."""
        shown = self._shown_or_raise(protein)
        made = edits.rename_residues(shown.structure, residues, name)
        if len(residues) == 1:
            what = shown.structure.residue_label(int(residues[0]))
        else:
            what = f"{len(residues)} residues"
        self._relabelled(shown, made, residues, f"Rename {what} to {name.strip().upper()}")

    def rename_chain(self, protein: str, chain: int, name: str) -> None:
        """Raises EditError."""
        shown = self._shown_or_raise(protein)
        made = edits.rename_chain(shown.structure, chain, name)
        span = shown.structure.residues_of(chain)
        residues = np.arange(span.start, span.stop)
        old = shown.structure.chain_name[chain]
        self._relabelled(shown, made, residues, f"Rename chain {old} to {name.strip()}")

    def renumber(self, protein: str, residues: np.ndarray, first: int) -> None:
        """Raises EditError."""
        shown = self._shown_or_raise(protein)
        made = edits.renumber(shown.structure, residues, first)
        label = f"Renumber {len(residues)} residue(s) from {first}"
        self._relabelled(shown, made, residues, label)

    def rows_naming(self, protein: str, atoms: np.ndarray) -> int:
        """How many table rows name a residue these atoms of *protein* belong to (0 without a
        host that links rows)."""
        shown = self.display(protein)
        if self.count_named is None or shown is None or not atoms.any():
            return 0
        s = shown.structure
        labels = {s.residue_label(int(r)) for r in np.unique(s.residue_of[atoms])}
        return self.count_named(protein, labels)

    def _shown_or_raise(self, protein: str) -> displays.Display:
        shown = self.display(protein)
        if shown is None:
            raise edits.EditError(f"There is no protein {protein}")
        return shown

    def _relabelled(self, shown, made: Structure, residues, label: str) -> None:
        """Apply *made*, with the linked rows' ligand labels following the residues."""
        before = shown.structure
        labels = {before.residue_label(int(r)): made.residue_label(int(r)) for r in residues}
        labels = {old: new for old, new in labels.items() if old != new}
        extra = self.relabel_rows(shown.id, labels) if self.relabel_rows and labels else ()
        self.edit(label, {shown.id: made}, extra)

    # changing how the selection is shown
    def _each_selected(self):
        for shown in self.displays:
            if shown.visible and shown.selected.any():
                yield shown, shown.selected

    def show_as(self, style: int) -> None:
        for shown, mask in self._each_selected():
            shown.show(mask, style)
        self.touched()
        self._changed(rebuilt=True)

    def show_cartoon(self, on: bool) -> None:
        for shown, mask in self._each_selected():
            shown.show_cartoon(mask, on)
        self.touched()
        self._changed(rebuilt=True)

    def show_surface(self, on: bool) -> None:
        """Make a surface of the selected atoms of each protein, or hide those over them."""
        if on:
            surfaces.of_selection(self)
        else:
            surfaces.hide_selected(self)

    def colour_by(self, scheme: str, everything: bool = False) -> None:
        for shown in self.displays:
            if everything:
                shown.colour_by(scheme)
            elif shown.visible and shown.selected.any():
                shown.colour_by(scheme, shown.selected)
        self.touched()
        self._changed(rebuilt=False)

    def colour(self, rgb: tuple[float, float, float]) -> None:
        for shown, mask in self._each_selected():
            shown.colour(mask, rgb)
        self.touched()
        self._changed(rebuilt=False)

    def paint(self, protein: str, atoms: np.ndarray, rgb: np.ndarray) -> None:
        """Color *protein*'s *atoms* (indices) each its own row of *rgb* (k, 3, 0–1), in one
        change; the selection is left as it is."""
        shown = self._shown_or_raise(protein)
        shown.colour(np.asarray(atoms, np.int64), np.asarray(rgb, np.float32))
        self.touched()
        self._changed(rebuilt=False)

    def paint_ribbon(self, protein: str, residues: np.ndarray, rgb: int | np.ndarray) -> None:
        """Give the ribbon of *protein*'s *residues* its own color (0xRRGGBB, one for all or one
        each; -1: its atoms' again); the atoms keep theirs."""
        self._shown_or_raise(protein).ribbon[residues] = rgb
        self.touched()
        self._changed(rebuilt=False)

    @property
    def hydrogens(self) -> str:
        """Which hydrogens are drawn (all, polar, none), as the first protein has it."""
        return self.displays[0].hydrogens if self.displays else displays.POLAR_H

    def show_hydrogens(self, which: str) -> None:
        for shown in self.displays:
            shown.show_hydrogens(which)
        self.touched()
        self._changed(rebuilt=True)

    def choose_altloc(self, protein: str, residue: int, letter: str) -> None:
        shown = self.display(protein)
        if shown is not None:
            shown.choose_altloc(residue, letter)
            self.touched()
            self._changed(rebuilt=True)

    def set_model(self, protein: str, model: int) -> None:
        """Show another of the protein's models (NMR models; a run's frames are
        :mod:`.played`'s)."""
        shown = self.display(protein)
        if shown is not None and shown.set_model(model):
            if self.pose is not None and self.pose.name == protein:
                self.pose.set_model(model)
            self.touched()
            self._changed(rebuilt=True)

    # interactions
    @property
    def interactions_shown(self) -> bool:
        return any(d.query.any() for d in self.displays)

    def show_interactions(self, on: bool = True) -> None:
        """Show the interactions of the selection, or of every ligand when nothing is
        selected; ``on=False`` hides them."""
        selected = self.selected_count() > 0
        for shown in self.displays:
            if not on or not shown.visible:
                shown.show_interactions(None)
            elif selected:
                shown.show_interactions(shown.selected if shown.selected.any() else None)
            else:
                s = shown.structure
                shown.show_interactions(s.res_kind[s.residue_of] == LIGAND)
        self.touched()
        self._changed(rebuilt=True)

    def interaction_kind_shown(self, kind: int) -> bool:
        return not any(kind in d.hidden_kinds for d in self.displays)

    def show_interaction_kind(self, kind: int, on: bool) -> None:
        """Draw this kind of interaction (:mod:`..chem.interactions`), or leave it out."""
        for shown in self.displays:
            shown.hidden_kinds = shown.hidden_kinds - {kind} if on else shown.hidden_kinds | {kind}
        self.touched()
        self._changed(rebuilt=True)

    @property
    def interaction_strength_shown(self) -> bool:
        return any(d.show_strength for d in self.displays)

    def show_interaction_strength(self, on: bool) -> None:
        """Put a collar on each interaction line as long as its strength, or take them off."""
        for shown in self.displays:
            shown.show_strength = on
        self.touched()
        self._changed(rebuilt=True)

    def interactions_of(self, protein: str, atom: int) -> list[str]:
        """The shown interactions this atom takes part in, in words."""
        from chemsuite.macromolecule.chem.interactions import describe as say

        shown = self.shown(protein)
        if shown is None or shown not in self.scene.displays:
            return []
        found = self.scene.interactions[self.scene.displays.index(shown)]
        rows = np.flatnonzero((found.a == atom) | (found.b == atom))
        return [say(shown.structure, found, int(k)) for k in rows]

    # focus
    def ligands(self) -> list[tuple[str, int]]:
        """(protein id, residue) of every ligand in the visible proteins."""
        return [(d.id, int(r)) for d in self.displays if d.visible
                for r in np.flatnonzero(d.structure.res_kind == LIGAND)]  # fmt: skip

    def focus(self, protein: str, residue: int, restyle: bool = True) -> None:
        """Show this ligand in its pocket (:func:`.focus.on_ligand`)."""
        focusing.on_ligand(self, protein, residue, restyle)

    def show_pose(self, protein: str, mol, oid: int | None = None, sidechains: str = "") -> bool:
        """Show a docked pose in its pocket (:func:`.focus.on_pose`); ``sidechains`` is where a
        flexible run turned the side chains it was allowed to."""
        return focusing.on_pose(self, protein, mol, oid, sidechains)

    @property
    def has_focus(self) -> bool:
        return self.focused is not None or self.pose is not None or bool(self.focus_area)

    def focused_protein(self) -> str | None:
        """The protein whose ligand, or other atoms, are focused."""
        return self.focused[0] if self.focused is not None else next(iter(self.focus_area), None)

    def focused_ligand(self) -> tuple[displays.Display, np.ndarray] | None:
        """The focused ligand's display and its atoms there; for a pose, the pose's display and
        the pose's own atoms."""
        if self.pose is not None:
            if not self.pose.visible or self._pose_atoms is None:
                return None
            return self.pose, self._pose_atoms
        found = self.focused_residue()
        if found is None:
            return None
        shown = self.display(found[0])
        if shown is None or not shown.visible:
            return None
        s = shown.structure
        return shown, (s.residue_of == found[1]) & shown.active

    def focused_residue(self) -> tuple[str, int] | None:
        if self.focused is None:
            return None
        shown = self.display(self.focused[0])
        index = -1 if shown is None else int(shown.structure.indices(
            np.array([self.focused[1]]))[0])  # fmt: skip
        if index < 0:
            return None
        return shown.id, int(shown.structure.residue_of[index])

    def clear_focus(self) -> None:
        if not self.has_focus:
            return
        self.focused, self.focus_area = None, {}
        self.pose = self.pose_row = None
        for shown in self.displays:
            shown.ghost = np.zeros(shown.structure.n_atoms, bool)
        self.touched()
        self._changed(rebuilt=True)
        self.focusChanged.emit()

    # labels
    def label(self, kind: str, masks: Mapping[str, Mask] | None = None) -> None:
        """Label the selected residues (``RESIDUE_LABEL``) or atoms (``ATOM_LABEL``), or those
        of ``masks`` (atoms per protein)."""
        masks = self.selection() if masks is None else masks
        for shown in self.displays:
            mask = masks.get(shown.id)
            if mask is None or not mask.any():
                continue
            s = shown.structure
            if kind == RESIDUE_LABEL:
                atoms = s.res_start[:-1][np.unique(s.residue_of[mask])]
            else:
                atoms = np.flatnonzero(mask)
            for uid in s.uid[atoms].tolist():
                self.labels[(shown.id, int(uid), kind)] = None
        self.touched()
        self.labelsChanged.emit()

    def clear_labels(self) -> None:
        self.labels = {}
        self.touched()
        self.labelsChanged.emit()

    def labelled(self) -> tuple[np.ndarray, list[str]]:
        """Where each label goes that can be drawn, and its text: on a residue's CA (or the
        middle of its atoms) and an atom itself; none on a protein hidden, an atom faded by
        Focus or a residue not drawn at all."""
        scene = self.scene
        drawn = np.zeros(int(scene.atom_offsets[-1]), bool)
        drawn[scene.geometry.atoms] = True
        drawn[scene.pick_atoms] = True  # a cartoon's residues, through their trace atoms
        positions, texts = [], []
        for protein, uid, kind in self.labels:
            shown = self.display(protein)
            if shown is None or shown not in scene.displays:
                continue
            s = shown.structure
            index = int(s.indices(np.array([uid]))[0])
            if index < 0 or shown.ghost[index]:
                continue
            offset = int(scene.global_atoms(shown, np.zeros(1, np.int64))[0])
            if kind == RESIDUE_LABEL:
                residue = int(s.residue_of[index])
                span = s.atoms_of(residue)
                atoms = np.arange(span.start, span.stop)[shown.active[span]]
                if not len(atoms) or not drawn[atoms + offset].any():
                    continue
                ca = atoms[s.name[atoms] == "CA"]
                where = shown.xyz[ca[0]] if len(ca) else shown.xyz[atoms].mean(axis=0)
                text = f"{s.res_name[residue]} {s.res_seq[residue]}{s.icode[residue]}"
            else:
                if not drawn[index + offset]:
                    continue
                where, text = shown.xyz[index], str(s.name[index])
            positions.append(where)
            texts.append(text)
        return np.array(positions, np.float32).reshape(-1, 3), texts

    # measurements
    def measure(self, atoms: int) -> None:
        """Measure between the next ``atoms`` atoms picked (2 distance, 3 angle, 4 dihedral;
        0 stops)."""
        self.measuring = atoms if atoms in (2, 3, 4) else 0
        self.picked = []
        self.measurementsChanged.emit()

    def pick(self, atom: int) -> bool:
        """Add scene ``atom`` to the measurement being made; False when not measuring."""
        if not self.measuring:
            return False
        found = self.scene.locate(atom)
        if found is None or self.solvation.holds(found[0]):  # added water is not measured
            return True
        shown, index = found
        point = (shown.id, int(shown.structure.uid[index]))
        if point in self.picked:
            self.picked.remove(point)
        else:
            self.picked.append(point)
        if len(self.picked) == self.measuring:
            self.measurements.append(tuple(self.picked))
            self.picked = []
            self.touched()
        self.measurementsChanged.emit()
        return True

    def clear_measurements(self) -> None:
        self.measurements = []
        self.picked = []
        self.touched()
        self.measurementsChanged.emit()

    def where(self, point: Point) -> tuple[int, np.ndarray] | None:
        """A point's scene atom and position, or None when it is not drawn."""
        shown = self.shown(point[0])
        scene = self.scene
        if shown is None or shown not in scene.displays:
            return None
        index = int(shown.structure.indices(np.array([point[1]]))[0])
        if index < 0:
            return None
        return int(scene.global_atoms(shown, np.array([index]))[0]), shown.xyz[index]

    def measured(self) -> list[tuple[list[np.ndarray], str]]:
        """Each measurement whose atoms are all drawn: its positions and value in words."""
        out = []
        for points in self.measurements:
            places = [self.where(p) for p in points]
            if all(p is not None for p in places):
                xyz = [p[1] for p in places]
                out.append((xyz, describe(xyz)))
        return out

    # hover, from the view or the sequence
    def hover(self, atom: int) -> None:
        """``atom`` is an index into the scene (-1: nothing)."""
        found = self.scene.locate(atom)
        if found is None:
            self.hovered.emit("", -1)
        else:
            self.hovered.emit(found[0].id, found[1])

    # saving
    def state(self) -> dict:
        return {
            "proteins": {d.id: d.state() for d in self.displays},
            "named": self.named,
            "groups": self.groups.state(),
            "focused": list(self.focused) if self.focused else None,
            "focus_area": self.focus_area,
            "measurements": [[list(p) for p in m] for m in self.measurements],
            "surfaces": self.surfaces.to_json({d.id for d in self.displays}),
            "residue_groups": self.residue_groups.to_json({d.id for d in self.displays}),
            "labels": [list(label) for label in self.labels],
        }

    def set_state(self, state: Mapping) -> None:
        saved = dict(state.get("proteins", {}))
        self.named = {
            str(name): {str(p): [int(u) for u in uids] for p, uids in dict(proteins).items()}
            for name, proteins in dict(state.get("named", {})).items()
        }
        self.groups = Groups(state.get("groups"))
        self.surfaces.forget_all()
        self.surfaces.load(state.get("surfaces"))
        self.residue_groups.forget_all()
        self.residue_groups.load(state.get("residue_groups"))
        self._take_looks(saved)
        self._pending = saved
        self.measurements = _points(state.get("measurements"))
        self.labels = dict.fromkeys(_labels(state.get("labels")))
        self.labelsChanged.emit()
        focused = _points([[state.get("focused")]])
        self.focused = focused[0][0] if focused else None
        if self.focused is not None:
            place = self.focused_residue()
            if place is not None:
                self.focus(*place, restyle=False)
                surfaces.adopt_pocket(self, state)
        self.focus_area = {}
        focusing.on_atoms(self, focusing.saved_area(self, state.get("focus_area")), restyle=False)
        self._scene = None
        self.proteinsChanged.emit()
        self.sceneChanged.emit()

    def _take_looks(self, saved: dict[str, dict]) -> None:
        """Give each protein here its *saved* look, taken out of it."""
        for shown in self.displays:
            if shown.id in saved:
                look = saved.pop(shown.id)
                shown.set_state(look)
                surfaces.adopt(self.surfaces, shown, look)

    # a session file opened beside what is here, or the workspace emptied
    def merge_state(self, state: Mapping) -> None:
        """Add a saved state (a session file's, its structures added already under ids free
        here) to this one: the looks, named selections (a name taken gets _2, _3…),
        measurements and labels. The focus stays as it is."""
        saved = dict(state.get("proteins", {}))
        self.surfaces.take(state.get("surfaces"), saved)
        self.residue_groups.take(state.get("residue_groups"), saved)
        self._take_looks(saved)
        self._pending.update(saved)
        for name, proteins in dict(state.get("named", {})).items():
            new, n = str(name), 2
            while new in self.named:
                new, n = f"{name}_{n}", n + 1
            self.named[new] = {str(p): [int(u) for u in uids] for p, uids in dict(proteins).items()}
        self.groups.merge(state.get("groups"))
        self.measurements += _points(state.get("measurements"))
        self.labels.update(dict.fromkeys(_labels(state.get("labels"))))
        self.touched()
        self._scene = None
        self.labelsChanged.emit()
        self.measurementsChanged.emit()
        self.proteinsChanged.emit()
        self.sceneChanged.emit()

    def clear_all(self) -> None:
        """Forget the focus, named selections, groups, labels and measurements (Clear
        Session)."""
        self.clear_focus()
        self.named = {}
        self.groups = Groups()
        residue_groups.clear(self)
        self._pending = {}
        self.clear_labels()
        self.clear_measurements()

    def copy_look(self, source: str, copy: str) -> None:
        """The structure *copy*, about to be added, starts looking as *source* does, in
        *source*'s group."""
        self.groups.follow(source, copy)
        shown = self.display(source)
        if shown is not None:
            self._pending[copy] = shown.state()
            self.surfaces.follow(source, copy)
            self.residue_groups.follow(source, copy)


def _leave_out(shown: displays.Display, excluded: np.ndarray) -> None:
    """Leave *excluded* out of calculations. A display from a document or session file written
    before parts had their own eyes is also hidden there, so it opens as it was saved: leaving
    a part out hid it then."""
    shown.set_excluded(excluded)
    if not shown.hidden_saved:
        shown.hidden_saved = True
        shown.set_hidden(excluded)


def _labels(data) -> list[tuple[str, int, str]]:
    """Labels from saved state: [structure id, atom uid, kind]; bad entries are dropped."""
    return [
        (str(item[0]), item[1], item[2])
        for item in (data if isinstance(data, list) else [])
        if isinstance(item, list) and len(item) == 3 and isinstance(item[1], int)
        and item[2] in (ATOM_LABEL, RESIDUE_LABEL)
    ]  # fmt: skip


def _atoms(count: int) -> str:
    return f"{count} atom" if count == 1 else f"{count} atoms"


def _points(data) -> list[tuple[Point, ...]]:
    """Measurements from saved state: lists of [protein id, uid] pairs; bad entries are
    dropped."""
    out = []
    for item in data if isinstance(data, list) else []:
        if not isinstance(item, list) or not 1 <= len(item) <= 4:
            continue
        points = [(str(p[0]), int(p[1])) for p in item
                  if isinstance(p, list) and len(p) == 2 and isinstance(p[1], int)]  # fmt: skip
        if len(points) == len(item):
            out.append(tuple(points))
    return out
