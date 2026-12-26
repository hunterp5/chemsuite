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

"""The canvas's right-click menus: what can be done to an atom, a bond, a reaction arrow or the
whole drawing."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtGui import QKeySequence

from chemsuite.chem.sketch import edits, sgroups, stereo
from chemsuite.chem.sketch.annotations import CENTER, LEFT, SIZES
from chemsuite.chem.sketch.model import (
    ARROW_TITLES,
    ATTACH_POINTS,
    BOND_QUERIES,
    MAX_RGROUP,
    QUERY_ATOMS,
    RGROUP,
    TOPOLOGY,
    Order,
    Sketch,
    enhanced_text,
    next_enhanced,
    next_rgroup,
    parse_enhanced,
)
from chemsuite.ui.sketcher import object_menu, text_editor

if TYPE_CHECKING:
    from chemsuite.ui.sketcher.canvas import Hit, SketchCanvas


def shortcut(portable: str) -> str:
    """A shortcut as the platform writes it (⇧⌘K on macOS)."""
    return QKeySequence(portable).toString(QKeySequence.SequenceFormat.NativeText)


def build(canvas: SketchCanvas, hit: Hit):
    """The right-click menu for what is under the pointer (an atom, a bond or nothing)."""
    from PySide6.QtWidgets import QMenu

    from chemsuite.chem.sketch import abbrev

    found = canvas.sketch.group_of(hit.id) if hit.kind == "atom" else None
    menu = QMenu(canvas)
    if hit.kind == "atom":
        menu.addAction("Edit Label…", lambda: canvas.edit_label(hit.id))
        if found is None:
            _query_menus(canvas, menu, hit.id)
            _attach_menu(canvas, menu, hit.id)
            _hydrogen_actions(canvas, menu, hit.id)
            _center_menu(canvas, menu, hit.id)
        chosen = hit.id in canvas.selected_atoms
        atoms = canvas.targets(hit.id)
        object_menu.color(canvas, menu, atoms, canvas.selected_bonds if chosen else ())
    if hit.kind == "bond":
        _double_bond_menu(canvas, menu, hit.id)
        _bond_query_menu(canvas, menu, hit.id)
        chosen = hit.id in canvas.selected_bonds
        bonds = canvas.selected_bonds if chosen else {hit.id}
        object_menu.bond_style(canvas, menu, bonds)
        object_menu.color(canvas, menu, canvas.selected_atoms if chosen else (), bonds)
    if hit.kind == "arrow":
        _arrow_menu(canvas, menu, hit.id)
    if canvas.text_at(hit) is not None:
        _text_menu(canvas, menu, hit.id)
    if hit.kind == "atom" and canvas.sketch.atoms[hit.id].mapping:
        menu.addAction(
            "Clear Map Number",
            lambda: canvas.edit("Clear map", lambda ch: edits.set_mapping(ch, [hit.id], 0)),
        )
    if any(a.mapping for a in canvas.sketch.atoms.values()):
        mapped = [aid for aid, a in canvas.sketch.atoms.items() if a.mapping]
        menu.addAction(
            "Clear All Mapping",
            lambda: canvas.edit("Clear mapping", lambda ch: edits.set_mapping(ch, mapped, 0)),
        )
    if hit.kind == "atom":
        _sgroup_actions(canvas, menu, hit.id)
        keep = menu.addAction("Save as Template…", lambda: _save_template(canvas, hit.id))
        keep.setEnabled(canvas.report.valid)
    if found is not None:
        gid, group = found
        if group.expanded:
            menu.addAction(
                f"Contract to {group.label}",
                lambda: canvas.edit("Contract", lambda ch: abbrev.set_expanded(ch, gid, False)),
            )
        else:
            menu.addAction(
                f"Expand {group.label}",
                lambda: canvas.edit("Expand", lambda ch: abbrev.set_expanded(ch, gid, True)),
            )
        menu.addAction(
            f"Remove the {group.label} label (keep the atoms)",
            lambda: canvas.edit("Ungroup", lambda ch: abbrev.ungroup(ch, gid)),
        )
    if not menu.isEmpty():
        menu.addSeparator()
    history = canvas.history
    menu.addAction("Undo", canvas.undo).setEnabled(history.can_undo)
    menu.addAction("Redo", canvas.redo).setEnabled(history.can_redo)
    menu.addSeparator()
    has_atoms = not canvas.sketch.is_empty()
    menu.addAction("Cut", canvas.cut).setEnabled(
        bool(canvas.selected_atoms or canvas.selected_objects)
    )
    menu.addAction("Copy", canvas.copy).setEnabled(has_atoms)
    menu.addAction("Paste", canvas.paste)
    menu.addAction("Select All", canvas.select_all).setEnabled(has_atoms)
    menu.addSeparator()
    _salts_menu(canvas, menu.addMenu("Add Salt or Solvent"))
    menu.addSeparator()
    labels = menu.addAction("Show Stereo Labels (R/S, E/Z)", canvas.toggle_stereo_labels)
    labels.setCheckable(True)
    labels.setChecked(canvas.show_stereo)
    menu.addAction("Show All Hydrogens", lambda: canvas.show_hydrogens(None)).setEnabled(
        any(canvas.report.hydrogens.values())
    )
    menu.addAction("Hide All Hydrogens", lambda: canvas.hide_hydrogens(None)).setEnabled(
        any(a.symbol == "H" for a in canvas.sketch.atoms.values())
    )
    menu.addSeparator()
    what = "Clean Selection" if canvas.selected_atoms else "Clean Structure"
    clean = menu.addAction(f"{what}\t{shortcut('Ctrl+Shift+K')}", canvas.clean)
    clean.setEnabled(has_atoms and canvas.report.valid)
    menu.addAction("Clear", lambda: canvas.set_sketch(Sketch(), "Clear")).setEnabled(has_atoms)
    return menu


def _save_template(canvas: SketchCanvas, atom: int) -> None:
    from chemsuite.ui.sketcher.library import save_template

    save_template(canvas.window(), canvas, atom)


def _text_menu(canvas: SketchCanvas, menu, nid: int) -> None:
    """For the text under the pointer, and the rest of the selection when it is part of it."""
    from dataclasses import replace

    menu.addAction("Edit Text…", lambda: text_editor.open_editor(canvas, (0.0, 0.0), nid))
    chosen = canvas.selected_objects if nid in canvas.selected_objects else {nid}
    notes = {n: canvas.sketch.annotations[n] for n in chosen if n in canvas.sketch.annotations}

    def choices(title: str, options: dict[str, dict]) -> None:
        sub = menu.addMenu(title)
        for name, values in options.items():
            new = {n: replace(note, **values) for n, note in notes.items()}
            act = sub.addAction(
                name,
                lambda v=new, t=title: canvas.edit(
                    t, lambda ch: [ch.set_annotation(n, note) for n, note in v.items()]
                ),
            )
            act.setCheckable(True)
            act.setChecked(new == notes)

    choices("Size", {f"{size:g}": {"size": size} for size in SIZES})
    choices("Alignment", {"Left": {"align": LEFT}, "Center": {"align": CENTER}})
    object_menu.color(
        canvas, menu, canvas.selected_atoms if len(chosen) > 1 else (),
        canvas.selected_bonds if len(chosen) > 1 else (), notes,
    )  # fmt: skip


def _arrow_menu(canvas: SketchCanvas, menu, rid: int) -> None:
    from dataclasses import replace

    arrow = canvas.sketch.arrows[rid]
    kinds = menu.addMenu("Arrow")
    for kind, title in ARROW_TITLES.items():
        action = kinds.addAction(
            title,
            lambda k=kind: canvas.edit(
                "Arrow style", lambda ch: ch.set_arrow(rid, replace(arrow, kind=k))
            ),
        )
        action.setCheckable(True)
        action.setChecked(kind is arrow.kind)
    menu.addAction(
        "Reverse Arrow",
        lambda: canvas.edit(
            "Reverse arrow",
            lambda ch: ch.set_arrow(
                rid, replace(arrow, x0=arrow.x1, y0=arrow.y1, x1=arrow.x0, y1=arrow.y0)
            ),
        ),
    )
    menu.addAction(
        "Delete Arrow", lambda: canvas.edit("Erase", lambda ch: edits.erase(ch, objects=[rid]))
    )


def _sgroup_actions(canvas: SketchCanvas, menu, atom: int) -> None:
    """Remove the polymer brackets or attached data that hold this atom (the atoms stay)."""
    for gid, group in canvas.sketch.sgroups.items():
        if atom in group.atoms:
            menu.addAction(
                f"Remove {sgroups.title(group)}",
                lambda g=gid: canvas.edit("Remove group", lambda ch: ch.set_sgroup(g, None)),
            )


def _salts_menu(canvas: SketchCanvas, menu) -> None:
    from chemsuite.chem.sketch import salts

    for group in salts.GROUPS:
        sub = menu.addMenu(group)
        for entry in salts.TABLE:
            if entry.group == group:
                sub.addAction(entry.title, lambda e=entry: canvas.add_salt(e))


def _hydrogen_actions(canvas: SketchCanvas, menu, atom: int) -> None:
    atoms = canvas.targets(atom)
    implicit = sum(canvas.report.hydrogens.get(a, 0) for a in atoms)
    drawn = sum(len(edits.drawn_hydrogens(canvas.sketch, a)[0]) for a in atoms)
    show = menu.addAction("Show Explicit Hydrogens", lambda: canvas.show_hydrogens(atom))
    show.setEnabled(implicit > 0)
    hide = menu.addAction("Hide Explicit Hydrogens", lambda: canvas.hide_hydrogens(atom))
    hide.setEnabled(drawn > 0)


def _center_menu(canvas: SketchCanvas, menu, atom: int) -> None:
    code = canvas.stereo.atoms.get(atom)
    if code is None and atom not in canvas.stereo.undefined_atoms:
        return
    sub = menu.addMenu("Stereocenter (R/S)")
    for want in ("R", "S"):
        action = sub.addAction(
            want,
            lambda w=want: canvas.set_stereo(
                f"Make {w}", lambda ch: stereo.set_center(ch, atom, w)
            ),
        )
        action.setCheckable(True)
        action.setChecked(code is not None and code.upper() == want)
    sub.addSeparator()
    shown = sub.addAction("Show Label", lambda: canvas.toggle_label("atom", atom))
    shown.setCheckable(True)
    shown.setChecked(code is not None and ("atom", atom) not in canvas.hidden_stereo)
    shown.setEnabled(code is not None)
    enhanced_menu(canvas, menu.addMenu("Enhanced Stereo"), canvas.centers(canvas.targets(atom)))


def popup_enhanced(canvas: SketchCanvas):
    """Alt+E (Ketcher): the Enhanced Stereo menu for the selected stereocenters, or all."""
    from PySide6.QtGui import QCursor
    from PySide6.QtWidgets import QMenu

    atoms = canvas.centers(sorted(canvas.selected_atoms) or sorted(canvas.sketch.atoms))
    if not atoms:
        canvas.notify("Select one or more stereocenters for enhanced stereo.")
        return None
    menu = QMenu(canvas)
    enhanced_menu(canvas, menu, atoms)
    menu.popup(QCursor.pos())
    return menu


def enhanced_menu(canvas: SketchCanvas, menu, atoms: list[int]) -> None:
    """Enhanced stereo for *atoms* (V3000 ABS / AND / OR groups): absolute, "and" (a
    racemic mixture of this and its mirror image) or "or" (one of the two, unknown)."""
    values = {canvas.sketch.atoms[a].enhanced for a in atoms if a in canvas.sketch.atoms}
    current = values.pop() if len(values) == 1 else None

    def setter(value: str, name: str):
        return lambda: canvas.edit(name, lambda ch: edits.set_enhanced(ch, atoms, value))

    plain = menu.addAction("Absolute (as drawn)", setter("", "Enhanced stereo: absolute"))
    plain.setCheckable(True)
    plain.setChecked(current == "")
    tagged = menu.addAction("Absolute, labeled abs", setter("abs", "Enhanced stereo: abs"))
    tagged.setCheckable(True)
    tagged.setChecked(current == "abs")
    for kind, title, meaning in (
        ("and", "AND", "racemic: this and its mirror image"),
        ("or", "OR", "one of this or its mirror image, not known which"),
    ):
        sub = menu.addMenu(f"{title} Group ({meaning})")
        used = sorted(
            {p[1] for a in canvas.sketch.atoms.values()
             if (p := parse_enhanced(a.enhanced)) and p[0] == kind}
        )  # fmt: skip
        for n in used:
            value = f"{kind}{n}"
            action = sub.addAction(enhanced_text(value), setter(value, f"Enhanced stereo: {value}"))
            action.setCheckable(True)
            action.setChecked(current == value)
        new = f"{kind}{next_enhanced(canvas.sketch, kind)}"
        sub.addAction(f"New Group ({enhanced_text(new)})", setter(new, f"Enhanced stereo: {new}"))
    menu.setEnabled(bool(atoms))


def _double_bond_menu(canvas: SketchCanvas, menu, bond: int) -> None:
    code = canvas.stereo.bonds.get(bond)
    unknown = bond in canvas.stereo.unknown_bonds
    if code is None and not unknown and bond not in canvas.stereo.undefined_bonds:
        return
    sub = menu.addMenu("Double Bond (E/Z)")
    for want, text in (("E", "E"), ("Z", "Z"), (stereo.UNKNOWN, "Unknown (crossed bond)")):
        action = sub.addAction(
            text,
            lambda w=want, t=text: canvas.set_stereo(
                "Make E/Z unknown" if w == stereo.UNKNOWN else f"Make {t}",
                lambda ch: stereo.set_double_bond(ch, bond, w),
            ),
        )
        action.setCheckable(True)
        action.setChecked(code == want or (unknown and want == stereo.UNKNOWN))
    sub.addSeparator()
    shown = sub.addAction("Show Label", lambda: canvas.toggle_label("bond", bond))
    shown.setCheckable(True)
    shown.setChecked(code is not None and ("bond", bond) not in canvas.hidden_stereo)
    shown.setEnabled(code is not None)
    if not menu.isEmpty():
        menu.addSeparator()


def _bond_query_menu(canvas: SketchCanvas, menu, bond: int) -> None:
    """Bond Query: CTfile query orders and ring/chain topology, for structure searches."""
    here = canvas.sketch.bonds[bond]
    sub = menu.addMenu("Bond Query")
    for order, text in BOND_QUERIES.items():
        action = sub.addAction(
            text,
            lambda o=order, t=text: canvas.edit(
                f"Bond: {t.lower()}", lambda ch: edits.set_bond_query(ch, bond, o)
            ),
        )
        action.setCheckable(True)
        action.setChecked(here.order is order)
    if here.order.is_query or here.order is Order.AROMATIC:
        sub.addAction(
            "Back to Single",
            lambda: canvas.edit(
                "Bond: single", lambda ch: edits.set_bond_query(ch, bond, Order.SINGLE)
            ),  # fmt: skip
        )
    sub.addSeparator()
    for value, text in TOPOLOGY.items():
        action = sub.addAction(
            text,
            lambda v=value, t=text: canvas.edit(
                f"Bond: {t.lower()}", lambda ch: edits.set_bond_query(ch, bond, topology=v)
            ),
        )
        action.setCheckable(True)
        action.setChecked(here.topology == value)


def _attach_menu(canvas: SketchCanvas, menu, atom: int) -> None:
    """Attachment Point for R-group members (CTfile ``M  APO``)."""
    atoms = canvas.targets(atom)
    now = {canvas.sketch.atoms[a].attach for a in atoms}
    sub = menu.addMenu("Attachment Point")
    for value, text in ATTACH_POINTS.items():
        action = sub.addAction(
            text,
            lambda v=value, t=text: canvas.edit(
                f"Attachment point: {t.lower()}", lambda ch: edits.set_attach(ch, atoms, v)
            ),
        )
        action.setCheckable(True)
        action.setChecked(now == {value})


def _query_menus(canvas: SketchCanvas, menu, atom: int) -> None:
    """R-Group and Query Atom submenus for an atom."""
    here = canvas.sketch.atoms[atom]

    def setter(label: str):
        return lambda: canvas.edit(f"Set {label}", lambda ch: edits.set_element(ch, atom, label))

    rgroups = menu.addMenu("R-Group")
    top = min(next_rgroup(canvas.sketch, skip=atom), MAX_RGROUP)
    for n in range(1, top + 1):
        action = rgroups.addAction(f"R{n}", setter(f"R{n}"))
        action.setCheckable(True)
        action.setChecked(here.symbol == RGROUP and here.rgroup == n)
    queries = menu.addMenu("Query Atom")
    for symbol, meaning in QUERY_ATOMS.items():
        action = queries.addAction(f"{symbol}\t{meaning}", setter(symbol))
        action.setCheckable(True)
        action.setChecked(here.symbol == symbol)
    queries.addSeparator()
    queries.addAction("Atom List…", lambda: canvas.edit_label(atom, "[C,N,O]"))
    if here.is_query:
        queries.addAction("Back to Carbon", setter("C"))
