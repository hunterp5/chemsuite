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

"""The user's own templates: a drawing kept by name and placed as the library's templates are.

They live in one JSON file, each as a molfile and the number of the atom it attaches by. The file
is the user's: an entry that cannot be read is left out here and stays in the file, and a file
that cannot be read at all is set aside before a new one is written.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from rdkit import Chem

from chemsuite.chem.sketch import convert
from chemsuite.chem.sketch.model import Order, Sketch
from chemsuite.chem.sketch.templates import Template

VERSION = 1


class TemplateError(ValueError):
    """Why a drawing cannot be a template."""


@dataclass(frozen=True)
class Entry:
    name: str
    molblock: str
    attach: int  # atom number in the molfile, from 0


# -- from a drawing ---------------------------------------------------------------------------


def _ring_bonds(sketch: Sketch) -> set[int]:
    """Bonds that are in a ring: their ends stay joined without them."""
    out = set()
    for bid, bond in sketch.bonds.items():
        rest = Sketch(atoms=sketch.atoms)
        rest.bonds = {other: b for other, b in sketch.bonds.items() if other != bid}
        if bond.end in rest.fragment(bond.begin):
            out.add(bid)
    return out


def of_drawing(sketch: Sketch, name: str, attach: int | None = None) -> Template:
    """One drawn molecule as a template that attaches by the atom *attach*, or by its first ring
    atom. Raises TemplateError for what a template cannot hold."""
    ids = sorted(sketch.atoms)
    atoms = [sketch.atoms[a] for a in ids]
    if len(ids) < 2 or len(sketch.fragment(ids[0])) < len(ids):
        raise TemplateError("A template is one molecule with at least one bond.")
    if sketch.arrows or sketch.pluses:
        raise TemplateError("A template cannot be a reaction.")
    if sketch.annotations:
        raise TemplateError("A template cannot hold text, arrows, lone pairs or shapes.")
    bonds = [b for _, b in sorted(sketch.bonds.items())]
    if any(a.is_query or a.attach for a in atoms) or any(b.topology for b in bonds):
        raise TemplateError("A template cannot hold query features, R-groups or attachment points.")
    if any(b.order.is_query and b.order is not Order.AROMATIC for b in bonds):
        raise TemplateError("A template cannot hold query bonds.")
    if any(a.enhanced for a in atoms) or sketch.sgroups:
        raise TemplateError("A template cannot hold enhanced stereo groups or brackets.")
    rings = _ring_bonds(sketch)
    numbered = {bid: i for i, bid in enumerate(sorted(sketch.bonds))}
    if attach is None:
        in_rings = {a for bid in rings for a in (sketch.bonds[bid].begin, sketch.bonds[bid].end)}
        attach = min(in_rings) if in_rings else ids[0]
    at = [bid for bid, _ in sorted(sketch.bonds_of(attach))]
    index = {aid: i for i, aid in enumerate(ids)}
    try:
        aromatic = any(a.GetIsAromatic() for a in convert.to_rdkit(sketch).GetAtoms())
    except convert.SketchError as err:
        raise TemplateError(str(err)) from err
    return Template(
        name,
        tuple((a.x, a.y, a.symbol) for a in atoms),
        tuple((index[b.begin], index[b.end], b.order) for b in bonds),
        attach_atom=index[attach],
        attach_bond=numbered[next((bid for bid in at if bid in rings), at[0])],
        aromatic=aromatic,
        states=tuple((a.charge, a.isotope, a.radical) for a in atoms),
        wedges=tuple(b.stereo for b in bonds),
    )


def entry_of(sketch: Sketch, name: str, attach: int | None = None) -> Entry:
    """The drawing as it is kept in the file. Raises TemplateError."""
    made = of_drawing(sketch, name, attach)
    try:
        return Entry(name, convert.to_molblock(sketch), made.attach_atom)
    except convert.SketchError as err:
        raise TemplateError(str(err)) from err


def template(entry: Entry) -> Template:
    """The entry, ready to place. Raises TemplateError when it is not a drawing."""
    mol = Chem.MolFromMolBlock(entry.molblock, removeHs=False)
    if mol is None:
        raise TemplateError("The molfile cannot be read.")
    sketch = convert.from_mol(mol)
    ids = sorted(sketch.atoms)
    if not 0 <= entry.attach < len(ids):
        raise TemplateError("The atom it attaches by is not in it.")
    return of_drawing(sketch, entry.name, ids[entry.attach])


# -- the file ---------------------------------------------------------------------------------


def _entry(item: Any) -> Entry | None:
    """One item of the file; None when it cannot be used."""
    try:
        name, molblock, attach = item["name"], item["molblock"], item["attach"]
    except (KeyError, TypeError, IndexError):
        return None
    if not (isinstance(name, str) and name and isinstance(molblock, str) and type(attach) is int):
        return None
    entry = Entry(name, molblock, attach)
    try:
        template(entry)
    except (TemplateError, ValueError, RuntimeError):
        return None
    return entry


def _items(path: Path) -> list[Any] | None:
    """What the file holds; None when there is a file that cannot be read."""
    try:
        found = json.loads(path.read_text(encoding="utf-8"))
        items = found["templates"]
    except FileNotFoundError:
        return []
    except (ValueError, KeyError, TypeError):
        return None
    return items if isinstance(items, list) else None


def load(path: Path) -> list[Entry]:
    """The templates in the file that can be used, in the order they were saved."""
    try:
        items = _items(path) or []
    except OSError:
        return []
    return [entry for item in items if (entry := _entry(item)) is not None]


def _write(path: Path, items: list[Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fresh = path.with_name(path.name + ".tmp")
    text = json.dumps({"version": VERSION, "templates": items}, indent=1)
    fresh.write_text(text, encoding="utf-8", newline="\n")
    os.replace(fresh, path)


def _named(item: Any, name: str) -> bool:
    return isinstance(item, dict) and item.get("name") == name


def add(path: Path, entry: Entry) -> None:
    """Add a template to the file. Raises OSError when it cannot be written."""
    items = _items(path)
    if items is None:  # someone's templates, or were: not ours to throw away
        os.replace(path, path.with_name(path.name + ".bad"))
        items = []
    kept = {"name": entry.name, "molblock": entry.molblock, "attach": entry.attach}
    _write(path, [*items, kept])


def rename(path: Path, old: str, new: str) -> None:
    items = _items(path)
    if items is not None:
        _write(path, [{**i, "name": new} if _named(i, old) else i for i in items])


def delete(path: Path, name: str) -> None:
    items = _items(path)
    if items is not None:
        _write(path, [i for i in items if not _named(i, name)])
