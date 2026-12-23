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

"""What a document measures in its proteins' MD runs (Trajectory Analysis, MD_ANALYSIS_PLAN).

Each :class:`Measure` belongs to one protein and applies to every run of it: an RMSD, an RMSF,
a distance, angle or dihedral, the contacts between two sets of atoms, a radius of gyration, a
SASA, the secondary structure, the backbone torsions, a ligand's torsions, a PCA, a
cross-correlation matrix, a count of what a selection holds, or the Overview (D4's analysis of
a ligand). Its atoms are :class:`AtomSet`\\ s, each either a selection in the language of
:mod:`chemsuite.apps.viewer.structure.select` (read again on the structure each time the
measure is run, or on every frame when it is *dynamic*, T4c) or atoms named by uid (the
viewer's selection or a measurement, taken when the measure was made), so an edit elsewhere in
the protein leaves it on the same atoms.

They are saved under ``md_measures`` of the protein workspace's state, a list in the order they
were made. Those of proteins that are gone are left out only when the document is saved
(:meth:`MdMeasures.to_json`), so undoing a protein's removal brings them back. The engine that
measures them is :mod:`chemsuite.apps.viewer.simulate.analysis`; the workspace never imports
it.
"""

from __future__ import annotations

import logging
import math
from collections.abc import Collection, Iterator
from dataclasses import dataclass, field, replace
from itertools import count
from typing import Any

from .events import Event

log = logging.getLogger(__name__)

OVERVIEW, RMSD, RMSF = "overview", "rmsd", "rmsf"
DISTANCE, ANGLE, DIHEDRAL = "distance", "angle", "dihedral"
CONTACTS = "contacts"
RG, SASA, SECONDARY = "rg", "sasa", "secondary"
TORSIONS, LIGAND_TORSIONS = "torsions", "ligand_torsions"
PCA, DCCM = "pca", "dccm"
COUNT = "count"
KINDS = (OVERVIEW, RMSD, RMSF, DISTANCE, ANGLE, DIHEDRAL, CONTACTS, RG, SASA, SECONDARY,
         TORSIONS, LIGAND_TORSIONS, PCA, DCCM, COUNT)  # fmt: skip
TITLES = {OVERVIEW: "Overview", RMSD: "RMSD", RMSF: "RMSF", DISTANCE: "Distance",
          ANGLE: "Angle", DIHEDRAL: "Dihedral", CONTACTS: "Contacts",
          RG: "Radius of Gyration", SASA: "SASA", SECONDARY: "Secondary Structure",
          TORSIONS: "Backbone Torsions", LIGAND_TORSIONS: "Ligand Torsions",
          PCA: "PCA", DCCM: "Cross-Correlation", COUNT: "Count"}  # fmt: skip
#: how many atom sets each kind takes: RMSD and RMSF the atoms measured and those fitted on,
#: Contacts the two sides, PCA and Cross-Correlation the atoms measured and those fitted on; a
#: Ligand Torsions names its ligand instead, as the Overview does
SETS = {OVERVIEW: 0, RMSD: 2, RMSF: 2, DISTANCE: 2, ANGLE: 3, DIHEDRAL: 4, CONTACTS: 2,
        RG: 1, SASA: 1, SECONDARY: 1, TORSIONS: 1, LIGAND_TORSIONS: 0, PCA: 2,
        DCCM: 2, COUNT: 1}  # fmt: skip
GEOMETRY = (DISTANCE, ANGLE, DIHEDRAL)
#: the kinds whose sets may be read on every frame (:attr:`AtomSet.dynamic`); a Count's set
#: always is
DYNAMIC_KINDS = (DISTANCE, ANGLE, DIHEDRAL, RG, COUNT)

#: an RMSD's reference: the first frame analyzed, the structure as shown, or the average
FIRST, STRUCTURE, AVERAGE = "first", "structure", "average"
REFERENCES = (FIRST, STRUCTURE, AVERAGE)
#: an RMSF per residue (the mean over its atoms measured) or per atom
BY_RESIDUE, BY_ATOM = "residue", "atom"
#: a geometry measure's cutoff counts the frames at or below it, or at or above it
BELOW, ABOVE = "below", "above"
#: a radius of gyration's weights: the atoms' masses, or none (all one)
MASS, NO_WEIGHT = "mass", "none"
#: a SASA's surroundings: everything else in the complex but water, or the set alone
IN_COMPLEX, ALONE = "complex", "alone"
#: a distance between the two sets' centroids, or between their nearest two atoms
CENTROID, NEAREST = "centroid", "nearest"
#: what a Count counts each frame: the selection's atoms, its residues, or its waters
ATOMS, RESIDUES, WATERS = "atoms", "residues", "waters"
#: the interaction kinds a Contacts measure can count, as its ``kinds`` setting names them
#: (joined by commas; ``all`` for every one), and their titles
CONTACT_KINDS = {"hbond": "Hydrogen Bonds", "salt": "Salt Bridges", "pi": "π-Stacking",
                 "cation_pi": "Cation–π", "hydrophobic": "Hydrophobic", "halogen": "Halogen Bonds",
                 "metal": "Metal", "water": "Water Bridges",
                 "clash": "Clashes"}  # fmt: skip
ALL_KINDS = "all"

#: the settings each kind takes, and their defaults
DEFAULTS: dict[str, dict[str, Any]] = {
    OVERVIEW: {"ligand": "", "cutoff": 2.0, "color": True, "clusters": True},
    RMSD: {"reference": FIRST},
    RMSF: {"per": BY_RESIDUE, "color": False},
    DISTANCE: {"cutoff": 0.0, "side": BELOW, "between": CENTROID},  # 0: no cutoff
    ANGLE: {"cutoff": 0.0, "side": BELOW},
    DIHEDRAL: {"cutoff": 0.0, "side": BELOW},
    CONTACTS: {"kinds": ALL_KINDS, "per": BY_RESIDUE, "color": False},
    RG: {"weight": MASS},
    SASA: {"context": IN_COMPLEX, "per": BY_RESIDUE, "color": False},
    SECONDARY: {"color": False},
    TORSIONS: {},
    LIGAND_TORSIONS: {"ligand": ""},
    PCA: {"components": 3, "weight": NO_WEIGHT, "color": False},
    DCCM: {},
    COUNT: {"count": ATOMS},
}
#: the components a PCA may project (its ``components`` setting)
MOST_COMPONENTS = 10
_CHOICES = {"reference": REFERENCES, "per": (BY_RESIDUE, BY_ATOM), "side": (BELOW, ABOVE),
            "weight": (MASS, NO_WEIGHT), "context": (IN_COMPLEX, ALONE),
            "between": (CENTROID, NEAREST), "count": (ATOMS, RESIDUES, WATERS)}  # fmt: skip


@dataclass(frozen=True)
class AtomSet:
    """Atoms a measure uses: a selection's text, or atoms named by uid (one of the two). A
    *dynamic* selection is read again on every frame (``water within 3.5 of resn ATP``)."""

    text: str = ""
    uids: tuple[int, ...] = ()
    dynamic: bool = False  # a text's only

    @property
    def empty(self) -> bool:
        return not self.text.strip() and not self.uids

    def to_json(self) -> dict[str, Any]:
        if self.uids:
            return {"uids": list(self.uids)}
        return {"text": self.text, "dynamic": True} if self.dynamic else {"text": self.text}

    @classmethod
    def from_json(cls, saved: Any) -> AtomSet:
        if not isinstance(saved, dict):
            raise ValueError("an atom set must be an object")
        text, uids = saved.get("text", ""), saved.get("uids", [])
        if not isinstance(text, str):
            raise ValueError("an atom set's text must be text")
        if not isinstance(uids, list) or not all(type(u) is int for u in uids):
            raise ValueError("an atom set names its atoms by uid")
        dynamic = saved.get("dynamic", False)
        if not isinstance(dynamic, bool):
            raise ValueError("an atom set is dynamic or not")
        made = cls(text, tuple(uids), dynamic and not uids)
        if made.empty:
            raise ValueError("an atom set must name atoms")
        return made


@dataclass(frozen=True)
class Measure:
    """One measure of a protein's runs: its kind, its name, its atom sets and settings."""

    key: str  # unique in the document
    protein: str
    kind: str
    name: str
    atoms: tuple[AtomSet, ...] = ()
    params: dict[str, Any] = field(default_factory=dict)

    def get(self, name: str) -> Any:
        """A setting, else its default."""
        return self.params.get(name, DEFAULTS[self.kind].get(name))

    def to_json(self) -> dict[str, Any]:
        return {
            "key": self.key,
            "protein": self.protein,
            "kind": self.kind,
            "name": self.name,
            "atoms": [a.to_json() for a in self.atoms],
            "params": dict(self.params),
        }

    @classmethod
    def from_json(cls, saved: Any) -> Measure:
        """:exc:`ValueError` for anything that is not one."""
        if not isinstance(saved, dict):
            raise ValueError("a measure must be an object")
        key, protein, kind = saved.get("key"), saved.get("protein"), saved.get("kind")
        if not (isinstance(key, str) and key and isinstance(protein, str) and protein):
            raise ValueError("a measure must have its key and protein")
        if kind not in KINDS:
            raise ValueError(f"a measure is one of {', '.join(KINDS)}, not {kind!r}")
        name = saved.get("name", "")
        if not isinstance(name, str):
            raise ValueError("a measure's name must be text")
        atoms = saved.get("atoms", [])
        if not isinstance(atoms, list):
            raise ValueError("a measure's atoms must be a list")
        sets = tuple(AtomSet.from_json(a) for a in atoms)
        if len(sets) != SETS[kind]:
            raise ValueError(f"a {TITLES[kind]} takes {SETS[kind]} atom sets, not {len(sets)}")
        if kind == COUNT and (sets[0].uids or not sets[0].dynamic):
            raise ValueError("a Count's atoms are a selection read on every frame")
        if kind not in DYNAMIC_KINDS and any(a.dynamic for a in sets):
            raise ValueError(f"a {TITLES[kind]}'s atoms are not read on every frame")
        return cls(key, protein, kind, name or TITLES[kind], sets,
                   checked_params(kind, saved.get("params", {})))  # fmt: skip


def checked_params(kind: str, params: Any) -> dict[str, Any]:
    """*params* of a measure of *kind*, those it does not take left out; :exc:`ValueError` for
    one of the wrong type."""
    if not isinstance(params, dict):
        raise ValueError("a measure's settings must be an object")
    out: dict[str, Any] = {}
    for name, default in DEFAULTS[kind].items():
        if name not in params:
            continue
        value = params[name]
        if isinstance(default, bool):
            ok = isinstance(value, bool)
        elif isinstance(default, int):  # a PCA's components
            ok = type(value) is int and 1 <= value <= MOST_COMPONENTS
        elif isinstance(default, float):
            ok = isinstance(value, (int, float)) and not isinstance(value, bool)
            ok = ok and math.isfinite(value) and value >= 0
            value = float(value) if ok else value
        elif name == "kinds":
            ok = isinstance(value, str) and (value == ALL_KINDS or bool(value) and all(
                k in CONTACT_KINDS for k in value.split(",")))  # fmt: skip
        else:
            ok = isinstance(value, str) and (name not in _CHOICES or value in _CHOICES[name])
        if not ok:
            raise ValueError(f"a {TITLES[kind]}'s {name} cannot be {value!r}")
        out[name] = value
    return out


class MdMeasures:
    """A document's measures of MD runs, in the order they were made."""

    def __init__(self) -> None:
        self._kept: dict[str, Measure] = {}
        self._keys = count(1)
        #: emitted with a measure's key when it is added, changed or removed ("" for many)
        self.changed = Event()

    def __iter__(self) -> Iterator[Measure]:
        return iter(tuple(self._kept.values()))

    def __len__(self) -> int:
        return len(self._kept)

    def __bool__(self) -> bool:
        return bool(self._kept)

    def get(self, key: str) -> Measure | None:
        return self._kept.get(key)

    def of(self, protein: str) -> tuple[Measure, ...]:
        """*protein*'s measures, oldest first."""
        return tuple(m for m in self._kept.values() if m.protein == protein)

    def new_key(self) -> str:
        """A key no measure here has."""
        while True:
            key = f"m{next(self._keys)}"
            if key not in self._kept:
                return key

    # -- changing -------------------------------------------------------------------------------
    def add(self, measure: Measure) -> Measure:
        """Keep *measure*, under a new key if its own is taken or empty."""
        if not measure.key or measure.key in self._kept:
            measure = replace(measure, key=self.new_key())
        self._kept[measure.key] = measure
        self.changed.emit(measure.key)
        return measure

    def put(self, measure: Measure) -> bool:
        """Put *measure* in place of the one with its key (renamed, or a setting changed)."""
        if measure.key not in self._kept or self._kept[measure.key] == measure:
            return False
        self._kept[measure.key] = measure
        self.changed.emit(measure.key)
        return True

    def remove(self, key: str) -> bool:
        if self._kept.pop(key, None) is None:
            return False
        self.changed.emit(key)
        return True

    def clear(self) -> None:
        if self._kept:
            self._kept.clear()
            self.changed.emit("")

    # -- saving ---------------------------------------------------------------------------------
    def load(self, saved: Any) -> None:
        """The measures *saved* lists, damaged entries left out."""
        if not isinstance(saved, list):
            return
        for entry in saved:
            try:
                measure = Measure.from_json(entry)
            except ValueError as err:
                log.warning("left out a damaged MD measure: %s", err)
                continue
            self._kept.setdefault(measure.key, measure)

    def to_json(self, here: Collection[str]) -> list[dict]:
        """The measures of the proteins *here*, as the document saves them."""
        return [m.to_json() for m in self._kept.values() if m.protein in here]
