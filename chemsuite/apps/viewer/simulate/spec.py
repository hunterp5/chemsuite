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

"""What is simulated, with which force field, and how it is minimised.

A :class:`SystemSpec` is the topology of a prepared complex: every atom (hydrogens included)
with its uid, element, name and formal charge; every residue with the name of the form it is
in (``HID``, ``ASH``, ``CYX``, ``ACE``, ``HOH``, ``ZN``, or a ligand's own); every bond; the
disulfides; and each small molecule (ligand or additive) as a molblock with explicit
hydrogens, in the same atom order as its residue, with its partial charges once the worker has
computed them. Positions travel separately (a spec serves every model and every frame).

The JSON form (:meth:`SystemSpec.to_json`) is columns of plain values, versioned by
:data:`SCHEMA`, so the worker reads it with nothing but the standard library::

    {"schema": 1,
     "atoms": {"uid": [...], "element": [...], "name": [...], "formal": [...]},
     "residues": {"name": [...], "chain": [...], "seq": [...], "icode": [...],
                  "kind": [...], "label": [...], "first": [...], "count": [...]},
     "bonds": [[i, j, order], ...], "disulfides": [[i, j], ...],
     "molecules": [{"residue": r, "molblock": "...", "charges": [...],
                    "charge_model": "..."}, ...]}

Atom and residue references are indices into these columns. :meth:`SystemSpec.digest` names
the topology alone (charges left out), so stored charges and minimised models can be checked
against the structure they were made for.
"""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Iterable
from dataclasses import dataclass, field, replace
from typing import Any

SCHEMA = 1
#: a periodic box: three vectors in Å, OpenMM's reduced form (a along x, b in the xy plane)
Box = tuple[tuple[float, float, float], tuple[float, float, float], tuple[float, float, float]]

# residue kinds
PROTEIN = "protein"  # an amino acid, in an Amber form (HID, ASH, CYX…; N- or C-terminal)
CAP = "cap"  # ACE, NME
WATER = "water"
ION = "ion"
MOLECULE = "molecule"  # a ligand or an additive, parameterised as a small molecule
KINDS = (PROTEIN, CAP, WATER, ION, MOLECULE)

# force fields
FF14SB, FF19SB = "ff14SB", "ff19SB"
SAGE = "openff-2.3.0"
TIP3P, OPC = "tip3p", "opc"
TIP3PFB, SPCE, OPC3 = "tip3pfb", "spce", "opc3"
#: the water models an explicit-solvent run can be given: the three-site ones, which OpenMM's
#: Modeller places and chemsuite's systems hold atom for atom (the four-site models carry a
#: virtual site the spec does not hold yet). Each was measured to build and step with every ion
#: of :data:`~.solvate.POSITIVE` and :data:`~.solvate.NEGATIVE` (``tests/simulate``).
EXPLICIT_WATERS = (TIP3P, TIP3PFB, SPCE, OPC3)
WATER_TITLES = {TIP3P: "TIP3P", TIP3PFB: "TIP3P-FB", SPCE: "SPC/E", OPC3: "OPC3", OPC: "OPC"}
GBN2, EXPLICIT, VACUUM = "gbn2", "explicit", "vacuum"
#: each protein force field with the water model it was fitted with
WATERS = {FF14SB: TIP3P, FF19SB: OPC}

# what a minimisation stage lets move
HYDROGENS = "hydrogens"  # heavy atoms massless, so held exactly where they are
HEAVY = "heavy atoms"  # everything, the heavy atoms held by restraints (none on those built)
MOVING = (HYDROGENS, HEAVY)
#: the classes of heavy atom a stage restrains, each with its own constant
RESTRAINED = ("backbone", "side_chains", "ligands", "waters", "ions")
#: every constant a stage holds things with, as its JSON names them
HELD = (*RESTRAINED, "contacts")
KCAL_PER_A2 = 418.4  # kJ/mol/nm² in one kcal/mol/Å²
#: transition metals by atomic number (Sc–Zn, Y–Cd, Hf–Hg): dynamics holds each by its contacts,
#: models it, or refuses it (``worker_metals``), and the contacts it holds are looked for around
#: every one of these (``minimise.metal_contacts``)
TRANSITION_METALS = frozenset([*range(21, 31), *range(39, 49), *range(72, 81)])
#: the elements each metal model is validated for (``dynamics.METAL_MODELS``): a site of one of
#: these, with no ligand among its contacts, is simulated when a run models metals, and every
#: other site is held. An element joins only when every one of its sites in the MD gate keeps
#: its first shell unrestrained (``test_bench_md``, D6 stage 2): none has yet.
VALIDATED_METALS: dict[str, frozenset[int]] = {}

#: kJ/mol/nm: a force left above this is a run that diverged, whether it minimized or ran
#: dynamics (a minimized system's largest force is a few thousand; see
#: :func:`~.minimise.diverged` and :meth:`~.dynamics.MdResult.warnings`)
DIVERGED = 1e5


class SpecError(ValueError):
    """Saved or received JSON that is not a spec; the message says why."""


@dataclass(frozen=True)
class Residue:
    name: str  # the form's name: HID, ASH, CYX, NALA, CGLY, ACE, HOH, ZN, the ligand's own
    chain: str
    seq: int
    icode: str
    kind: str  # one of KINDS
    label: str  # as the viewer names it, ``A/HIS 57``
    first: int  # its first atom
    count: int  # its number of atoms


@dataclass(frozen=True)
class Molecule:
    """A ligand or additive, to be parameterised as a small molecule."""

    residue: int
    molblock: str  # explicit hydrogens, the atoms in the residue's order
    charges: tuple[float, ...] = ()  # partial charges (e) once computed, else empty
    charge_model: str = ""  # what computed them (``openff-gnn-am1bcc-1.0.0``)


@dataclass(frozen=True)
class Subset:
    """A part of a :class:`SystemSpec` and the atoms of the whole it is made of.

    *atoms* holds the whole system's indices, in the part's order, so that the part's positions
    are ``xyz[list(subset.atoms)]`` and a per-atom result maps back the same way.
    """

    spec: SystemSpec
    atoms: tuple[int, ...]

    @property
    def n_atoms(self) -> int:
        return len(self.atoms)


@dataclass(frozen=True)
class SystemSpec:
    uid: tuple[int, ...]
    element: tuple[int, ...]
    name: tuple[str, ...]
    formal: tuple[int, ...]
    residues: tuple[Residue, ...]
    bonds: tuple[tuple[int, int, int], ...]  # atom indices (i < j) and the bond order
    disulfides: tuple[tuple[int, int], ...] = ()  # the two SG atoms
    molecules: tuple[Molecule, ...] = ()
    #: the periodic box's three vectors (Å) once the system has been solvated, else None. A
    #: solvated system *is* periodic: without this a reopened document could not run it again.
    #: Vectors, not edge lengths: a rhombic dodecahedron's third vector is (d/2, d/2, d/√2), and
    #: rebuilt from its lengths alone it becomes a rectangle whose images are in the wrong
    #: places. In OpenMM's reduced form: a along x, b in the xy plane. Added after schema 1, so
    #: it is optional both ways — an older chemsuite passes it over.
    box: Box | None = None
    schema: int = SCHEMA

    @property
    def n_atoms(self) -> int:
        return len(self.uid)

    @property
    def net_charge(self) -> int:
        return sum(self.formal)

    @property
    def periodic(self) -> bool:
        """Whether this system has a box, which explicit solvent needs."""
        return self.box is not None

    @property
    def charged(self) -> bool:
        """Whether every small molecule has its partial charges."""
        return all(m.charges for m in self.molecules)

    def residue_of(self) -> list[int]:
        """The residue of every atom."""
        out = [0] * self.n_atoms
        for r, residue in enumerate(self.residues):
            out[residue.first : residue.first + residue.count] = [r] * residue.count
        return out

    def subset(self, residues: Iterable[int]) -> Subset:
        """The system restricted to *residues*, with the atoms they hold.

        MM/GBSA needs the complex, the receptor and the ligand as three systems built from one
        set of parameters (``docs/GBSA_PLAN.md``, G1): this gives the parts without rebuilding
        anything, so a small molecule keeps the partial charges the ``charges`` op computed for
        it and no ligand is charged twice.

        The residues keep this system's order however *residues* is given, and each one's atoms
        keep theirs, so :attr:`Subset.atoms` indexes straight into this system's positions. A
        bond or disulfide with one end outside is dropped — in a single-trajectory MM/GBSA
        nothing crosses the interface, and a bond to an atom that is gone cannot be built.
        **The box is dropped**: a part of a solvated system is not itself periodic, and the
        parts are scored in implicit solvent.
        """
        wanted = sorted({int(r) for r in residues})
        if wanted and (wanted[0] < 0 or wanted[-1] >= len(self.residues)):
            raise SpecError(f"No residue {wanted[0] if wanted[0] < 0 else wanted[-1]}")
        atoms: list[int] = []
        rows: list[Residue] = []
        for r in wanted:
            old = self.residues[r]
            rows.append(replace(old, first=len(atoms)))
            atoms.extend(range(old.first, old.first + old.count))
        where = {old: new for new, old in enumerate(atoms)}
        kept = {old: new for new, old in enumerate(wanted)}
        return Subset(
            SystemSpec(
                uid=tuple(self.uid[i] for i in atoms),
                element=tuple(self.element[i] for i in atoms),
                name=tuple(self.name[i] for i in atoms),
                formal=tuple(self.formal[i] for i in atoms),
                residues=tuple(rows),
                bonds=tuple(
                    (where[i], where[j], order)
                    for i, j, order in self.bonds
                    if i in where and j in where
                ),
                disulfides=tuple(
                    (where[i], where[j]) for i, j in self.disulfides if i in where and j in where
                ),
                molecules=tuple(
                    replace(m, residue=kept[m.residue]) for m in self.molecules if m.residue in kept
                ),
                box=None,
            ),
            tuple(atoms),
        )

    def with_charges(self, residue: int, charges: tuple[float, ...], model: str) -> SystemSpec:
        """The spec with the small molecule in *residue* given its partial *charges*."""
        found = [m for m in self.molecules if m.residue == residue]
        if not found:
            raise SpecError(f"No small molecule in residue {residue}")
        if len(charges) != self.residues[residue].count:
            raise SpecError(
                f"{self.residues[residue].label} has "
                f"{self.residues[residue].count} atoms, not {len(charges)}"
            )
        molecules = tuple(replace(m, charges=tuple(float(q) for q in charges), charge_model=model)
                          if m.residue == residue else m for m in self.molecules)  # fmt: skip
        return replace(self, molecules=molecules)

    def topology(self) -> dict[str, Any]:
        """The JSON form less the charges: what :meth:`digest` names."""
        out = self.to_json()
        out["molecules"] = [{"residue": m["residue"], "molblock": m["molblock"]}
                            for m in out["molecules"]]  # fmt: skip
        return out

    def digest(self) -> str:
        text = json.dumps(self.topology(), sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(text.encode("utf-8")).hexdigest()

    def to_json(self) -> dict[str, Any]:
        """The system as JSON. ``box`` appears only on a solvated system: it is written at all
        only when there is one, so that the :meth:`digest` of every system saved before the box
        existed stays what it was, and a document's minimization does not look stale."""
        columns = ("name", "chain", "seq", "icode", "kind", "label", "first", "count")
        out = {
            "schema": self.schema,
            "atoms": {"uid": list(self.uid), "element": list(self.element),
                      "name": list(self.name), "formal": list(self.formal)},
            "residues": {c: [_field(r, c) for r in self.residues] for c in columns},
            "bonds": [list(b) for b in self.bonds],
            "disulfides": [list(d) for d in self.disulfides],
            "molecules": [{"residue": m.residue, "molblock": m.molblock,
                           "charges": list(m.charges), "charge_model": m.charge_model}
                          for m in self.molecules],
        }  # fmt: skip
        if self.box is not None:
            out["box"] = [list(v) for v in self.box]
        return out

    @classmethod
    def from_json(cls, saved: Any) -> SystemSpec:
        """The spec *saved* holds; :class:`SpecError` when it is not one this chemsuite reads."""
        if not isinstance(saved, dict):
            raise SpecError("A system spec is a JSON object")
        if saved.get("schema") != SCHEMA:
            raise SpecError(f"System spec schema {saved.get('schema')!r}; this reads {SCHEMA}")
        atoms = _object(saved, "atoms")
        uid = _column(atoms, "uid", int)
        n = len(uid)
        element = _column(atoms, "element", int, n)
        name = _column(atoms, "name", str, n)
        formal = _column(atoms, "formal", int, n)
        rows = _object(saved, "residues")
        names = _column(rows, "name", str)
        k = len(names)
        residues = tuple(
            Residue(*values)
            for values in zip(names, _column(rows, "chain", str, k), _column(rows, "seq", int, k),
                              _column(rows, "icode", str, k), _column(rows, "kind", str, k),
                              _column(rows, "label", str, k), _column(rows, "first", int, k),
                              _column(rows, "count", int, k), strict=True)
        )  # fmt: skip
        at = 0
        for r in residues:
            if r.kind not in KINDS or r.first != at or r.count < 1:
                raise SpecError(f"Residue {r.label} is not where its atoms are")
            at += r.count
        if at != n:
            raise SpecError("The residues do not cover the atoms")
        bonds = tuple(_tuple(b, 3, n, "bond") for b in _list(saved, "bonds"))
        disulfides = tuple(_tuple(d, 2, n, "disulfide") for d in _list(saved, "disulfides"))
        molecules = tuple(_molecule(m, residues) for m in _list(saved, "molecules"))
        return cls(tuple(uid), tuple(element), tuple(name), tuple(formal), residues,
                   bonds, disulfides, molecules, _box(saved.get("box")))  # fmt: skip


def _box(saved: Any) -> Box | None:
    """The periodic box *saved* holds, or None when there is none (a system from before
    solvation, or one written before the box was kept). Three edge lengths, as the first D0
    build wrote, are a rectangular box."""
    if saved is None:
        return None
    if isinstance(saved, list) and len(saved) == 3 and all(_is(v, float) for v in saved):
        a, b, c = (float(v) for v in saved)
        saved = [[a, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, c]]
    if not (
        isinstance(saved, list)
        and len(saved) == 3
        and all(isinstance(v, list) and len(v) == 3 and all(_is(x, float) for x in v)
                for v in saved)
    ):  # fmt: skip
        raise SpecError("A box is three vectors of three numbers")
    a, b, c = ((float(v[0]), float(v[1]), float(v[2])) for v in saved)
    if a[1] or a[2] or b[2]:
        raise SpecError("A box's first vector lies along x and its second in the xy plane")
    if min(a[0], b[1], c[2]) <= 0:
        raise SpecError("A box's vectors point along positive x, y and z")
    return (a, b, c)


def edges(box: Box) -> tuple[float, float, float]:
    """*box*'s three edge lengths in Å, for saying how big it is."""
    a, b, c = (math.sqrt(x * x + y * y + z * z) for x, y, z in box)
    return (a, b, c)


def _field(residue: Residue, column: str) -> Any:
    return {"name": residue.name, "chain": residue.chain, "seq": residue.seq,
            "icode": residue.icode, "kind": residue.kind, "label": residue.label,
            "first": residue.first, "count": residue.count}[column]  # fmt: skip


def _object(saved: dict, key: str) -> dict:
    value = saved.get(key)
    if not isinstance(value, dict):
        raise SpecError(f"'{key}' is missing")
    return value


def _list(saved: dict, key: str) -> list:
    value = saved.get(key, [])
    if not isinstance(value, list):
        raise SpecError(f"'{key}' is not a list")
    return value


def _column(saved: dict, key: str, kind: type, length: int | None = None) -> list:
    value = saved.get(key)
    if not isinstance(value, list) or not all(_is(v, kind) for v in value):
        raise SpecError(f"'{key}' is not a list of {kind.__name__}")
    if length is not None and len(value) != length:
        raise SpecError(f"'{key}' has {len(value)} values, not {length}")
    return value


def _is(value: Any, kind: type) -> bool:
    if kind is int:
        return isinstance(value, int) and not isinstance(value, bool)
    if kind is float:
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    return isinstance(value, kind)


def _tuple(value: Any, length: int, n: int, what: str) -> tuple:
    if (
        not isinstance(value, list)
        or len(value) != length
        or not all(_is(v, int) for v in value)
        or not all(0 <= v < n for v in value[:2])
    ):
        raise SpecError(f"A {what} is not {length} atom references")
    return tuple(value)


def _molecule(saved: Any, residues: tuple[Residue, ...]) -> Molecule:
    if not isinstance(saved, dict):
        raise SpecError("A molecule is a JSON object")
    residue, molblock = saved.get("residue"), saved.get("molblock")
    if not _is(residue, int) or not 0 <= residue < len(residues) or not isinstance(molblock, str):
        raise SpecError("A molecule needs its residue and its molblock")
    charges = _column(saved, "charges", float) if "charges" in saved else []
    if charges and len(charges) != residues[residue].count:
        raise SpecError(f"{residues[residue].label}: one charge per atom")
    model = saved.get("charge_model", "")
    return Molecule(residue, molblock, tuple(float(q) for q in charges),
                    model if isinstance(model, str) else "")  # fmt: skip


@dataclass(frozen=True)
class ForceFieldSpec:
    """The force fields and the solvent; the worker turns the names into its files."""

    protein: str = FF14SB
    small_molecule: str = SAGE
    water: str = TIP3P
    solvent: str = GBN2

    def __post_init__(self) -> None:
        if self.protein not in WATERS:
            raise SpecError(f"No protein force field '{self.protein}'")
        if self.water not in WATER_TITLES:
            raise SpecError(f"No water model '{self.water}'")
        if self.solvent not in (GBN2, EXPLICIT, VACUUM):
            raise SpecError(f"No solvent '{self.solvent}'")

    @classmethod
    def paired(cls, protein: str) -> ForceFieldSpec:
        """*protein* with the water model it was fitted with."""
        if protein not in WATERS:
            raise SpecError(f"No protein force field '{protein}'")
        return cls(protein=protein, water=WATERS[protein])

    def to_json(self) -> dict[str, str]:
        return {"protein": self.protein, "small_molecule": self.small_molecule,
                "water": self.water, "solvent": self.solvent}  # fmt: skip

    @classmethod
    def from_json(cls, saved: Any) -> ForceFieldSpec:
        if not isinstance(saved, dict) or not all(
            isinstance(saved.get(k), str) for k in ("protein", "small_molecule", "water", "solvent")
        ):
            raise SpecError("A force field names its protein, small-molecule, water and solvent")
        return cls(saved["protein"], saved["small_molecule"], saved["water"], saved["solvent"])


@dataclass(frozen=True)
class Stage:
    """One minimisation stage: what moves, and how hard each class of deposited heavy atom is
    held where it started (kJ/mol/nm², harmonic; 0 leaves it free). Heavy atoms Prepare built
    are never held: no deposited position says where they belong. *contacts* holds each
    transition metal's contacts at the distance Prepare left them (kJ/mol/nm²): a bare
    nonbonded metal ion pulls an anion in and its neighbours with it."""

    name: str
    moving: str  # one of MOVING
    backbone: float = 0.0  # protein N, CA, C, O, OXT
    side_chains: float = 0.0  # the rest of the protein, and caps
    ligands: float = 0.0  # small molecules
    waters: float = 0.0
    ions: float = 0.0
    contacts: float = 0.0  # a metal to the N, O and S it binds, at their starting distance

    def __post_init__(self) -> None:
        if self.moving not in MOVING:
            raise SpecError(f"A stage moves {' or '.join(MOVING)}, not '{self.moving}'")
        if min(self.restraints()) < 0 or self.contacts < 0:
            raise SpecError("A restraint is not negative")

    def restraints(self) -> tuple[float, ...]:
        """The constants in the order of :data:`RESTRAINED`."""
        return (self.backbone, self.side_chains, self.ligands, self.waters, self.ions)

    def to_json(self) -> dict[str, Any]:
        return {"name": self.name, "moving": self.moving,
                **dict(zip(RESTRAINED, self.restraints(), strict=True)),
                "contacts": self.contacts}  # fmt: skip


def _kcal(value: float) -> float:
    return value * KCAL_PER_A2


#: kcal/mol/Å² on a metal's contacts: about a bond's stiffness, since nothing else holds them
CONTACTS = 1000.0
#: the staged protocol of the plan (M3). Hydrogens alone first. Then side chains and waters
#: settle round them with the backbone, ligands and ions held firmly and side chains lightly
#: (free side chains at a charged surface swing into each other a whole ångström). Last, the
#: whole complex held to where it started, the ligand more loosely so it can settle in its pocket;
#: tightened (MinimiseSpec.tighten) while the heavy atoms end further than the limit.
STAGES = (
    Stage("Hydrogens", HYDROGENS),
    Stage("Side chains and waters", HEAVY, backbone=_kcal(10), side_chains=_kcal(1),
          ligands=_kcal(10), waters=_kcal(1), ions=_kcal(10), contacts=_kcal(CONTACTS)),
    Stage("Complex", HEAVY, backbone=_kcal(1), side_chains=_kcal(1), ligands=_kcal(0.25),
          waters=_kcal(1), ions=_kcal(10), contacts=_kcal(CONTACTS)),
)  # fmt: skip


@dataclass(frozen=True)
class MinimiseSpec:
    stages: tuple[Stage, ...] = field(default=STAGES)
    tolerance: float = 10.0  # kJ/mol/nm: a stage ends once the RMS force is below this
    max_iterations: int = 5000  # per stage (0: until the tolerance is met)
    rmsd_limit: float = 0.3  # Å: deposited heavy atoms further than this are marked ⚠
    #: times the last stage is run again from where it began, its restraints doubled each time,
    #: while the deposited heavy atoms end further than the limit
    tighten: int = 3

    def __post_init__(self) -> None:
        if not self.stages:
            raise SpecError("A minimization has at least one stage")
        if self.tolerance <= 0 or self.max_iterations < 0 or self.rmsd_limit <= 0:
            raise SpecError("Tolerance and RMSD limit are positive, iterations not negative")
        if self.tighten < 0:
            raise SpecError("Tightening is not negative")

    def to_json(self) -> dict[str, Any]:
        return {
            "stages": [s.to_json() for s in self.stages],
            "tolerance": self.tolerance, "max_iterations": self.max_iterations,
            "rmsd_limit": self.rmsd_limit, "tighten": self.tighten,
        }  # fmt: skip

    @classmethod
    def from_json(cls, saved: Any) -> MinimiseSpec:
        if not isinstance(saved, dict):
            raise SpecError("A minimization is a JSON object")
        stages = []
        for s in _list(saved, "stages"):
            if (not isinstance(s, dict) or not isinstance(s.get("name"), str)
                    or not isinstance(s.get("moving"), str)
                    or not all(_is(s.get(k, 0.0), float) for k in HELD)):  # fmt: skip
                raise SpecError("A stage has a name, what moves and its restraints")
            held = {k: float(s.get(k, 0.0)) for k in HELD}
            stages.append(Stage(s["name"], s["moving"], **held))
        tolerance, iterations, limit, tighten = (
            saved.get(k) for k in ("tolerance", "max_iterations", "rmsd_limit", "tighten")
        )
        if not (_is(tolerance, float) and _is(iterations, int) and _is(limit, float)
                and _is(tighten, int)):  # fmt: skip
            raise SpecError("A minimization has a tolerance, an iteration limit, an RMSD limit "
                            "and a tightening count")  # fmt: skip
        return cls(tuple(stages), float(tolerance), int(iterations), float(limit), int(tighten))


#: the restraint strengths offered, as factors on :data:`STAGES`' constants
RESTRAINT_SCALES = (0.5, 1.0, 2.0)
#: the solvents a minimisation is offered in (explicit solvent is for MD)
MINIMISE_SOLVENTS = (GBN2, VACUUM)


@dataclass(frozen=True)
class MinimiseSettings:
    """What the chemist chooses for a minimisation (Prepare's Minimise and Structure ▸
    Minimise…): the protein force field (its water model goes with it), the solvent, how hard
    the deposited atoms are held, the RMSD limit and the platform ("" for the fastest that
    works)."""

    protein: str = FF14SB
    solvent: str = GBN2
    restraints: float = 1.0  # a factor on every restraint constant of STAGES
    rmsd_limit: float = 0.3
    platform: str = ""

    def __post_init__(self) -> None:
        if self.protein not in WATERS:
            raise SpecError(f"No protein force field '{self.protein}'")
        if self.solvent not in MINIMISE_SOLVENTS:
            raise SpecError(f"A minimization is not run in '{self.solvent}'")
        if self.restraints <= 0 or self.rmsd_limit <= 0:
            raise SpecError("Restraints and the RMSD limit are positive")

    def forcefield(self) -> ForceFieldSpec:
        return replace(ForceFieldSpec.paired(self.protein), solvent=self.solvent)

    def protocol(self) -> MinimiseSpec:
        stages = tuple(
            replace(stage, contacts=stage.contacts * self.restraints,
                    **{k: v * self.restraints
                       for k, v in zip(RESTRAINED, stage.restraints(), strict=True)})
            for stage in STAGES
        )  # fmt: skip
        return MinimiseSpec(stages=stages, rmsd_limit=self.rmsd_limit)

    def problem(self, has_waters: bool) -> str:
        """Why these settings cannot minimise a structure (with crystal waters, or not), or
        ``""``. OPC has a fourth site with no atom of its own, which is not placed yet."""
        if has_waters and WATERS[self.protein] == OPC:
            return f"{self.protein} uses OPC water, which chemsuite does not place yet: " \
                "choose ff14SB, or prepare without waters"  # fmt: skip
        return ""

    def to_json(self) -> dict[str, Any]:
        return {"protein": self.protein, "solvent": self.solvent, "restraints": self.restraints,
                "rmsd_limit": self.rmsd_limit, "platform": self.platform}  # fmt: skip

    @classmethod
    def from_json(cls, saved: Any) -> MinimiseSettings:
        """The settings *saved* holds; anything missing or not understood takes its default
        (settings remembered by an older chemsuite)."""
        d = cls()
        if not isinstance(saved, dict):
            return d
        protein = saved.get("protein")
        solvent = saved.get("solvent")
        restraints = saved.get("restraints")
        limit = saved.get("rmsd_limit")
        platform = saved.get("platform")
        return cls(
            protein if protein in WATERS else d.protein,
            solvent if solvent in MINIMISE_SOLVENTS else d.solvent,
            float(restraints) if _is(restraints, float) and restraints > 0 else d.restraints,
            float(limit) if _is(limit, float) and limit > 0 else d.rmsd_limit,
            platform if isinstance(platform, str) else d.platform,
        )
