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
"""Non-covalent interactions between a query (a ligand, a peptide, any selection) and the atoms
around it: hydrogen bonds, salt bridges, π-stacking, cation–π, hydrophobic contacts, halogen
bonds, metal contacts, water bridges and clashes.

Structures from the PDB rarely carry hydrogens, so everything is judged from heavy atoms where
there are none. Amino acids get their features from atom names; ligands and other small
molecules from their RDKit molecule with bond orders (:func:`.molecules.to_mol`); waters are
donors and acceptors.

A hydrogen bond needs the donor–acceptor distance and, at both ends, the partner where a
hydrogen or lone pair can point (:func:`_points_at`). **Where the donor carries its hydrogen**
— a prepared structure (Structure ▸ Prepare…), an NMR model, a ligand drawn with hydrogens — the
real geometry is used instead of that proxy: the H···A distance (at most 2.5 Å, Baker &
Hubbard 1984) and the D–H···A angle (at least 100°, PLIP's) (:func:`_donor_hydrogen`), and the
dashed line is drawn from the hydrogen, which is where the bond is. A hydroxyl, thiol or
ammonium is the exception (:func:`_free_rotor`): its hydrogen spins about one bond and was
placed, not seen, so when none points at the acceptor the heavy atoms decide as before. A
residue that carries hydrogens and still has none on a polar atom is not a donor there, so a
prepared His donates from the nitrogen its tautomer protonated and not the other.
One bond to a water is shown as part of a water bridge. **A charged pair that is also a
hydrogen bond is drawn as the hydrogen bond**, and no ionic line beside it: the bond is
directional and that is what the pocket is read by. A salt bridge is what is left over, charged
groups in reach of each other (up to :data:`SALT_BRIDGE_MAX`) whose geometry makes no hydrogen
bond, so the two kinds never name the same pair.

A water bridge needs each of its two hydrogen bonds to be one (the partner's
hydrogen or lone pair pointing at the water, as above) and the angle at the water between its
partners to be one a water can make (PLIP's 71–140°, :func:`_water_bridges`). Cut-offs follow
PLIP (Salentin et al. 2015). Hydrophobic contacts and charged pairs keep only the closest pair
per residue pair, so a pocket does not fill with lines, and two residues π-stacked have no
hydrophobic contact besides: the stack is drawn once, between the rings' centers.

Each interaction has a **strength** from 0 to 1 (:func:`strength`), from its geometry alone: 1
at or inside its kind's typical distance (:data:`TYPICAL`), falling in a straight line to 0 at
the cut-off that admits it, and multiplied by the same ramp on the angle the kind is judged on
(D–H···A where the donor's hydrogen is placed, C–X···A for a halogen bond) from its cut-off up to
180°. A π-stack's typical distance is its arrangement's: face to face or edge to face. It ranks
an interaction against others of its kind; it is not an energy, and kinds do not compare.

A hydrogen bond also carries an **energy** in kcal/mol (:func:`hbond_energy`), the electrostatic
estimate of Kabsch & Sander's secondary-structure dictionary (Biopolymers 1983, 22, 2577): the
Coulomb energy of the four charges of an amide hydrogen bond, −0.42 e on the acceptor and
+0.20 e on the hydrogen with their opposites on the two atoms behind them. It needs all four
atoms, so it is known only where the donor's hydrogen is placed and the acceptor has a heavy
neighbor; elsewhere it is ``nan``. The charges are an amide's, so on a hydroxyl, an amine or a
ligand's polar atom it is an estimate of that geometry's worth, not that group's energy, and no
other kind of interaction has one. The equation and its charges were read from the dictionary's
usual descriptions (Wikipedia's DSSP article, ChimeraX's ``dssp`` documentation), not from the
1983 paper itself.

A **clash** is two atoms whose van der Waals shells overlap by :data:`CLASH_OVERLAP` or more
(:func:`_clashes`), the radii the view draws them with, so a clash is where the spheres on
screen run into each other. The cut-off and the allowance for a polar pair are ChimeraX's, read
with van der Waals radii as these are (after Word et al. 1999). Hydrogens count as any other
atom where the structure places them, so a prepared pocket is judged all-atom and an unprepared
one on its heavy atoms. Atoms :data:`CLASH_BONDS` bonds apart or fewer are no clash, nor two
atoms of one residue, nor a pair already drawn as a hydrogen bond, salt bridge, halogen bond or
metal contact, nor any pair at a metal, whose contact distances are nothing like a van der
Waals sum. A polar pair that could have hydrogen bonded and did not is allowed
:data:`CLASH_POLAR_ALLOWANCE` more, since a donor and an acceptor come closer than their
shells. Only the worst clash of a pair of residues is kept. A clash is the one kind that is a
warning: its strength is the overlap rather than the distance (none at :data:`CLASH_OVERLAP`,
full at :data:`CLASH_FULL`), and :func:`overlap` gives the overlap itself, which the status line
shows in place of a strength.

:func:`find` looks from the query outwards; :func:`find_in_protein` gives a protein's own
contacts, by the same rules, among the query's residues as well as from them to the rest.
"""

from __future__ import annotations

from dataclasses import dataclass, fields
from operator import attrgetter

import numpy as np
from scipy.spatial import cKDTree

from chemsuite.chem.molview.elements import vdw_radii

from ..structure.model import ADDITIVE, AMINO, WATER, Structure
from .features import METALS, Features, Hydrogens, features, heavy_neighbors

# Kinds
HBOND = 0
SALT_BRIDGE = 1
PI_STACK = 2
CATION_PI = 3
HYDROPHOBIC = 4
HALOGEN = 5
METAL = 6
WATER_BRIDGE = 7
CLASH = 8
NAMES = {
    HBOND: "Hydrogen Bond",
    SALT_BRIDGE: "Salt Bridge",
    PI_STACK: "π-Stacking",
    CATION_PI: "Cation–π",
    HYDROPHOBIC: "Hydrophobic",
    HALOGEN: "Halogen Bond",
    METAL: "Metal",
    WATER_BRIDGE: "Water Bridge",
    CLASH: "Clash",
}
COLORS = {
    HBOND: (0.20, 0.50, 1.00),
    SALT_BRIDGE: (0.90, 0.30, 0.80),
    PI_STACK: (0.20, 0.75, 0.35),
    CATION_PI: (1.00, 0.55, 0.10),
    HYDROPHOBIC: (0.60, 0.60, 0.60),
    HALOGEN: (0.10, 0.75, 0.80),
    METAL: (0.95, 0.85, 0.35),  # light gold: purple is the ligand's carbon
    WATER_BRIDGE: (0.45, 0.75, 1.00),
    CLASH: (0.95, 0.20, 0.20),  # red: the one kind that is a warning
}

# Cut-offs, Å and degrees
HBOND_MIN, HBOND_MAX = 2.5, 3.5
HBOND_NEIGHBOR_ANGLE = 90.0
HBOND_BISECTOR_ANGLE = 50.0
#: with the donor's hydrogen present: H···A at most this (Baker & Hubbard 1984), and D–H···A
#: at least this (PLIP's donor angle, Salentin et al. 2015)
HBOND_H_MAX = 2.5
HBOND_DHA_MIN = 100.0
SALT_BRIDGE_MAX = 4.0
PI_STACK_MAX = 5.5
PI_OFFSET_MAX = 2.0
PI_PARALLEL, PI_T_SHAPED = 30.0, 60.0
CATION_PI_MAX = 6.0
HYDROPHOBIC_MAX = 4.0
HALOGEN_MAX = 4.0
HALOGEN_ANGLE = 140.0  # C–X···A
METAL_MAX = 2.8
WATER_MAX = 3.5
#: a water bridge's angles (PLIP's, Salentin et al. 2015, after Jiang et al. 2005): at the
#: water, between its two partners (a donor's hydrogen where it has one), and D–H···O at a
#: donor's hydrogen
WATER_OMEGA_MIN, WATER_OMEGA_MAX = 71.0, 140.0
WATER_THETA_MIN = 100.0
#: a clash: how far two van der Waals shells overlap before it is one, the extra a polar pair
#: that could have hydrogen bonded and did not is allowed (both ChimeraX's), and the overlap at
#: which it is drawn at full strength
CLASH_OVERLAP = 0.6
CLASH_POLAR_ALLOWANCE = 0.4
CLASH_FULL = 1.2
#: how far apart in bonds two atoms must be to clash at all (a peptide bond holds the two ends
#: of its torsion 2.7 Å apart)
CLASH_BONDS = 4
#: Kabsch & Sander's hydrogen-bond energy: the acceptor's and the hydrogen's charges (e), and
#: Coulomb's constant for kcal/mol with distances in Å
KS_ACCEPTOR_CHARGE, KS_HYDROGEN_CHARGE = 0.42, 0.20
KS_COULOMB = 332.0
NEAR = 7.0  # partners are looked for this far from the query
#: each kind's typical distance, Å (heavy atom to heavy atom, a ring's center for π): an
#: interaction this close or closer has strength 1 (chemsuite's choice, from the usual contact
#: distances, not a fitted value); a π-stack's is face to face unless it is edge to face
PI_FACE, PI_EDGE = 3.8, 5.0  # a π-stack's typical center distance, face to face, edge to face
TYPICAL = {HBOND: 2.8, SALT_BRIDGE: 2.8, PI_STACK: PI_FACE, CATION_PI: 3.5, HYDROPHOBIC: 3.5,
           HALOGEN: 3.0, METAL: 2.1, WATER_BRIDGE: 2.8, CLASH: CLASH_FULL}  # fmt: skip
#: where each kind's strength reaches 0: the cut-off that admits it
CUTOFF = {HBOND: HBOND_MAX, SALT_BRIDGE: SALT_BRIDGE_MAX, PI_STACK: PI_STACK_MAX,
          CATION_PI: CATION_PI_MAX, HYDROPHOBIC: HYDROPHOBIC_MAX, HALOGEN: HALOGEN_MAX,
          METAL: METAL_MAX, WATER_BRIDGE: WATER_MAX,
          CLASH: CLASH_OVERLAP}  # fmt: skip


@dataclass(frozen=True)
class Interactions:
    """``m`` interactions; ``a`` is the query's atom (a ring's first atom), ``b`` the partner's."""

    kind: np.ndarray  # int8 (m,)
    a: np.ndarray  # int64 (m,)
    b: np.ndarray  # int64 (m,)
    #: float32 (m, 3): where the line is drawn from — the query's atom, a ring's center, or
    #: the hydrogen of a hydrogen bond the query donates
    start: np.ndarray
    end: np.ndarray  # float32 (m, 3)
    #: float32 (m,): what the interaction measures — the length of the line, except that a
    #: hydrogen bond's is the donor–acceptor distance its cut-offs bound, not H···A
    distance: np.ndarray
    #: float32 (m,): how near each is to its kind's ideal geometry, 0 to 1 (:func:`strength`)
    strength: np.ndarray
    #: float32 (m,): a hydrogen bond's energy in kcal/mol (:func:`hbond_energy`); ``nan`` for
    #: every other kind, and for one whose four atoms are not all there
    energy: np.ndarray

    @classmethod
    def empty(cls) -> Interactions:
        return cls(np.zeros(0, np.int8), np.zeros(0, np.int64), np.zeros(0, np.int64),
                   np.zeros((0, 3), np.float32), np.zeros((0, 3), np.float32),
                   np.zeros(0, np.float32), np.zeros(0, np.float32),
                   np.zeros(0, np.float32))  # fmt: skip

    def __len__(self) -> int:
        return len(self.kind)

    def subset(self, keep: np.ndarray) -> Interactions:
        """The interactions *keep* (a bool mask or indices) picks."""
        return Interactions(self.kind[keep], self.a[keep], self.b[keep], self.start[keep],
                            self.end[keep], self.distance[keep], self.strength[keep],
                            self.energy[keep])  # fmt: skip

    def joined(self, other: Interactions) -> Interactions:
        """These interactions, then *other*'s (of the same structure)."""
        return Interactions(*(np.concatenate([column(self), column(other)])
                              for column in _COLUMNS))  # fmt: skip

    def keys(self, n_atoms: int) -> np.ndarray:
        """int64 (m,): a number for each interaction's kind and two atoms, whichever way round
        they are, so the same contact found from either end has the same one."""
        low, high = np.minimum(self.a, self.b), np.maximum(self.a, self.b)
        return (low * n_atoms + high) * len(NAMES) + self.kind

    def counts(self) -> dict[int, int]:
        kinds, counts = np.unique(self.kind, return_counts=True)
        return {int(k): int(c) for k, c in zip(kinds, counts, strict=True)}


#: the arrays of an :class:`Interactions`, in the order it takes them
_COLUMNS = tuple(attrgetter(column.name) for column in fields(Interactions))


def describe(structure: Structure, found: Interactions, k: int) -> str:
    """One interaction in words: ``Hydrogen Bond  ATP E355 N6 – GLU E121 O  2.9 Å  0.86``.

    A hydrogen bond whose energy is known gives it too (:func:`hbond_energy`); a clash gives
    how far the two shells overlap (:func:`overlap`) in place of a strength."""
    kind = int(found.kind[k])
    if kind == CLASH:
        said = f"overlap {overlap(structure, found, k):.2f} Å"
    else:
        energy = float(found.energy[k])
        said = f"strength {found.strength[k]:.2f}"
        said += "" if np.isnan(energy) else f"  {energy:.1f} kcal/mol"
    return (f"{NAMES[kind]}  {structure.atom_label(int(found.a[k]))} – "
            f"{structure.atom_label(int(found.b[k]))}  {found.distance[k]:.1f} Å  "
            f"{said}")  # fmt: skip


def overlap(structure: Structure, found: Interactions, k: int) -> float:
    """How far a clash's two van der Waals shells overlap, Å: what it is measured by."""
    radii = vdw_radii(structure.element[[int(found.a[k]), int(found.b[k])]])
    return float(radii.sum() - found.distance[k])


def hbond_energy(acceptor, behind_acceptor, hydrogen, donor) -> float:
    """Kabsch & Sander's electrostatic energy of one hydrogen bond, kcal/mol (see the module
    notes): ``q1·q2·(1/r(AD) + 1/r(BH) − 1/r(AH) − 1/r(BD))·332``, where *behind_acceptor* is
    the heavy atom bonded to the acceptor (their amide's C) and *donor* carries *hydrogen*.

    Each argument is one atom's coordinates. A negative energy is a bond that holds; around
    −3 kcal/mol is a good one, and the dictionary counts anything under −0.5."""
    a, b = np.asarray(acceptor, float), np.asarray(behind_acceptor, float)
    h, d = np.asarray(hydrogen, float), np.asarray(donor, float)

    def apart(u, v) -> float:
        return float(max(np.linalg.norm(u - v), 1e-9))

    sum_of = 1 / apart(a, d) + 1 / apart(b, h) - 1 / apart(a, h) - 1 / apart(b, d)
    return KS_ACCEPTOR_CHARGE * KS_HYDROGEN_CHARGE * sum_of * KS_COULOMB


def ramp(value: float, best: float, worst: float) -> float:
    """1 at *best* or better, 0 at *worst* or beyond, a straight line between."""
    if best == worst:
        return 1.0
    return float(min(max((worst - value) / (worst - best), 0.0), 1.0))


def strength(kind: int, distance: float, angle: float | None = None,
             typical: float | None = None) -> float:  # fmt: skip
    """How near an interaction is to its kind's ideal geometry, 0 to 1: its *distance* from
    *typical* (the kind's :data:`TYPICAL` by default) to its cut-off, times *angle* (degrees,
    where the kind is judged on one: D–H···A, C–X···A) from its cut-off to 180°.

    A clash is judged on how deep it is, so *distance* is its overlap: 0 at
    :data:`CLASH_OVERLAP` and 1 at :data:`CLASH_FULL`."""
    if kind == CLASH:
        return ramp(-distance, -CLASH_FULL, -CLASH_OVERLAP)
    near = ramp(distance, TYPICAL[kind] if typical is None else typical, CUTOFF[kind])
    if angle is None:
        return near
    least = HBOND_DHA_MIN if kind == HBOND else HALOGEN_ANGLE
    return near * ramp(-angle, -180.0, -least)


# -- interactions -------------------------------------------------------------------------------


def find(
    structure: Structure,
    query: np.ndarray,
    active: np.ndarray | None = None,
    model: int = 0,
    smiles: dict[int, str] | None = None,
) -> Interactions:
    """The interactions between the ``query`` atoms (a bool mask) and every other atom near."""
    s = structure
    if active is None:
        active = s.active()
    with_hydrogens = query & active
    query = with_hydrogens & (s.element != 1)
    if not query.any():
        return Interactions.empty()
    xyz = s.xyz(model).astype(np.float64)
    near = nearby(s, query, active, model)
    q = features(s, query, active, model, smiles)
    p = features(s, near, active, model, smiles)
    bonded = {tuple(sorted(pair)) for pair in s.bonds.tolist()}
    neighbors = heavy_neighbors(s)
    hydrogens = Hydrogens(s, active)
    found = _Found(s, xyz)
    _hbonds(found, q, p, neighbors, bonded, hydrogens)
    _charged(found, q.positive, p.negative, SALT_BRIDGE)
    _charged(found, q.negative, p.positive, SALT_BRIDGE)
    _stacking(found, q.rings, p.rings)
    _cation_pi(found, q.positive, p.rings, query_is_cation=True)
    _cation_pi(found, p.positive, q.rings, query_is_cation=False)
    _hydrophobic(found, q.hydrophobic, p.hydrophobic, bonded)
    _halogens(found, q.halogens, p.acceptors | p.waters, neighbors, query_is_donor=True)
    _halogens(found, p.halogens, q.acceptors | q.waters, neighbors, query_is_donor=False)
    _metals(found, q, p)
    _water_bridges(found, q, p, query, neighbors, hydrogens)
    _clashes(found, with_hydrogens, near & ~with_hydrogens, q, p)
    return found.result()


def find_in_protein(
    structure: Structure,
    query: np.ndarray,
    active: np.ndarray | None = None,
    model: int = 0,
) -> Interactions:
    """The protein's own interactions that the ``query`` atoms (a bool mask) take part in:
    among the query's residues, and from them to the other amino acids near, of any chain.

    The rules are :func:`find`'s, metal and halogen contacts aside. Each contact is given once.
    Those inside one residue are left out, and so are hydrophobic contacts of two residues
    bonded to each other, whose carbons are always close."""
    s = structure
    if active is None:
        active = s.active()
    amino = s.res_kind[s.residue_of] == AMINO
    with_hydrogens = query & active & amino
    query = with_hydrogens & (s.element != 1)
    if not query.any():
        return Interactions.empty()
    water = s.res_kind[s.residue_of] == WATER
    around = (query | nearby(s, query, active, model)) & (amino | water) & active
    q, p = features(s, query, active, model), features(s, around, active, model)
    bonded = {tuple(sorted(pair)) for pair in s.bonds.tolist()}
    neighbors = heavy_neighbors(s)
    hydrogens = Hydrogens(s, active)
    found = _Found(s, s.xyz(model).astype(np.float64))
    _hbonds(found, q, p, neighbors, bonded, hydrogens)
    _charged(found, q.positive, p.negative, SALT_BRIDGE)
    _charged(found, q.negative, p.positive, SALT_BRIDGE)
    _stacking(found, q.rings, p.rings)
    _cation_pi(found, q.positive, p.rings, query_is_cation=True)
    _cation_pi(found, p.positive, q.rings, query_is_cation=False)
    _hydrophobic(found, q.hydrophobic, p.hydrophobic, bonded)
    _water_bridges(found, q, p, query, neighbors, hydrogens, within=True)
    _clashes(found, with_hydrogens, around, q, p)
    return _once_each(s, found.result(), p)


def _once_each(s: Structure, found: Interactions, p: Features) -> Interactions:
    """*found* without contacts inside a residue, or hydrophobic ones between bonded residues,
    and with a contact found from both its ends kept once: the shorter, where the two ends
    chose different atoms of the same two groups."""
    ends = s.residue_of[s.bonds]
    linked = {(int(a), int(b)) for a, b in np.sort(ends, axis=1).tolist() if a != b}

    def group(kind: int, atom: int) -> tuple[int, int]:
        """What a kind has one line for at this end: a residue, a charged group or an atom."""
        if kind in (HYDROPHOBIC, CLASH):
            return 0, int(s.residue_of[atom])
        if kind in (SALT_BRIDGE, CATION_PI):
            for sign, charged in ((1, p.positive), (2, p.negative)):
                if atom in charged:
                    return sign, charged[atom]
        return 3, atom

    kept: dict[tuple, int] = {}
    for k in np.argsort(found.distance, kind="stable").tolist():
        kind, a, b = int(found.kind[k]), int(found.a[k]), int(found.b[k])
        residues = tuple(sorted((int(s.residue_of[a]), int(s.residue_of[b]))))
        if residues[0] == residues[1] or (kind == HYDROPHOBIC and residues in linked):
            continue
        kept.setdefault((kind, *sorted((group(kind, a), group(kind, b)))), k)
    return found.subset(np.array(sorted(kept.values()), np.int64))


def _clashes(found: _Found, mine: np.ndarray, theirs: np.ndarray, q: Features, p: Features) -> None:
    """The clashes of the *mine* atoms with the *theirs* atoms, hydrogens included (see the
    module notes): the worst per pair of residues, each as deep as its shells overlap."""
    s, xyz = found.s, found.xyz
    here, there = np.flatnonzero(mine), np.flatnonzero(theirs)
    if not len(here) or not len(there):
        return
    radii = vdw_radii(s.element).astype(np.float64)
    bondable = _bondable(s, q, p)
    drawn = {(min(a, b), max(a, b)) for kind, a, b, *_rest in found.rows
             if kind in (HBOND, SALT_BRIDGE, HALOGEN, METAL)}  # fmt: skip
    metal = np.isin(s.element, list(METALS))
    close = _within_bonds(s, here, CLASH_BONDS)
    tree = cKDTree(xyz[there])
    reach = radii[here].max() + radii[there].max() - CLASH_OVERLAP
    best: dict[tuple[int, int], tuple[float, int, int]] = {}
    for i in here.tolist():
        if metal[i]:
            continue
        for h in tree.query_ball_point(xyz[i], reach):
            j = int(there[h])
            pair = (min(i, j), max(i, j))
            if i == j or metal[j] or pair in drawn or j in close[i]:
                continue
            residues = (int(s.residue_of[i]), int(s.residue_of[j]))
            if residues[0] == residues[1]:
                continue
            allowed = CLASH_OVERLAP
            if i in bondable and j in bondable:
                allowed += CLASH_POLAR_ALLOWANCE
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            deep = float(radii[i] + radii[j] - d)
            key = (min(residues), max(residues))
            if deep >= allowed and (key not in best or deep > best[key][0]):
                best[key] = (deep, i, j)
    for deep, i, j in best.values():
        found.add(CLASH, i, j, score=strength(CLASH, deep))


def _bondable(s: Structure, q: Features, p: Features) -> set[int]:
    """The atoms a hydrogen bond could have been made at: the donors and acceptors of both
    sides, the waters, and the hydrogens on them, which is where such a bond comes closest."""
    polar = q.donors | q.acceptors | q.waters | p.donors | p.acceptors | p.waters
    hydrogen = s.element == 1
    for a, b in s.bonds.tolist():
        for heavy, light in ((a, b), (b, a)):
            if hydrogen[light] and heavy in polar:
                polar.add(light)
    return polar


def _within_bonds(s: Structure, atoms: np.ndarray, bonds: int) -> dict[int, set[int]]:
    """Per atom of *atoms*, those no more than *bonds* bonds away (itself included)."""
    graph: dict[int, list[int]] = {}
    for a, b in s.bonds.tolist():
        graph.setdefault(a, []).append(b)
        graph.setdefault(b, []).append(a)
    out: dict[int, set[int]] = {}
    for start in atoms.tolist():
        seen = {start}
        edge = [start]
        for _step in range(bonds):
            edge = [n for atom in edge for n in graph.get(atom, ()) if n not in seen]
            seen.update(edge)
        out[start] = seen
    return out


def between_backbones(structure: Structure, found: Interactions) -> np.ndarray:
    """Which of *found* are hydrogen bonds from one amino acid's backbone to another's: those
    that hold helices and sheets together."""
    s = structure
    backbone = np.isin(s.name, ("N", "O", "OXT")) & (s.res_kind[s.residue_of] == AMINO)
    return (found.kind == HBOND) & backbone[found.a] & backbone[found.b]


class _Found:
    def __init__(self, structure: Structure, xyz: np.ndarray) -> None:
        self.s = structure
        self.xyz = xyz
        self.rows: list[tuple[int, int, int, np.ndarray, np.ndarray, float, float, float]] = []

    def add(self, kind: int, a: int, b: int, start=None, end=None, distance=None,
            angle: float | None = None, typical: float | None = None,
            energy: float = float("nan"), score: float | None = None) -> None:  # fmt: skip
        """*start* and *end* move where the line is drawn (a ring's center, a hydrogen bond's
        hydrogen); *distance* is what it measures, the length of the line by default; *angle*
        and *typical* go to its :func:`strength`, which *score* gives ready-made instead;
        *energy* is a hydrogen bond's, kcal/mol."""
        start = self.xyz[a] if start is None else start
        end = self.xyz[b] if end is None else end
        length = float(np.linalg.norm(end - start)) if distance is None else float(distance)
        if score is None:
            score = strength(kind, length, angle, typical)
        self.rows.append((kind, a, b, start, end, length, score, energy))

    def result(self) -> Interactions:
        if not self.rows:
            return Interactions.empty()
        kind, a, b, start, end, distance, score, energy = zip(*self.rows, strict=True)
        start, end = np.array(start, np.float32), np.array(end, np.float32)
        return Interactions(np.array(kind, np.int8), np.array(a, np.int64),
                            np.array(b, np.int64), start, end,
                            np.array(distance, np.float32),
                            np.array(score, np.float32),
                            np.array(energy, np.float32))  # fmt: skip


def _pairs(xyz, first, second, cutoff: float):
    """(i, j, distance) for atoms of ``first`` and ``second`` closer than ``cutoff``."""
    first, second = sorted(first), sorted(second)
    if not first or not second:
        return
    a, b = np.array(first), np.array(second)
    tree = cKDTree(xyz[b])
    for k, hits in enumerate(tree.query_ball_point(xyz[a], cutoff)):
        for h in hits:
            yield int(a[k]), int(b[h]), float(np.linalg.norm(xyz[a[k]] - xyz[b[h]]))


def _angle(a, b, c) -> float:
    """The angle at ``b`` in degrees."""
    u, v = a - b, c - b
    cos = u @ v / max(np.linalg.norm(u) * np.linalg.norm(v), 1e-9)
    return float(np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))))


def _points_at(xyz, neighbors, atom: int, partner: int) -> bool:
    """Whether ``atom``'s hydrogen or lone pair can point at ``partner``: with one heavy
    neighbor, the partner is more than 90° from it; with more, the partner is within 50° of
    the direction away from them all (the bisector, where an sp2 N–H or lone pair points)."""
    near = neighbors.get(atom, ())
    if len(near) == 1:
        return _angle(xyz[near[0]], xyz[atom], xyz[partner]) > HBOND_NEIGHBOR_ANGLE
    if not near:
        return True
    away = xyz[atom] - xyz[list(near)]
    away /= np.maximum(np.linalg.norm(away, axis=1, keepdims=True), 1e-9)
    direction = away.sum(axis=0)
    if np.linalg.norm(direction) < 0.2:  # planar with three neighbors: nothing to give
        return False
    return _angle(xyz[atom] + direction, xyz[atom], xyz[partner]) <= HBOND_BISECTOR_ANGLE


def _donor_hydrogen(xyz, hydrogens: Hydrogens, donor: int, acceptor: int) -> int | None:
    """The donor's hydrogen pointing at *acceptor*: the one with the straightest D–H···A
    within reach, or None when it has none close enough."""
    best, straightest = None, HBOND_DHA_MIN
    for h in hydrogens.on(donor):
        if np.linalg.norm(xyz[h] - xyz[acceptor]) > HBOND_H_MAX:
            continue
        angle = _angle(xyz[donor], xyz[h], xyz[acceptor])
        if angle >= straightest:
            best, straightest = h, angle
    return best


def _free_rotor(s: Structure, neighbors, hydrogens: Hydrogens, donor: int) -> bool:
    """Whether *donor*'s hydrogens turn freely about its one bond: a hydroxyl or thiol (O or
    S with one heavy neighbor), or an ammonium (N with one heavy neighbor and three H). Their
    hydrogens are placed by a guess or a docking program, not seen, so they decide nothing."""
    if len(neighbors[donor]) != 1:
        return False
    element = int(s.element[donor])
    return element in (8, 16) or (element == 7 and len(hydrogens.on(donor)) >= 3)


def _ks_energy(xyz, neighbors, acceptor: int, hydrogen: int, donor: int) -> float:
    """:func:`hbond_energy` for this bond, or ``nan`` when the acceptor has no heavy neighbor
    to stand behind it (a lone water oxygen, an ion)."""
    behind = neighbors.get(acceptor, ())
    if not len(behind):
        return float("nan")
    nearest = min(behind, key=lambda c: float(np.linalg.norm(xyz[c] - xyz[hydrogen])))
    return hbond_energy(xyz[acceptor], xyz[nearest], xyz[hydrogen], xyz[donor])


def _hbonds(found: _Found, q: Features, p: Features, neighbors, bonded, hydrogens) -> None:
    xyz = found.xyz
    seen: set[tuple[int, int]] = set()
    for donors, acceptors in ((q.donors, p.acceptors), (q.acceptors, p.donors)):
        query_donates = donors is q.donors
        for i, j, d in _pairs(xyz, donors, acceptors, HBOND_MAX):
            if (d < HBOND_MIN or (min(i, j), max(i, j)) in bonded or (i, j) in seen
                    or found.s.res_kind[found.s.residue_of[j]] == WATER):  # fmt: skip
                continue
            donor, acceptor = (i, j) if query_donates else (j, i)
            if not _points_at(xyz, neighbors, acceptor, donor):
                continue  # no lone pair to offer
            if hydrogens.on(donor):
                h = _donor_hydrogen(xyz, hydrogens, donor, acceptor)
                if h is not None:
                    # the line starts where the bond does: at the hydrogen
                    start, end = (xyz[h], xyz[j]) if query_donates else (xyz[i], xyz[h])
                    seen.add((i, j))
                    angle = _angle(xyz[donor], xyz[h], xyz[acceptor])
                    found.add(HBOND, i, j, start, end, distance=d, angle=angle,
                              energy=_ks_energy(xyz, neighbors, acceptor, h, donor))  # fmt: skip
                    continue
                if not _free_rotor(found.s, neighbors, hydrogens, donor):
                    continue
                # a hydroxyl or an ammonium spins: where its hydrogen happens to sit is no
                # reason against the bond, so the heavy atoms decide, as with no hydrogens
            elif hydrogens.protonated(donor):
                continue  # its residue has hydrogens and this atom none: not a donor here
            if _points_at(xyz, neighbors, donor, acceptor):
                seen.add((i, j))
                found.add(HBOND, i, j)


def _charged(found: _Found, mine: dict[int, int], theirs: dict[int, int], kind: int) -> None:
    """The closest pair per pair of charged groups, unless one of that pair's atoms already
    makes a hydrogen bond with the other group: then the hydrogen bond is the contact, drawn
    once, and this leaves the ionic line out (:func:`_hbonds` runs first)."""
    hbonded = {(a, b) for k, a, b, *_rest in found.rows if k == HBOND}
    best: dict[tuple[int, int], tuple[float, int, int]] = {}
    drawn: set[tuple[int, int]] = set()
    for i, j, d in _pairs(found.xyz, mine, theirs, SALT_BRIDGE_MAX):
        key = (mine[i], theirs[j])
        if (i, j) in hbonded:
            drawn.add(key)
        elif key not in best or d < best[key][0]:
            best[key] = (d, i, j)
    for key, (_d, i, j) in best.items():
        if key not in drawn:
            found.add(kind, i, j)


def _ring_geometry(xyz, ring: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    points = xyz[list(ring)]
    center = points.mean(axis=0)
    normal = np.linalg.svd(points - center)[2][2]
    return center, normal


def _offset(point, center, normal) -> float:
    """How far ``point`` is from the ring's axis."""
    v = point - center
    return float(np.linalg.norm(v - (v @ normal) * normal))


def _stacking(found: _Found, mine, theirs) -> None:
    xyz = found.xyz
    if not mine or not theirs:
        return
    rings = [_ring_geometry(xyz, r) for r in theirs]
    tree = cKDTree(np.array([center for center, _normal in rings]))
    for ring in mine:
        c1, n1 = _ring_geometry(xyz, ring)
        for k in sorted(tree.query_ball_point(c1, PI_STACK_MAX + 0.01)):
            other, (c2, n2) = theirs[k], rings[k]
            d = float(np.linalg.norm(c2 - c1))
            if d > PI_STACK_MAX:
                continue
            angle = float(np.degrees(np.arccos(min(abs(float(n1 @ n2)), 1.0))))
            offset = min(_offset(c2, c1, n1), _offset(c1, c2, n2))
            if offset <= PI_OFFSET_MAX and (angle < PI_PARALLEL or angle > PI_T_SHAPED):
                typical = PI_FACE if angle < PI_PARALLEL else PI_EDGE
                found.add(PI_STACK, ring[0], other[0], c1, c2, typical=typical)


def _cation_pi(found: _Found, cations: dict[int, int], rings, query_is_cation: bool) -> None:
    xyz = found.xyz
    if not cations or not rings:
        return
    best: dict[tuple[int, tuple], tuple[float, int]] = {}
    charged = list(cations.items())
    tree = cKDTree(xyz[list(cations)])
    for ring in rings:
        center, normal = _ring_geometry(xyz, ring)
        for k in sorted(tree.query_ball_point(center, CATION_PI_MAX + 0.01)):
            atom, group = charged[k]
            d = float(np.linalg.norm(xyz[atom] - center))
            if d <= CATION_PI_MAX and _offset(xyz[atom], center, normal) <= PI_OFFSET_MAX:
                key = (group, ring)
                if key not in best or d < best[key][0]:
                    best[key] = (d, atom)
    for (_group, ring), (_d, atom) in best.items():
        center = _ring_geometry(xyz, ring)[0]
        if query_is_cation:
            found.add(CATION_PI, atom, ring[0], None, center)
        else:
            found.add(CATION_PI, ring[0], atom, center, None)


def _hydrophobic(found: _Found, mine, theirs, bonded) -> None:
    """The closest pair of carbons (or halogens) per residue pair, but none for two residues
    already π-stacked: their rings' carbons are the stack, drawn once, center to center."""
    s = found.s
    stacked = {(int(s.residue_of[a]), int(s.residue_of[b]))
               for kind, a, b, *_rest in found.rows if kind == PI_STACK}  # fmt: skip
    best: dict[tuple[int, int], tuple[float, int, int]] = {}
    for i, j, d in _pairs(found.xyz, mine, theirs, HYDROPHOBIC_MAX):
        if (min(i, j), max(i, j)) in bonded:
            continue
        key = (int(s.residue_of[i]), int(s.residue_of[j]))
        if key in stacked:
            continue
        if key not in best or d < best[key][0]:
            best[key] = (d, i, j)
    for _d, i, j in best.values():
        found.add(HYDROPHOBIC, i, j)


def _halogens(found: _Found, halogens, acceptors, neighbors, query_is_donor: bool) -> None:
    xyz = found.xyz
    for x, a, _d in _pairs(xyz, halogens, acceptors, HALOGEN_MAX):
        carbons = [n for n in neighbors.get(x, ()) if found.s.element[n] == 6]
        angle = _angle(xyz[carbons[0]], xyz[x], xyz[a]) if carbons else 0.0
        if angle >= HALOGEN_ANGLE:
            found.add(HALOGEN, *((x, a) if query_is_donor else (a, x)), angle=angle)


def _metals(found: _Found, q: Features, p: Features) -> None:
    s = found.s
    ligating = (s.element == 7) | (s.element == 8) | (s.element == 16)
    mine = {i for i in q.donors | q.acceptors | q.waters | q.negative.keys() if ligating[i]}
    theirs = {i for i in p.donors | p.acceptors | p.waters | p.negative.keys() if ligating[i]}
    for i, j, _d in _pairs(found.xyz, q.metals, theirs, METAL_MAX):
        found.add(METAL, i, j)
    for i, j, _d in _pairs(found.xyz, mine, p.metals, METAL_MAX):
        found.add(METAL, i, j)


def _water_bridges(
    found: _Found,
    q: Features,
    p: Features,
    query: np.ndarray,
    neighbors,
    hydrogens: Hydrogens,
    within: bool = False,
) -> None:
    """A water hydrogen-bonded to both the query and a non-water partner. Each leg is a
    hydrogen bond in reach (:data:`HBOND_MIN` to :data:`WATER_MAX`) whose polar end can point
    at the water: a donor's hydrogen at D–H···O of at least :data:`WATER_THETA_MIN`, or with no
    such hydrogen (none placed, or a hydroxyl's that turns) its heavy atoms as for a hydrogen
    bond; an acceptor's lone pair. The angle at the water between the two legs' ends (the
    donor's hydrogen where it gave one) lies between :data:`WATER_OMEGA_MIN` and
    :data:`WATER_OMEGA_MAX` (PLIP's). Each leg is drawn once, however many bridges share it.
    *within* takes partners in the query too, in another residue than the bridge's first end."""
    s = found.s
    xyz = found.xyz
    partners = {i for i in p.donors | p.acceptors
                if s.res_kind[s.residue_of[i]] not in (WATER, ADDITIVE)}  # fmt: skip

    def legs(polar: set[int], donors: set[int], acceptors: set[int]):
        """water → [(atom, where its end is for the angle)]"""
        out: dict[int, list[tuple[int, np.ndarray]]] = {}
        for i, w, d in _pairs(xyz, polar, p.waters, WATER_MAX):
            if d < HBOND_MIN or query[w]:
                continue
            end = _leg_end(found, neighbors, hydrogens, i, w, i in donors, i in acceptors)
            if end is not None:
                out.setdefault(w, []).append((i, end))
        return out

    mine = legs(q.donors | q.acceptors, q.donors, q.acceptors)
    if not mine:
        return
    theirs = legs({i for i in partners if within or not query[i]}, p.donors, p.acceptors)
    drawn: set[tuple[int, int]] = set()
    for w, near in mine.items():
        for j, j_end in theirs.get(w, []):
            for i, i_end in near:
                if within and s.residue_of[i] == s.residue_of[j]:
                    continue
                omega = _angle(i_end, xyz[w], j_end)
                if not WATER_OMEGA_MIN < omega < WATER_OMEGA_MAX:
                    continue
                for a, b in ((i, w), (w, j)):
                    if (a, b) not in drawn:
                        drawn.add((a, b))
                        found.add(WATER_BRIDGE, a, b)


def _leg_end(
    found: _Found,
    neighbors,
    hydrogens: Hydrogens,
    atom: int,
    water: int,
    donor: bool,
    acceptor: bool,
) -> np.ndarray | None:
    """Where a water bridge's leg from *atom* ends for the angle at the water: its hydrogen
    when it donates through one, else the atom itself; None when it makes no hydrogen bond
    with the water."""
    xyz = found.xyz
    if donor:
        best, straightest = None, WATER_THETA_MIN
        for h in hydrogens.on(atom):
            angle = _angle(xyz[atom], xyz[h], xyz[water])
            if angle >= straightest:
                best, straightest = h, angle
        if best is not None:
            return xyz[best]
        if hydrogens.on(atom):
            # its hydrogens point elsewhere: no bond, unless they spin (a hydroxyl)
            heavy = _free_rotor(found.s, neighbors, hydrogens, atom)
        else:
            heavy = not hydrogens.protonated(atom)  # no hydrogens placed on its residue
        if heavy and _points_at(xyz, neighbors, atom, water):
            return xyz[atom]
    if acceptor and _points_at(xyz, neighbors, atom, water):
        return xyz[atom]
    return None


def nearby(
    structure: Structure,
    query: np.ndarray,
    active: np.ndarray | None = None,
    model: int = 0,
    distance: float = NEAR,
) -> np.ndarray:
    """The mask of the active atoms outside *query* within *distance* of one of its atoms: the
    partners :func:`find` looks at, and the pocket a pharmacophore's exclusion spheres come
    from."""
    s = structure
    if active is None:
        active = s.active()
    xyz = s.xyz(model).astype(np.float64)
    others = np.flatnonzero(~query & active)
    near = np.zeros(s.n_atoms, bool)
    if not others.size or not query.any():
        return near
    tree = cKDTree(xyz[others])
    for hits in tree.query_ball_point(xyz[query], distance):
        near[others[hits]] = True
    return near


def ligand_query(structure: Structure, residue: int) -> np.ndarray:
    """The mask of one residue's atoms, the usual query."""
    mask = np.zeros(structure.n_atoms, bool)
    mask[structure.atoms_of(residue)] = True
    return mask
