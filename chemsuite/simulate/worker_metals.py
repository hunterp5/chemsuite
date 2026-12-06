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

"""The metal sites of an MD run, in the worker (MD_PLAN decision 4 and D6).

Part of the script :mod:`.worker` assembles: :mod:`.worker_md` puts this text before its own,
so ``md`` can call it. Each transition metal is given one of two treatments:

- **restrain** (D6, stage 1): held by its contacts, each kept near its starting length, and
  every other N, O or S kept out of its first shell. The geometry is imposed, not simulated.
- **model** (D6, stage 2): simulated, with nothing holding it. The ``plain`` model is the force
  field's own 12-6 ion; ``1264`` is Li and Merz's 12-6-4 ion, which adds an r⁻⁴ attraction
  between the metal and every atom, scaled by that atom's polarizability (below). A site is
  modeled only when the run asks for models, its element is validated for the model
  (``spec.VALIDATED_METALS``) and the model has the ion at its charge, and never when a ligand is
  among its contacts; the review's ``model_every_metal`` models every site the model has, to
  measure what it does.

Every site's first shell is watched at each report, the solvent included (the frames may be
stripped of it): how many N, O and S are within 2.9 Å, the nearest one that was not a contact
at the start, and the length of each starting contact.

Nothing here is imported by the app: the text is sent to the worker's interpreter.
"""

from __future__ import annotations

from .spec import KCAL_PER_A2

#: a held metal site (MD_PLAN decision 4, interim). Each contact is free within
#: :data:`METAL_TOLERANCE` (nm) of its starting length and pulled back past it with
#: :data:`METAL_HOLD` (kJ/mol/nm², 500 kcal/mol/Å²): a contact that breathes, not a bond. The
#: ion's own charge pulls each contact in (10 to 15 kcal/mol/Å at 0.2 Å past the tolerance), so
#: at 50 kcal/mol/Å² the M5b run's Zn, Ni and Co contacts came 0.3 to 1.0 Å in, carboxylate O to
#: 1.65 Å; at 500 the excess is a few hundredths of an Å, and a Zn–O spring's period (~50 fs)
#: is still a dozen 4 fs steps. Every other N, O or S is kept beyond :data:`METAL_WALL` (nm),
#: the 2.9 Å inside which Prepare calls an atom a contact (``prepare.hydrogens.METAL_CONTACT``),
#: by a wall stiff enough to win against a +2 charge's pull on a water's oxygen
#: (:data:`METAL_WALL_K`, 1000 kcal/mol/Å²): that pull is what makes a bare ion overbind.
METAL_HOLD = 500.0 * KCAL_PER_A2
METAL_TOLERANCE = 0.02
METAL_WALL = 0.29
METAL_WALL_K = 1000.0 * KCAL_PER_A2
METAL_HOLD_ENERGY = "0.5*k_metal*max(0, abs(r-r0)-tolerance)^2"
METAL_WALL_ENERGY = "0.5*k_wall*min(0, r-r_wall)^2"

#: Li and Merz's 12-6-4 divalent ions for TIP3P water, by (atomic number, charge): Rmin/2 (Å),
#: ε (kcal/mol) and κ (Å⁻²), as Table 2 of Li P, Merz KM Jr, J. Chem. Theory Comput. 2014, 10,
#: 289–297 (doi:10.1021/ct400751u) gives them, typed from the paper (the user's call,
#: 2026-12-06: the numbers from the publications, no AmberTools or ParmEd file copied). A pair's
#: r⁻⁴ term is −C4/r⁴ with C4 = 2κ·ε_ij·Rmin_ij⁶ (the paper's eq. 4), the pair's Rmin and ε by
#: the Lorentz–Berthelot rules against TIP3P's oxygen. Fe²⁺ only: Prepare's FE is Fe³⁺, whose
#: 12-6-4 set (Li, Song and Merz, J. Phys. Chem. B 2015) is not here, so it is held.
ION_1264 = {
    (30, 2): (1.455, 0.02662782, 1.623),  # Zn²⁺
    (28, 2): (1.431, 0.02133669, 1.742),  # Ni²⁺
    (27, 2): (1.458, 0.02735051, 1.442),  # Co²⁺
    (29, 2): (1.476, 0.03198620, 1.789),  # Cu²⁺
    (26, 2): (1.457, 0.02710805, 1.128),  # Fe²⁺
    (25, 2): (1.485, 0.03450196, 0.851),  # Mn²⁺
    (48, 2): (1.535, 0.05102457, 0.811),  # Cd²⁺
}
#: TIP3P's oxygen (Jorgensen et al. 1983, as Amber and OpenMM's ``amber14/tip3p.xml`` have it):
#: Rmin/2 (Å) and ε (kcal/mol), the water C4 was fitted against
TIP3P_OXYGEN = (1.7683, 0.1520)
#: Å³: a water's polarizability, put on its oxygen, which is how C4 was fitted (Eisenberg and
#: Kauzmann, *The Structure and Properties of Water*); another atom's C4 is the water's scaled by
#: its polarizability over this
WATER_POLARIZABILITY = 1.444
#: Å³, an atom's polarizability for its C4 term, by element and hybridization: Miller, J. Am.
#: Chem. Soc. 1990, 112, 8533 (H, C, N, O, P, S); Applequist et al., J. Am. Chem. Soc. 1972, 94,
#: 2952 (halogens); Sangster and Atwood, J. Phys. C 1978, 11, 1541 (ions). These are the sources
#: Amber's 12-6-4 table cites for each. A hydrogen on an oxygen has none, as Amber keeps it (its
#: 12-6 has no size either), and so do a water's hydrogens and every metal.
POLARIZABILITY = {
    "H": 0.387,
    "C_sp3": 1.061, "C_sp2": 1.352, "C_sp": 1.283,
    "N": 1.090,
    "O_sp2": 0.569, "O_sp3": 0.637,
    "P": 1.538, "S": 3.000,
    "F": 0.32, "Cl": 1.91, "Br": 2.88, "I": 4.69,
    "Na+": 0.2495, "K+": 1.0571, "Cl-": 3.2350, "Br-": 4.5330,
}  # fmt: skip
#: kJ/mol·nm⁴ in one kcal/mol·Å⁴
KCAL_A4 = 4.184e-4
C4_ENERGY = "-(c1*a2 + c2*a1)/r^4"


def c4_water(z: int, charge: int) -> float:
    """C4 between the ion (*z*, *charge*) and TIP3P's oxygen, in kcal/mol·Å⁴."""
    rmin_half, epsilon, kappa = ION_1264[(z, charge)]
    rmin = rmin_half + TIP3P_OXYGEN[0]
    return 2.0 * kappa * (epsilon * TIP3P_OXYGEN[1]) ** 0.5 * rmin**6


#: kcal/mol·Å⁴, each ion's C4 against TIP3P's oxygen (:func:`c4_water`)
C4_WATER = {key: c4_water(*key) for key in ION_1264}

_SCRIPT = r'''
# -- metal sites --------------------------------------------------------------------------------
RESTRAIN, MODEL = "restrain", "model"
PLAIN, C1264 = "plain", "1264"
#: Å: an N, O or S this near a metal is in its first shell (Prepare's METAL_CONTACT)
SHELL = 2.9
POLAR = (7, 8, 16)


def _metal_sites(spec, protocol, contacts):
    """The transition metals of *spec*, each as ``{"label", "atom", "partners", "molecules",
    "treatment"}``: its starting contacts (from *contacts*, pairs of atom indices), the
    molecules among them, and whether it is restrained or modeled (the module docstring).
    Refused by name: every metal when the run refuses metals, and a metal to be restrained with
    no contact to hold it."""
    rows = spec["residues"]
    element = spec["atoms"]["element"]
    mode = protocol.get("metals") or RESTRAIN
    every = bool(protocol.get("model_every_metal"))
    model = protocol.get("metal_model") or PLAIN
    formal = spec["atoms"]["formal"]
    validated = {int(e) for e in protocol.get("validated_metals") or ()}
    owner = {}
    for r in range(len(rows["kind"])):
        for i in range(rows["first"][r], rows["first"][r] + rows["count"][r]):
            owner[i] = r
    held = {}
    for m, j in contacts:
        if m not in owner or j not in owner or element[m] not in METALS:
            raise ValueError("a metal contact names an atom that is not a metal's or not there")
        held.setdefault(m, []).append(j)
    sites, found = [], []
    for r, kind in enumerate(rows["kind"]):
        if kind != ION_KIND:
            continue
        first = rows["first"][r]
        for i in range(first, first + rows["count"][r]):
            if element[i] not in METALS:
                continue
            label = rows["label"][r]
            partners = held.get(i, [])
            molecules = sorted({rows["label"][owner[j]] for j in partners
                                if rows["kind"][owner[j]] == MOLECULE_KIND})
            if mode == "refuse":
                found.append((label, "a transition metal needs a bonded force-field model "
                                     "before it can be run, which chemsuite does not have yet"))
                continue
            has = model != C1264 or (element[i], formal[i]) in ION_1264
            if mode == MODEL and has and (every or (element[i] in validated and not molecules)):
                treatment = MODEL
            elif partners:
                treatment = RESTRAIN
            else:
                found.append((label, "a transition metal with no contact to hold it cannot be "
                                     "run: chemsuite has no model of one moving freely"))
                continue
            sites.append({"label": label, "atom": i, "partners": partners,
                          "molecules": molecules, "treatment": treatment})
    if found:
        raise Problems(found)
    return sites


def _metal_reply(sites, model, watch):
    """The reply's ``metals``: each site, how it was treated, and its watch."""
    out = []
    for site in sites:
        entry = {"label": site["label"], "contacts": len(site["partners"]),
                 "molecules": site["molecules"], "treatment": site["treatment"]}
        if site["treatment"] == MODEL:
            entry["model"] = model
        if watch is not None:
            entry["watch"] = watch.of(site["label"])
        out.append(entry)
    return out


def _hold_metals(system, spec, contacts, start, box):
    """Add the held metal sites to *system*: each contact in *contacts* kept near its length at
    *start* (a flat list in angstroms), and every other N, O or S, waters' included, kept out
    of each metal's first shell. Both forces are in group 1 with the other restraints, out of
    the energies reported; the wall takes the nonbonded cutoff and exclusions, as OpenMM needs
    of forces that share a neighbour list."""
    import openmm

    def at(i):
        return [start[3 * i + a] / NM for a in range(3)]

    def length(i, j):
        a, b = at(i), at(j)
        return sum((a[k] - b[k]) ** 2 for k in range(3)) ** 0.5

    hold = openmm.CustomBondForce(METAL_HOLD_ENERGY)
    hold.addGlobalParameter("k_metal", METAL_HOLD)
    hold.addGlobalParameter("tolerance", METAL_TOLERANCE)
    hold.addPerBondParameter("r0")
    for i, j in contacts:
        hold.addBond(i, j, [length(i, j)])
    hold.setUsesPeriodicBoundaryConditions(box is not None)
    hold.setForceGroup(1)
    system.addForce(hold)

    nonbonded = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
    wall = openmm.CustomNonbondedForce(METAL_WALL_ENERGY)
    wall.addGlobalParameter("k_wall", METAL_WALL_K)
    wall.addGlobalParameter("r_wall", METAL_WALL)
    for _ in range(system.getNumParticles()):
        wall.addParticle([])
    for k in range(nonbonded.getNumExceptions()):
        i, j, *_ = nonbonded.getExceptionParameters(k)
        wall.addExclusion(i, j)
    if box is not None:
        wall.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffPeriodic)
    else:
        wall.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffNonPeriodic)
    wall.setCutoffDistance(nonbonded.getCutoffDistance())
    element = spec["atoms"]["element"]
    polar = [i for i, e in enumerate(element) if e in POLAR]
    partners = {}
    for m, j in contacts:
        partners.setdefault(m, set()).add(j)
    for m, mine in partners.items():
        wall.addInteractionGroup([m], [i for i in polar if i not in mine])
    wall.setForceGroup(1)
    system.addForce(wall)


def _polarizabilities(spec):
    """Each atom's polarizability (Å³) for the 12-6-4 term: :data:`POLARIZABILITY` by element,
    a carbon's and an oxygen's by how many neighbours it has, a water's on its oxygen."""
    element = spec["atoms"]["element"]
    formal = spec["atoms"]["formal"]
    rows = spec["residues"]
    n = len(element)
    neighbours = [[] for _ in range(n)]
    triple = set()
    for i, j, order in spec["bonds"]:
        neighbours[i].append(j)
        neighbours[j].append(i)
        if order == 3:
            triple.update((i, j))
    water = set()
    for r, kind in enumerate(rows["kind"]):
        if kind == WATER_KIND:
            water.update(range(rows["first"][r], rows["first"][r] + rows["count"][r]))
    symbols = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl", 35: "Br",
               53: "I"}
    ions = {(11, 1): "Na+", (19, 1): "K+", (17, -1): "Cl-", (35, -1): "Br-"}
    out = []
    for i in range(n):
        z = element[i]
        if i in water:
            out.append(WATER_POLARIZABILITY if z == 8 else 0.0)
            continue
        if not neighbours[i] and (z, formal[i]) in ions:
            out.append(POLARIZABILITY[ions[(z, formal[i])]])
            continue
        name = symbols.get(z)
        if name == "H":
            on_oxygen = any(element[j] == 8 for j in neighbours[i])
            out.append(0.0 if on_oxygen else POLARIZABILITY["H"])
        elif name == "C":
            kind = "C_sp" if i in triple else ("C_sp3" if len(neighbours[i]) == 4 else "C_sp2")
            out.append(POLARIZABILITY[kind])
        elif name == "O":
            out.append(POLARIZABILITY["O_sp3" if len(neighbours[i]) >= 2 else "O_sp2"])
        elif name is not None:
            out.append(POLARIZABILITY[name])
        else:
            out.append(0.0)  # a metal, or an element no source here gives
    return out


def _add_1264(system, spec, modeled, box):
    """Make each atom in *modeled* (metals) Li and Merz's 12-6-4 ion: its 12-6 size and depth in
    the ``NonbondedForce`` set to the model's, and an r⁻⁴ attraction to every other atom added
    (:data:`C4_ENERGY`), with the nonbonded cutoff and exclusions, in force group 0 with the
    rest of the physics."""
    import openmm

    nonbonded = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
    element = spec["atoms"]["element"]
    formal = spec["atoms"]["formal"]
    alpha = _polarizabilities(spec)
    per = {}
    for m in modeled:
        rmin_half, epsilon, _kappa = ION_1264[(element[m], formal[m])]
        charge, _sigma, _epsilon = nonbonded.getParticleParameters(m)
        sigma = 2.0 * rmin_half / 2.0 ** (1.0 / 6.0) / NM
        nonbonded.setParticleParameters(m, charge, sigma, epsilon * 4.184)
        # per unit polarizability, so that the pair's C4 is this times the other atom's
        per[m] = C4_WATER[(element[m], formal[m])] / WATER_POLARIZABILITY * KCAL_A4
    force = openmm.CustomNonbondedForce(C4_ENERGY)
    force.addPerParticleParameter("c")
    force.addPerParticleParameter("a")
    for i in range(system.getNumParticles()):
        force.addParticle([per.get(i, 0.0), 0.0 if i in per else alpha[i]])
    for k in range(nonbonded.getNumExceptions()):
        i, j, *_ = nonbonded.getExceptionParameters(k)
        force.addExclusion(i, j)
    if nonbonded.getNonbondedMethod() == openmm.NonbondedForce.NoCutoff:
        force.setNonbondedMethod(openmm.CustomNonbondedForce.NoCutoff)
    elif box is not None:
        force.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffPeriodic)
    else:
        force.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffNonPeriodic)
    force.setCutoffDistance(nonbonded.getCutoffDistance())
    others = [i for i in range(system.getNumParticles()) if i not in per]
    force.addInteractionGroup(sorted(per), others)
    force.setForceGroup(0)
    system.addForce(force)


def _image(delta, box):
    """*delta* (n×3, Å) brought to its nearest periodic image in *box* (OpenMM's reduced
    vectors, Å, or None): the third vector first, as OpenMM does, which is exact for any
    distance under half the box's shortest width."""
    import numpy as np

    if box is None:
        return delta
    a, b, c = box
    delta = delta - np.outer(np.round(delta[:, 2] / c[2]), c)
    delta = delta - np.outer(np.round(delta[:, 1] / b[1]), b)
    return delta - np.outer(np.round(delta[:, 0] / a[0]), a)


class _Watch:
    """Each metal site's first shell, at every report: the module docstring's three numbers."""

    def __init__(self, element, sites, start):
        import numpy as np

        self.polar = np.array([i for i, e in enumerate(element) if e in POLAR], dtype=int)
        self.sites = sites
        xyz = np.asarray(start, dtype=float).reshape(-1, 3)
        self.samples = {}
        for site in sites:
            m, partners = site["atom"], site["partners"]
            r0 = np.linalg.norm(xyz[partners] - xyz[m], axis=1) if partners else []
            self.samples[site["label"]] = {
                "r0": [round(float(v), 3) for v in r0], "stages": [], "cn": [],
                "nearest_other": [], "contact_d": []}

    def take(self, context, stage):
        """Measure every site in *context*'s current positions, for *stage*."""
        import numpy as np
        from openmm import unit

        state = context.getState(getPositions=True)
        xyz = state.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        vectors = state.getPeriodicBoxVectors(asNumpy=True)
        box = None if vectors is None else vectors.value_in_unit(unit.angstrom)
        for site in self.sites:
            m, partners = site["atom"], site["partners"]
            d = np.linalg.norm(_image(xyz[self.polar] - xyz[m], box), axis=1)
            others = d[~np.isin(self.polar, partners)]
            kept = self.samples[site["label"]]
            kept["stages"].append(stage)
            kept["cn"].append(int((d < SHELL).sum()))
            kept["nearest_other"].append(round(float(others.min()), 3) if len(others) else 99.0)
            if partners:
                lengths = np.linalg.norm(_image(xyz[partners] - xyz[m], box), axis=1)
                kept["contact_d"].append([round(float(v), 3) for v in lengths])

    def of(self, label):
        return self.samples[label]
'''


#: the script's metal half, its constants defined at the top so that the app and the worker
#: use one value and a test can measure it
METALS_SCRIPT = (
    f"ION_1264, TIP3P_OXYGEN = {ION_1264!r}, {TIP3P_OXYGEN!r}\n"
    f"WATER_POLARIZABILITY, POLARIZABILITY = {WATER_POLARIZABILITY!r}, {POLARIZABILITY!r}\n"
    f"KCAL_A4, C4_ENERGY = {KCAL_A4!r}, {C4_ENERGY!r}\n"
    f"C4_WATER = {C4_WATER!r}\n"
    f"METAL_HOLD, METAL_TOLERANCE = {METAL_HOLD!r}, {METAL_TOLERANCE!r}\n"
    f"METAL_WALL, METAL_WALL_K = {METAL_WALL!r}, {METAL_WALL_K!r}\n"
    f"METAL_HOLD_ENERGY, METAL_WALL_ENERGY = {METAL_HOLD_ENERGY!r}, {METAL_WALL_ENERGY!r}\n"
    f"{_SCRIPT}"
)
