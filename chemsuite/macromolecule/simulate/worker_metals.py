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
#: Macchiagodena et al.'s polarized zinc-binding residues (D6, phase C): a Zn²⁺ held only by its
#: van der Waals and Coulomb terms, its four protein ligands given RESP charges fitted around a
#: bound zinc, with Zn at +2 and each residue's total kept, so a run's net charge is unchanged.
#: Typed from the publications (the user's call, 2026-12-09: no file copied):
#:
#: - CYZ, HDZ and HEZ: Tables 2, 3 and 4 (the global averages) of Macchiagodena M, Pagliai M,
#:   Andreini C, Rosato A, Procacci P, J. Chem. Inf. Model. 2019, 59, 3803–3816
#:   (doi:10.1021/acs.jcim.9b00407). HDZ is HID bound through NE2, HEZ is HIE bound through
#:   ND1 (its section 1).
#: - GLZ and ASZ: Tables 3 and 4 of Macchiagodena M, Pagliai M, Procacci P et al., ACS Omega
#:   2020, 5, 15301–15310 (doi:10.1021/acsomega.0c01337), whose OE1 and OD1 are the bound
#:   oxygens (the larger charge), monodentate.
#:
#: Keyed by the ff14SB form the residue is in and its PDB atom names: the papers' Amber names
#: HB1/HB2 (and Glu's HG1/HG2) are HB2/HB3 (HG2/HG3) here, each pair equal in the tables; a
#: carboxylate's ``bound`` and ``free`` oxygen are given by which of the two binds the zinc.
#: Every residue's charges sum to its ff14SB form's (a test).
POLARIZED_CHARGES = {
    "CYM": {"N": -0.4157, "H": 0.2719, "CA": -0.1535, "HA": 0.0731, "CB": 0.0946,
            "HB2": 0.0514, "HB3": 0.0514, "SG": -1.0026, "C": 0.5973, "O": -0.5679},
    "HID": {"N": -0.4157, "H": 0.2719, "CA": 0.3667, "HA": -0.0452, "CB": -0.2650,
            "HB2": 0.0911, "HB3": 0.0911, "CG": 0.0880, "ND1": -0.0802, "HD1": 0.2253,
            "CE1": 0.2230, "HE1": 0.1464, "NE2": -1.0185, "CD2": 0.1838, "HD2": 0.1079,
            "C": 0.5973, "O": -0.5679},
    "HIE": {"N": -0.4157, "H": 0.2719, "CA": 0.3692, "HA": 0.0001, "CB": -0.1409,
            "HB2": 0.0475, "HB3": 0.0475, "CG": 0.5229, "ND1": -1.2008, "CE1": 0.2808,
            "HE1": 0.1228, "NE2": -0.0566, "HE2": 0.2336, "CD2": -0.2173, "HD2": 0.1056,
            "C": 0.5973, "O": -0.5679},
    "GLU": {"N": -0.5163, "H": 0.2936, "CA": 0.1350, "HA": 0.0566, "CB": -0.0325,
            "HB2": -0.0005, "HB3": -0.0005, "CG": 0.2766, "HG2": -0.0548, "HG3": -0.0548,
            "CD": 0.6926, "bound": -1.0627, "free": -0.6870, "C": 0.5366, "O": -0.5819},
    "ASP": {"N": -0.5163, "H": 0.2936, "CA": 0.0422, "HA": 0.0732, "CB": 0.1549,
            "HB2": -0.0052, "HB3": -0.0052, "CG": 0.7388, "bound": -1.1120, "free": -0.6187,
            "C": 0.5366, "O": -0.5819},
}  # fmt: skip
#: the atoms that bind the zinc, by form: a site is the model's only when each of its four
#: contacts is one of these, on four different residues
POLARIZED_DONORS = {"CYM": ("SG",), "HID": ("NE2",), "HIE": ("ND1",),
                    "GLU": ("OE1", "OE2"), "ASP": ("OD1", "OD2")}  # fmt: skip
#: a carboxylate's two oxygens, for its ``bound`` and ``free`` charges
CARBOXYLATE = {"GLU": ("OE1", "OE2"), "ASP": ("OD1", "OD2")}
#: Zn²⁺'s σ (Å, GROMACS's definition: OpenMM's) and ε (kcal/mol), and each bound donor's σ by
#: element, its ε left at ff14SB's: the 2019 paper's section 2.3 (S and N); the 2020 paper's
#: section 2.1 (the carboxylate O, Amber's 2.95992 raised by 0.1 Å). The 2020 paper names no
#: zinc of its own and builds on the 2019 one, whose zinc is used for its residues too.
ZN_POLARIZED = (2.59452, 0.0125)
DONOR_SIGMA = {16: 3.66359, 7: 3.35000, 8: 3.05992}
#: Amber's 1-4 Coulomb and Lennard-Jones scales, which ff14SB keeps
COULOMB14, LJ14 = 1.0 / 1.2, 0.5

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
PLAIN, C1264, POLARIZED = "plain", "1264", "polarized"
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
            has = _covers(spec, model, i, partners, owner)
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


def _covers(spec, model, m, partners, owner):
    """Whether *model* has the metal *m* with its contacts *partners*: the plain ion every
    metal; 12-6-4 the ions of its table at their charge; the polarized residues a Zn²⁺ whose
    four contacts are each a donor of :data:`POLARIZED_DONORS` on a residue of its own."""
    element, formal = spec["atoms"]["element"], spec["atoms"]["formal"]
    if model == C1264:
        return (element[m], formal[m]) in ION_1264
    if model != POLARIZED:
        return True
    if element[m] != 30 or formal[m] != 2 or len(partners) != 4:
        return False
    names, forms = spec["atoms"]["name"], spec["residues"]["name"]
    residues = [owner[j] for j in partners]
    if len(set(residues)) != 4:
        return False
    return all(names[j] in POLARIZED_DONORS.get(forms[r], ()) for j, r in zip(partners, residues))


def _polarized_residues(spec, sites):
    """Each atom's new charge (e) and σ (Å) for the modeled *sites*, as two dicts by atom
    index: every atom of each bound residue takes its table's charge, each donor its σ, and the
    zinc the model's σ (its charge stays +2). A residue bound to two modeled zincs is refused,
    since the tables are for one."""
    names, element = spec["atoms"]["name"], spec["atoms"]["element"]
    rows = spec["residues"]
    owner = {}
    for r in range(len(rows["kind"])):
        for i in range(rows["first"][r], rows["first"][r] + rows["count"][r]):
            owner[i] = r
    charge, sigma, seen = {}, {}, set()
    for site in sites:
        sigma[site["atom"]] = ZN_POLARIZED[0]
        for j in site["partners"]:
            r = owner[j]
            if r in seen:
                raise Problems([(rows["label"][r], "binds two zincs, which the polarized "
                                                   "residues do not model")])
            seen.add(r)
            form = rows["name"][r]
            table = POLARIZED_CHARGES[form]
            pair = CARBOXYLATE.get(form)
            for i in range(rows["first"][r], rows["first"][r] + rows["count"][r]):
                name = names[i]
                if pair and name in pair:
                    name = "bound" if i == j else "free"
                if name not in table:
                    raise Problems([(rows["label"][r], f"has an atom {names[i]} that the "
                                                       f"polarized {form} does not")])
                charge[i] = table[name]
            sigma[j] = DONOR_SIGMA[element[j]]
    return charge, sigma


def _add_polarized(system, spec, sites):
    """Make the modeled *sites* Macchiagodena's polarized zinc sites in the ``NonbondedForce``:
    the bound residues' charges and the donors' and zinc's σ (and the zinc's ε) set, and every
    1-4 pair touching a changed atom recomputed with Amber's scales and the Lorentz–Berthelot
    rules. The 1-4 pairs are found from the spec's bonds, so an exclusion (1-2, 1-3) stays one."""
    import openmm

    from openmm import unit

    nonbonded = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
    charge, sigma = _polarized_residues(spec, sites)
    zincs = {site["atom"] for site in sites}

    def params(i):
        q, s, e = nonbonded.getParticleParameters(i)
        return (q.value_in_unit(unit.elementary_charge), s.value_in_unit(unit.nanometer),
                e.value_in_unit(unit.kilojoule_per_mole))

    changed = set(charge) | set(sigma)
    for i in changed:
        q, s, e = params(i)
        nonbonded.setParticleParameters(
            i, charge.get(i, q), sigma[i] / NM if i in sigma else s,
            ZN_POLARIZED[1] * 4.184 if i in zincs else e)
    bonded = [set() for _ in range(len(spec["atoms"]["element"]))]
    for i, j, _order in spec["bonds"]:
        bonded[i].add(j)
        bonded[j].add(i)

    def one_four(i, j):
        near = bonded[i] | {b for a in bonded[i] for b in bonded[a]}
        return j not in near and any(j in bonded[b] for a in bonded[i] for b in bonded[a])

    for k in range(nonbonded.getNumExceptions()):
        i, j, *_ = nonbonded.getExceptionParameters(k)
        if (i not in changed and j not in changed) or not one_four(i, j):
            continue
        qi, si, ei = params(i)
        qj, sj, ej = params(j)
        nonbonded.setExceptionParameters(k, i, j, COULOMB14 * qi * qj, (si + sj) / 2,
                                         LJ14 * (ei * ej) ** 0.5)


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
    f"POLARIZED_CHARGES, POLARIZED_DONORS = {POLARIZED_CHARGES!r}, {POLARIZED_DONORS!r}\n"
    f"CARBOXYLATE, ZN_POLARIZED, DONOR_SIGMA = {CARBOXYLATE!r}, {ZN_POLARIZED!r}, {DONOR_SIGMA!r}\n"
    f"COULOMB14, LJ14 = {COULOMB14!r}, {LJ14!r}\n"
    f"C4_WATER = {C4_WATER!r}\n"
    f"METAL_HOLD, METAL_TOLERANCE = {METAL_HOLD!r}, {METAL_TOLERANCE!r}\n"
    f"METAL_WALL, METAL_WALL_K = {METAL_WALL!r}, {METAL_WALL_K!r}\n"
    f"METAL_HOLD_ENERGY, METAL_WALL_ENERGY = {METAL_HOLD_ENERGY!r}, {METAL_WALL_ENERGY!r}\n"
    f"{_SCRIPT}"
)
